"""数据库安全写入基础设施模块 (Stage 5 Safe Storage & Audit Trail)。

严格满足任务书第 8.2、9.2 节安全要求：
1. 进程级互斥锁 (`DatabaseWriteLock`)：基于操作系统文件锁防止多个网页会话并发篡改同一份 CSV。
2. 写入前快照备份与一键恢复 (`create_db_backup` / `restore_db_backup`)：保留 SHA-256 校验清单。
3. 临时文件原子替换 (`write_csv_atomic`)：先写入同目录 `.tmp`（保留 UTF-8 BOM + CRLF）并强制刷盘校验，
   再调用 `os.replace` 原子覆盖目标文件；中途发生任何异常均不破坏原 CSV。
4. 独立人工审核历史日志 (`AuditTrailLogger` -> `data/audit/review_history.csv`)：完整留痕谁、何时、将什么字段从何值改为何值。
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import time
from tempfile import TemporaryDirectory
from functools import wraps
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path
from typing import Any, Iterator

import pandas as pd

from .csv_io import read_csv_safe

REVIEW_HISTORY_COLUMNS: list[str] = [
    "History_ID",
    "Reviewed_At",
    "Reviewer",
    "Target_Module",
    "Queue_ID",
    "Entity_ID",
    "Action_Type",
    "Changed_Fields",
    "Before_Summary",
    "After_Summary",
    "Review_Reason",
]


def compute_file_sha256(path: str | Path) -> str:
    """计算单个文件的 SHA-256 十六进制摘要（文件不存在返回空串）。"""
    p = Path(path)
    if not p.exists():
        return ""
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def snapshot_core_db_hashes(data_dir: str | Path) -> dict[str, str]:
    """获取四张正式主数据库 CSV 的当前 SHA-256 摘要字典，用于只读零篡改校验。"""
    root = Path(data_dir)
    return {
        name: compute_file_sha256(root / name)
        for name in ("molecules.csv", "properties.csv", "sources.csv", "formulations.csv")
    }


@contextmanager
def acquire_db_write_lock(
    data_dir: str | Path, timeout_sec: float = 10.0, poll_interval_sec: float = 0.1
) -> Iterator[Path]:
    """获取跨进程排他文件锁 (`data/.db_write.lock`)，避免多个 Streamlit 会话并发写入 CSV。"""
    root = Path(data_dir)
    root.mkdir(parents=True, exist_ok=True)
    lock_path = root / ".db_write.lock"
    deadline = time.monotonic() + max(timeout_sec, 0.2)

    fd: int | None = None
    locked = False
    try:
        fd = os.open(str(lock_path), os.O_CREAT | os.O_RDWR)
        if os.fstat(fd).st_size == 0:
            os.write(fd, b"LOCK")
        while True:
            try:
                os.lseek(fd, 0, os.SEEK_SET)
                if os.name == "nt":
                    import msvcrt

                    msvcrt.locking(fd, msvcrt.LK_NBLCK, 1)
                else:
                    import fcntl

                    fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                locked = True
                break
            except OSError as exc:
                if time.monotonic() >= deadline:
                    raise TimeoutError(
                        f"等待数据库写入锁超时 ({timeout_sec}s)，可能有其他网页会话正在写入: {lock_path}"
                    ) from exc
                time.sleep(poll_interval_sec)
        yield lock_path
    finally:
        if fd is not None:
            if locked:
                try:
                    os.lseek(fd, 0, os.SEEK_SET)
                    if os.name == "nt":
                        import msvcrt

                        msvcrt.locking(fd, msvcrt.LK_UNLCK, 1)
                    else:
                        import fcntl

                        fcntl.flock(fd, fcntl.LOCK_UN)
                except OSError:
                    pass
            os.close(fd)


def write_csv_atomic(
    df: pd.DataFrame,
    target_path: str | Path,
    simulate_failure_before_replace: bool = False,
) -> None:
    """以 UTF-8 BOM (`utf-8-sig`) + CRLF 先写入同目录临时文件并刷盘校验，再原子替换目标 CSV。

    若写入中途失败（或 `simulate_failure_before_replace=True` 测试异常恢复），
    自动清理 `.tmp` 文件并保证原 `target_path` 字节级丝毫无损。
    """
    dest = Path(target_path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = dest.with_name(f".{dest.name}.{os.getpid()}.{time.time_ns()}.tmp")

    try:
        with tmp_path.open("w", encoding="utf-8-sig", newline="") as fh:
            df.to_csv(fh, index=False, lineterminator="\r\n")
            fh.flush()
            os.fsync(fh.fileno())

        # 校验临时文件具备 UTF-8 BOM 且列数一致
        raw_head = tmp_path.read_bytes()[:3]
        if raw_head != b"\xef\xbb\xbf":
            raise IOError("临时 CSV 文件缺少 UTF-8 BOM 头，已中止原子替换")

        check_df = read_csv_safe(tmp_path)
        if list(check_df.columns) != list(df.columns) or len(check_df) != len(df):
            raise IOError("临时 CSV 回读行数或表头校验不一致，已中止原子替换")

        if simulate_failure_before_replace:
            raise RuntimeError("模拟中途写入异常（在 os.replace 替换前中断）")

        os.replace(str(tmp_path), str(dest))
    finally:
        if tmp_path.exists():
            try:
                tmp_path.unlink()
            except OSError:
                pass


def create_db_backup(
    data_dir: str | Path,
    label: str = "stage5_commit",
    filenames: tuple[str, ...] = (
        "molecules.csv",
        "properties.csv",
        "sources.csv",
        "formulations.csv",
    ),
) -> Path:
    """在正式修改主数据库前创建带 SHA-256 清单的快照目录。"""
    root = Path(data_dir)
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    safe_label = "".join(c if (c.isalnum() or c in "-_") else "_" for c in label)
    backup_dir = root / "backups" / "stage5_commits" / f"{stamp}_{safe_label}"
    backup_dir.mkdir(parents=True, exist_ok=True)

    manifest_files: dict[str, dict[str, Any]] = {}
    for fname in filenames:
        src = root / fname
        if src.exists():
            dst = backup_dir / fname
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)
            manifest_files[fname] = {
                "size_bytes": dst.stat().st_size,
                "sha256": compute_file_sha256(dst),
            }

    manifest = {
        "created_at": datetime.now().isoformat(timespec="seconds"),
        "label": label,
        "files": manifest_files,
        "absent": [f for f in filenames if f not in manifest_files],
    }
    (backup_dir / "backup_manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return backup_dir


def restore_db_backup(backup_dir: str | Path, data_dir: str | Path) -> list[str]:
    """从备份目录原子恢复正式 CSV 文件并校验 SHA-256 一致性。"""
    bdir = Path(backup_dir)
    root = Path(data_dir)
    manifest_path = bdir / "backup_manifest.json"
    if not manifest_path.exists():
        raise FileNotFoundError(f"未找到备份清单文件: {manifest_path}")

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    restored: list[str] = []
    with acquire_db_write_lock(root):
        for fname, meta in manifest.get("files", {}).items():
            src = bdir / fname
            if not src.exists():
                raise FileNotFoundError(f"备份文件缺失: {src}")
            dst = root / fname
            tmp_dst = dst.with_name(f".{dst.name}.restore.tmp")
            shutil.copy2(src, tmp_dst)
            if compute_file_sha256(tmp_dst) != meta["sha256"]:
                tmp_dst.unlink(missing_ok=True)
                raise ValueError(f"备份文件 {fname} SHA-256 校验失败，拒绝恢复")
            os.replace(str(tmp_dst), str(dst))
            restored.append(fname)
        for fname in manifest.get("absent", []):
            (root / fname).unlink(missing_ok=True)
    return restored


class AuditTrailLogger:
    """管理 `data/audit/review_history.csv` 人工核验与数据库变更审计日志。"""

    def __init__(self, data_dir: str | Path) -> None:
        self.data_dir = Path(data_dir)
        self.audit_path = self.data_dir / "audit" / "review_history.csv"

    def load_history(self) -> pd.DataFrame:
        """只读加载审核历史（若文件尚不存在则返回空表，绝不主动创建空文件）。"""
        if not self.audit_path.exists():
            return pd.DataFrame(columns=REVIEW_HISTORY_COLUMNS)
        df = read_csv_safe(self.audit_path)
        for col in REVIEW_HISTORY_COLUMNS:
            if col not in df.columns:
                df[col] = ""
        return df[REVIEW_HISTORY_COLUMNS]

    def append_entries(self, entries: list[dict[str, Any]]) -> None:
        """原子追加一条或多条人工审核/入库审计记录。"""
        if not entries:
            return
        write_csv_atomic(self.with_entries(entries), self.audit_path)

    def with_entries(self, entries):
        df = self.load_history()
        used_ids = set(df["History_ID"].tolist())
        next_idx = len(df) + 1
        now_str = datetime.now().isoformat(timespec="seconds")

        rows_to_add: list[dict[str, Any]] = []
        for item in entries:
            while f"REV_{next_idx:05d}" in used_ids:
                next_idx += 1
            hid = f"REV_{next_idx:05d}"
            used_ids.add(hid)
            rows_to_add.append(
                {
                    "History_ID": hid,
                    "Reviewed_At": item.get("Reviewed_At") or now_str,
                    "Reviewer": item.get("Reviewer") or "Local_Researcher",
                    "Target_Module": item.get("Target_Module") or "Molecule_Import",
                    "Queue_ID": item.get("Queue_ID") or "",
                    "Entity_ID": item.get("Entity_ID") or "",
                    "Action_Type": item.get("Action_Type") or "",
                    "Changed_Fields": item.get("Changed_Fields") or "",
                    "Before_Summary": item.get("Before_Summary") or "",
                    "After_Summary": item.get("After_Summary") or "",
                    "Review_Reason": item.get("Review_Reason") or "",
                }
            )

        updated = pd.concat(
            [df, pd.DataFrame(rows_to_add, columns=REVIEW_HISTORY_COLUMNS)],
            ignore_index=True,
        )
        return updated

def serialized_writer(method):
    @wraps(method)
    def wrapped(self, *args, **kwargs):
        with acquire_db_write_lock(self.data_dir):
            return method(self, *args, **kwargs)
    return wrapped


def commit_tables(root, tables, label, fail_at=0):
    """Caller holds the writer lock. Stage all tables before publishing any."""
    files = tuple(dict.fromkeys(["molecules.csv","sources.csv","properties.csv","formulations.csv",
                                 *(p.relative_to(root).as_posix() for p in tables)]))
    backup = create_db_backup(root, label, files)
    replaced = []
    with TemporaryDirectory(dir=root) as directory:
        stage = Path(directory)
        for dest, frame in tables.items():
            tmp = stage / dest.relative_to(root)
            write_csv_atomic(frame, tmp)
            if not read_csv_safe(tmp).equals(frame.fillna("").astype(str).reset_index(drop=True)):
                raise ValueError(f"暂存内容校验失败 {dest.name}")
        try:
            for i, dest in enumerate(tables, 1):
                if i == fail_at:
                    raise RuntimeError(f"模拟第 {i} 张表提交失败")
                dest.parent.mkdir(parents=True, exist_ok=True)
                os.replace(stage / dest.relative_to(root), dest)
                replaced.append(dest)
        except BaseException:
            for dest in reversed(replaced):
                snapshot = backup / dest.relative_to(root)
                if snapshot.exists():
                    tmp = stage / dest.relative_to(root)
                    shutil.copy2(snapshot, tmp)
                    os.replace(tmp, dest)
                else:
                    dest.unlink(missing_ok=True)
            raise
    return backup
