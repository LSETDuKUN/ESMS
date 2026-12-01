"""Windows Excel 友好的统一 CSV 读写工具模块。

解决痛点：
1. Windows 中文版 Excel 直接双击打开无 BOM 的 UTF-8 CSV 时，会默认按系统 ANSI (GBK/CP936) 解码，
   不仅中文变乱码，而且当行尾 UTF-8 字节数为奇数且撞上 GBK 首字节范围时，还会吞掉换行符导致串行！
   -> 因此所有 CSV 写出统一强制使用 `utf-8-sig`（带 EF BB BF BOM 头）+ `\r\n` 换行符。
2. 当用户在 Excel 中编辑 CSV 并误存为“CSV (逗号分隔)”（即 GBK/GB18030 无 BOM 编码）时，
   纯 UTF-8 读取会抛 UnicodeDecodeError。
   -> 因此所有 CSV 读取优先按 `utf-8-sig` 解析，失败时自动回退至 `gb18030` 解码。
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd


def read_csv_safe(path: str | Path) -> pd.DataFrame:
    """兼容 UTF-8 / UTF-8-SIG 以及 Windows Excel 默认保存的 GBK/GB18030 编码安全读取 CSV。"""
    csv_path = Path(path)
    for enc in ("utf-8-sig", "gb18030"):
        try:
            return pd.read_csv(csv_path, dtype=str, keep_default_na=False, encoding=enc)
        except UnicodeDecodeError:
            continue
    # 兜底：保留错误提示上下文
    return pd.read_csv(csv_path, dtype=str, keep_default_na=False, encoding="utf-8-sig")


def write_csv_safe(df: pd.DataFrame, path: str | Path) -> None:
    """统一以带 UTF-8 BOM (`utf-8-sig`) 和标准 CRLF (`\\r\\n`) 写出 CSV，确保 Excel 双击零乱码零串行。"""
    csv_path = Path(path)
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(csv_path, index=False, encoding="utf-8-sig", lineterminator="\r\n")
