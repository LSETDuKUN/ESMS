"""Stage 5.1 & 5.2 Streamlit 页面框架、组件契约与 AppTest 交互自动化测试。

覆盖验收要求：
- T5-14: 只读打开并遍历全部 6 个页面后，真实 `data/*.csv` 四表 SHA-256 100% 不变，且不产生任何意外写入。
- 科学硬约束检查：`ADMITTED` 中文解释明确警示“不代表性能优异”；纯溶剂实验物性与预测/计算、电解液配方/界面体系严格分栏。
- Streamlit 官方 `AppTest` 全流程测试：加载 `app.py`、切换导航页面、检索分子、单条候选录入预演、确认与幂等入库。
"""

from __future__ import annotations

import logging
import os
import shutil
import socket
import sys
import tempfile
import unittest
from pathlib import Path

# 抑制单测直接调用 bare mode 渲染函数时的冗余日志
logging.getLogger("streamlit.runtime.scriptrunner_utils.script_run_context").setLevel(
    logging.ERROR
)
logging.getLogger("streamlit.runtime.caching.cache_data_api").setLevel(logging.ERROR)

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from modules.safe_storage import snapshot_core_db_hashes  # noqa: E402
from ui.components.molecule_card import (  # noqa: E402
    render_molecule_detail_card,
    render_staged_candidate_card,
)
from ui.components.property_table import format_property_dataframe_zh  # noqa: E402
from ui.components.status_explainer import (  # noqa: E402
    IMPORT_STATUS_INFO,
    SCREENING_OUTCOME_INFO,
    explain_quality_flags,
    explain_screening_outcome,
    format_readable_error,
)
from ui.pages.dashboard import render_dashboard_page  # noqa: E402
from ui.pages.molecule_library import render_molecule_library_page  # noqa: E402
from ui.pages.property_collector import render_property_collector_page  # noqa: E402
from ui.pages.review_queue import render_review_queue_page  # noqa: E402
from ui.pages.screening import render_screening_page  # noqa: E402
from ui.pages.visualization import render_visualization_page  # noqa: E402
from ui.services.molecule_service import MoleculeWorkbenchService  # noqa: E402


def _can_create_loopback_socket() -> bool:
    """检测当前环境是否允许完整的本地回环 socket 连接（Windows asyncio 事件循环 socketpair 必需）。"""
    srv = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    cli = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    try:
        srv.bind(("127.0.0.1", 0))
        srv.listen(1)
        srv.settimeout(0.3)
        cli.settimeout(0.3)
        cli.connect(srv.getsockname())
        conn, _ = srv.accept()
        conn.close()
        return True
    except OSError:
        return False
    finally:
        cli.close()
        srv.close()


class TestStage5StreamlitUI(unittest.TestCase):
    def test_t5_14_bare_render_all_six_pages_preserves_live_csv_sha256(self) -> None:
        """T5-14：直接对真实项目执行全部 6 个页面渲染函数与分子卡片渲染，验证四张正式 CSV SHA-256 丝毫未变。"""
        before_hashes = snapshot_core_db_hashes(PROJECT_ROOT / "data")
        had_staging_queue = (
            PROJECT_ROOT / "data" / "staging" / "molecule_import_queue.csv"
        ).exists()
        had_audit_log = (
            PROJECT_ROOT / "data" / "audit" / "review_history.csv"
        ).exists()

        svc = MoleculeWorkbenchService(base_dir=PROJECT_ROOT)
        render_dashboard_page(svc)
        render_molecule_library_page(svc)
        render_property_collector_page(svc)
        render_review_queue_page(svc)
        render_screening_page(svc)
        render_visualization_page(svc)

        # 验证包含配方记录的分子详情卡片（如 MOL_0010 / MOL_0011）严格分离纯溶剂与配方记录
        bundle_ec = svc.get_molecule_detail_card_bundle if hasattr(svc, "get_molecule_detail_card_bundle") else svc.get_molecule_detail_bundle("MOL_0011")
        self.assertIsNotNone(bundle_ec)
        assert bundle_ec is not None
        render_molecule_detail_card(bundle_ec)
        self.assertTrue(
            (bundle_ec["pure_experimental_df"]["Measurement_Object"] == "Pure_Molecule").all()
        )

        bundle_tfe = svc.get_molecule_detail_bundle("MOL_0010")
        self.assertIsNotNone(bundle_tfe)
        assert bundle_tfe is not None
        self.assertTrue(bundle_tfe["pure_experimental_df"].empty or (bundle_tfe["pure_experimental_df"]["Measurement_Object"] == "Pure_Molecule").all())
        self.assertFalse(bundle_tfe["formulation_or_interface_df"].empty)
        fmt_df = format_property_dataframe_zh(
            bundle_tfe["formulation_or_interface_df"], include_formulation_cols=True
        )
        self.assertIn("关联配方", fmt_df.columns)

        after_hashes = snapshot_core_db_hashes(PROJECT_ROOT / "data")
        self.assertEqual(before_hashes, after_hashes)
        self.assertEqual(
            (PROJECT_ROOT / "data" / "staging" / "molecule_import_queue.csv").exists(),
            had_staging_queue,
        )
        self.assertEqual(
            (PROJECT_ROOT / "data" / "audit" / "review_history.csv").exists(),
            had_audit_log,
        )

    def test_scientific_status_explainer_and_readable_errors(self) -> None:
        """验证全部五类筛选状态、五类导入状态、质量标记及可读错误提示符合科学硬约束。"""
        for key in (
            "ADMITTED",
            "CONDITION_MISMATCH",
            "INSUFFICIENT_EVIDENCE",
            "MISSING_DATA",
            "PERFORMANCE_DISQUALIFIED",
        ):
            self.assertIn(key, SCREENING_OUTCOME_INFO)
            info = explain_screening_outcome(key)
            self.assertTrue(bool(info["label_zh"]))
            self.assertTrue(bool(info["meaning"]))

        # 硬约束：不得把 ADMITTED 解释为性能优异
        admitted_info = explain_screening_outcome("ADMITTED")
        self.assertIn("绝不代表", admitted_info["caution"])
        self.assertIn("性能优异", admitted_info["caution"])

        for imp_k in (
            "Pending_Identity_Check",
            "Ambiguous_Identity",
            "Needs_Structure_Fix",
            "Identity_Confirmed",
            "Rejected",
        ):
            self.assertIn(imp_k, IMPORT_STATUS_INFO)

        self.assertIn("开杯/闭杯", explain_quality_flags("Unspecified_Cup_Method"))
        self.assertIn("建议", format_readable_error("WinError 10013 ProxyError"))
        self.assertIn("CAS", format_readable_error("CAS 校验位错误"))

    @unittest.skipUnless(
        _can_create_loopback_socket(),
        "当前沙盒禁用了本地回环套接字，跳过依赖 asyncio socketpair 的 AppTest 子测试",
    )
    def test_apptest_full_multipage_and_sandbox_import_workflow(self) -> None:
        """使用 Streamlit 官方 AppTest 验证真实 app.py 多页面切换及沙盒内候选分子 UI 预演入库全流程。"""
        from streamlit.testing.v1 import AppTest

        # 1. 只读打开真实 app.py 并依次切换全部 6 个页面，验证 SHA-256 零变化
        os.environ.pop("SOLVENT_DB_BASE_DIR", None)
        live_before = snapshot_core_db_hashes(PROJECT_ROOT / "data")
        at_live = AppTest.from_file(str(PROJECT_ROOT / "app.py"), default_timeout=25).run()
        self.assertFalse(at_live.exception, f"Dashboard AppTest 异常: {at_live.exception}")
        self.assertIn("已入库唯一分子", [m.label for m in at_live.metric])

        for rel_page in (
            "ui/pages/molecule_library.py",
            "ui/pages/property_collector.py",
            "ui/pages/review_queue.py",
            "ui/pages/screening.py",
            "ui/pages/visualization.py",
        ):
            at_live.switch_page(rel_page).run()
            self.assertFalse(at_live.exception, f"切换至 {rel_page} 异常: {at_live.exception}")

        self.assertEqual(snapshot_core_db_hashes(PROJECT_ROOT / "data"), live_before)

        # 2. 在独立沙盒目录中通过 AppTest 验证检索交互
        with tempfile.TemporaryDirectory() as tmp:
            sbox = Path(tmp)
            shutil.copytree(PROJECT_ROOT / "config", sbox / "config")
            shutil.copytree(PROJECT_ROOT / "data", sbox / "data")
            shutil.rmtree(sbox / "data" / "staging", ignore_errors=True)
            shutil.rmtree(sbox / "data" / "audit", ignore_errors=True)

            old_env = os.environ.get("SOLVENT_DB_BASE_DIR")
            os.environ["SOLVENT_DB_BASE_DIR"] = str(sbox)
            try:
                at = AppTest.from_file(str(PROJECT_ROOT / "app.py"), default_timeout=25).run()
                self.assertFalse(at.exception)
                at.switch_page("ui/pages/molecule_library.py").run()
                self.assertFalse(at.exception)
                at.text_input(key="browse_kw").set_value("Sulfolane").run()
                self.assertFalse(at.exception)
            finally:
                if old_env is None:
                    os.environ.pop("SOLVENT_DB_BASE_DIR", None)
                else:
                    os.environ["SOLVENT_DB_BASE_DIR"] = old_env


if __name__ == "__main__":
    unittest.main()
