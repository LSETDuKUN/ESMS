"""SolventDatabase Stage 5 可视化分子数据库与半自动物性筛选工作台入口 (`app.py`)。

启动方式（Windows 项目根目录）：
    .\\.venv\\Scripts\\python.exe -m streamlit run app.py
或双击运行：
    start_solvent_database.bat

设计保证：
1. 打开或刷新任意页面均为纯只读查询，绝不修改 `data/*.csv` 任何原始科研数据。
2. 支持通过环境变量 `SOLVENT_DB_BASE_DIR` 在自动化测试 (`AppTest`) 中指向独立沙盒目录。
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import streamlit as st

PROJECT_ROOT = Path(__file__).resolve().parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from ui.services import get_active_workbench_service  # noqa: E402


def main() -> None:
    st.set_page_config(
        page_title="SolventDatabase · 电解液溶剂数据库与筛选工作台",
        page_icon="🧪",
        layout="wide",
        initial_sidebar_state="expanded",
    )

    service = get_active_workbench_service()

    with st.sidebar:
        st.markdown("### 🧪 SolventDatabase")
        st.caption("锂金属电池电解液溶剂数据库与证据驱动筛选平台 · Stage 5")
        st.divider()

    nav = st.navigation(
        [
            st.Page("ui/pages/dashboard.py", title="01 数据总览 (Dashboard)", icon="📊", url_path="dashboard", default=True),
            st.Page("ui/pages/molecule_library.py", title="02 分子库管理 (Molecule Library)", icon="🧪", url_path="molecule_library"),
            st.Page("ui/pages/property_collector.py", title="03 物性采集 (Property Collector)", icon="📡", url_path="property_collector"),
            st.Page("ui/pages/review_queue.py", title="04 数据审核 (Review Queue)", icon="🛡️", url_path="review_queue"),
            st.Page("ui/pages/screening.py", title="05 目标筛选 (Screening)", icon="🎯", url_path="screening"),
            st.Page("ui/pages/visualization.py", title="06 可视化分析 (Visualization)", icon="🎨", url_path="visualization"),
        ]
    )

    with st.sidebar:
        st.divider()
        st.caption(
            f"📁 数据目录：`{service.data_dir}`\n\n"
            "🔒 安全保护：只读打开零改动；候选数据经暂存队列人工确认后写入。"
        )

    nav.run()


if __name__ == "__main__":
    main()
