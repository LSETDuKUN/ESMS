"""页面 04：数据审核与审计日志 (Review Queue) — 展示状态分层说明与实时人工审核历史。"""

from __future__ import annotations

import pandas as pd
import streamlit as st

from ui.components.status_explainer import (
    render_page_state_banner,
    render_screening_status_dictionary,
)
from ui.services.molecule_service import MoleculeWorkbenchService


def render_review_queue_page(service: MoleculeWorkbenchService) -> None:
    st.title("🛡️ 数据审核工作台与审计追踪 (Review Queue)")
    st.caption("分离管理采集进度、人工审核、原始文献证据与动态筛选准入；完整留痕全部人工确认操作。")
    render_page_state_banner(
        "Idle",
        "分子身份审核与入库日志已实时联通；Stage 5.4 实验物性逐条冲突对比与人工审核写入将在第 4 批接入。",
    )

    st.subheader("📐 四维数据状态与证据分离原则")
    dim_rows = [
        ("采集进度", "Collection_Status", "判断外部物性记录是否完成检索与文本结构化解析（可解析 / 部分可解析 / 不可可靠解析）"),
        ("人工审核", "Review_Status / Import_Status", "判断研究人员是否已完成结构或测试条件确认（人工确认通过不无条件等同于准入！）"),
        ("原始证据", "Record_Verification_Status & Provenance_Tier", "区分一手原始文献全文核对 (`Verified_Primary`)、权威数据库核对 (`Verified_DB_Record`) 与待核验记录"),
        ("动态筛选准入", "Stage 3.3 动态判定结果", "由三级准入引擎按具体任务的温度、压力、杯型方法与证据门槛实时判定"),
    ]
    st.dataframe(
        pd.DataFrame(dim_rows, columns=["管理维度", "核心字段", "科学职责"]),
        width="stretch",
        hide_index=True,
    )

    render_screening_status_dictionary(expanded=True)

    st.divider()
    st.subheader("📜 人工审核与入库审计历史 (`data/audit/review_history.csv`)")
    hist_df = service.audit_logger.load_history()
    if hist_df.empty:
        st.info("当前尚无人工审核记录。在“分子库管理 -> 结构核验”中确认或拒绝分子后，审计轨迹将自动记录于此。")
    else:
        st.dataframe(hist_df.iloc[::-1].reset_index(drop=True), width="stretch", hide_index=True)


if __name__ == "__main__":
    from ui.services import get_active_workbench_service

    render_review_queue_page(get_active_workbench_service())
