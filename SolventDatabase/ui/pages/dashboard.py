"""页面 01：数据总览 (Dashboard) — 严格只读，打开或刷新绝不修改任何 CSV。"""

from __future__ import annotations

import streamlit as st

from ui.components.status_explainer import (
    render_page_state_banner,
    render_screening_status_dictionary,
)
from ui.services.molecule_service import MoleculeWorkbenchService


def render_dashboard_page(service: MoleculeWorkbenchService) -> None:
    st.title("📊 数据总览 (Dashboard)")
    st.caption(
        "面向锂金属电池电解液的分子数据库与证据驱动候选溶剂筛选工作台 · 本地科研版"
    )
    render_page_state_banner(
        "Idle",
        "当前页面仅执行只读统计查询，打开或刷新网页不会改动任何原始 CSV 主表。",
    )

    summary = service.get_dashboard_summary()

    # 顶部核心规模指标
    c1, c2, c3, c4, c5, c6 = st.columns(6)
    c1.metric(
        "已入库唯一分子",
        f"{summary['total_molecules']}",
        help="基于完整 27 位 InChIKey 去重的分子总数",
    )
    c2.metric(
        "候选 / 基准 / 排除",
        f"{summary['candidate_count']} / {summary['reference_count']} / {summary['excluded_count']}",
        help="Molecule_Status 研究角色分布：Candidate / Reference / Excluded",
    )
    c3.metric("电解液配方体系", f"{summary['total_formulations']}")
    c4.metric(
        "物性记录总数",
        f"{summary['total_properties']}",
        help=f"其中纯物质基础准入实验记录 {summary['eligible_pure_exp_properties']} 条",
    )
    c5.metric(
        "待核验候选分子",
        f"{summary['pending_molecule_imports']}",
        delta=(
            f"已确认待入库 {summary['confirmed_uncommitted_molecules']}"
            if summary["confirmed_uncommitted_molecules"] > 0
            else None
        ),
    )
    c6.metric("注册证据来源数", f"{summary['total_sources']}")

    if summary["property_validation_issues"]:
        st.error(
            f"检测到 properties.csv 存在 {len(summary['property_validation_issues'])} 条校验异常，请前往数据审核页核查。"
        )

    st.divider()

    col_left, col_right = st.columns([1.45, 1.0])
    with col_left:
        st.subheader("📈 核心实验物性基础覆盖率（非排除分子）")
        st.caption(
            "统计范围：`Molecule_Status != Excluded` 的单分子纯溶剂实验记录；"
            "仅通过证据核验与基础门禁的记录计入“基础实验准入分子数”。"
        )
        cov_df = summary["coverage_df"].rename(
            columns={
                "Property_Name": "物性名称",
                "Active_Molecules": "活跃分子总数",
                "Molecules_With_Any_Record": "含任意记录分子数",
                "Molecules_Base_Eligible": "基础实验准入分子数",
                "Base_Eligible_Coverage_Pct": "基础准入覆盖率 (%)",
            }
        )
        st.dataframe(cov_df, width="stretch", hide_index=True)

    with col_right:
        st.subheader("🧭 平台四表分离与科学原则")
        st.markdown(
            """
            - **`molecules.csv`**：管理唯一化学身份（27 位 `InChIKey`）、二维结构、本地 RDKit 描述符与官能团。
            - **`formulations.csv`**：管理混合溶剂配比、锂盐浓度与添加剂组成。
            - **`properties.csv`**：严格分离 `Pure_Molecule`（纯溶剂固有性质）与 `Electrolyte_Formulation` / `Electrode_Interface`（体系级性质）。
            - **`sources.csv`**：唯一证据来源注册中心，所有记录须可追溯至 `Source_ID`。
            - **硬约束**：计算描述符不能替代实验性能；所有自动检索数据须先经暂存队列人工确认后方可入库。
            """
        )

    render_screening_status_dictionary(expanded=False)

    st.divider()
    st.subheader("🕒 最近人工核验与入库操作记录")
    hist_df = summary["recent_history_df"]
    if hist_df.empty:
        st.info("暂无人工审核或新分子入库日志（`data/audit/review_history.csv` 尚未产生写入记录）。")
    else:
        st.dataframe(hist_df, width="stretch", hide_index=True)


if __name__ == "__main__":
    from ui.services import get_active_workbench_service

    render_dashboard_page(get_active_workbench_service())
