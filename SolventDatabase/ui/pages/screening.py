"""页面 05：目标筛选只读字典与目标概览 (Screening) — Stage 5.5 将接入交互式条件筛选表单。"""

from __future__ import annotations

import pandas as pd
import streamlit as st

from modules.target_screening import targets
from ui.components.status_explainer import (
    render_page_state_banner,
    render_screening_status_dictionary,
)
from ui.services.molecule_service import MoleculeWorkbenchService


def render_screening_page(service: MoleculeWorkbenchService) -> None:
    st.title("🎯 多目标证据驱动筛选 (Target Screening)")
    st.caption("面向阻燃、耐高温、高电压三大电解液共溶剂方向的条件对齐筛选与状态解释。")
    render_page_state_banner(
        "Idle",
        "当前展示 `config/screening_targets.yaml` 已注册筛选方向与中文状态字典（只读）；交互式条件筛选与“缺失一键转入采集”将在 Stage 5.5 开放。",
    )

    render_screening_status_dictionary(expanded=True)

    st.divider()
    st.subheader("🧭 已注册三大研究目标与默认指标配置")
    cfg = targets(service.db_manager)
    for mode_key, spec in cfg.items():
        with st.expander(f"📌 {mode_key} — {spec.get('scope', '')}", expanded=True):
            m_rows = []
            for m_name, m_spec in spec.get("metrics", {}).items():
                m_rows.append(
                    {
                        "指标名称": m_name,
                        "测量对象": m_spec.get("object", "Pure_Molecule"),
                        "数据类型": m_spec.get("type", "Experimental"),
                        "优化方向": m_spec.get("direction", ""),
                        "默认方法": m_spec.get("method") or ("须注明具体方法" if m_spec.get("method_required") else "按记录分组"),
                        "默认温度 (°C)": str(m_spec.get("temperature", "—")),
                        "默认压力 (kPa)": str(m_spec.get("pressure", "—")),
                    }
                )
            st.dataframe(pd.DataFrame(m_rows), width="stretch", hide_index=True)


if __name__ == "__main__":
    from ui.services import get_active_workbench_service

    render_screening_page(get_active_workbench_service())
