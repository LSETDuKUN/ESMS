"""页面 03：物性采集 (Property Collector) — 第一轮（Stage 5.1–5.2）架构就绪视图，第 3 批正式启用 PUG View 采集。"""

from __future__ import annotations

import pandas as pd
import streamlit as st

from ui.components.status_explainer import render_page_state_banner
from ui.services.molecule_service import MoleculeWorkbenchService


def render_property_collector_page(service: MoleculeWorkbenchService) -> None:
    st.title("📡 实验物性半自动采集 (Property Collector)")
    st.caption("对接 PubChem PUG View 与权威手册线索，所有自动采集结果一律先进入暂存审核队列。")
    render_page_state_banner(
        "Idle",
        "当前处于第一轮（Stage 5.1–5.2）分批交付状态；Stage 5.3 PUG View 物性批量采集引擎将在下一批启用，当前页面为只读设计说明。",
    )

    st.info(
        "🔬 **关键科学边界说明**：\n"
        "- **闪点高 ≠ 电解液阻燃**（闪点仅作为纯溶剂气相可燃性初筛证据，无开/闭杯方法标注时必须记为 `Unknown`）；\n"
        "- **沸点高 ≠ 高温化学稳定**（须区分常压/减压测定压力，热分解须以 DSC/TGA 等实验证据为准）；\n"
        "- **HOMO 能级低 ≠ 电解液耐高电压**（氧化稳定性属于含盐配方与电极界面体系级性质，严禁直接归于单分子纯溶剂）。"
    )

    priority_rows = [
        ("P0", "Flash_Point (闪点)", "可燃性初筛", "自动采集 + 强制核对开杯/闭杯方法"),
        ("P0", "Boiling_Point (沸点)", "挥发性与高温液程上限", "自动采集 + 强制核对测定压力 (kPa)"),
        ("P0", "Melting_Point (熔点)", "常温液态及低温适用性", "自动采集 + 多源交叉核对"),
        ("P0", "Vapor_Pressure (蒸气压)", "挥发风险量化", "自动采集 + 强制核对测定温度 (°C)"),
        ("P0", "Viscosity (动力黏度)", "传质与高温流动性", "自动采集 + 强制核对温度与单位，严禁跨温度平均"),
        ("P1", "Dielectric_Constant (介电常数)", "溶剂极性与解离参照", "自动采集 + 温度核对"),
        ("P1", "Decomposition_Temperature (热分解温度)", "热稳定性证据", "文献与 DSC/TGA 方法人工核验"),
        ("P1", "Heat_Of_Combustion (燃烧热)", "热释放参考", "原始量热实验出处核验"),
        ("P1", "Self_Extinguishing_Time (自熄时间)", "配方阻燃评价", "文献或实验录入（须区分是否质量归一化 s/g）"),
        ("P2", "Oxidation_Stability (氧化稳定电位)", "高电压适配性", "体系级/界面级实验记录，严禁归入单分子"),
    ]
    st.subheader("📋 分级物性采集优先级规划")
    st.dataframe(
        pd.DataFrame(
            priority_rows, columns=["优先级", "物性标准名", "研究用途", "Stage 5.3 采集与核验策略"]
        ),
        width="stretch",
        hide_index=True,
    )


if __name__ == "__main__":
    from ui.services import get_active_workbench_service

    render_property_collector_page(get_active_workbench_service())
