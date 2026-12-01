"""物性记录分层可读表格组件 (Stage 5.1)。

严格分离：
1. 纯物质实验物性 (`Pure_Molecule` + `Experimental`)
2. 纯物质预测/理论计算物性 (`Pure_Molecule` + `Predicted` / `Calculated`)
3. 电解液配方与电极界面体系物性 (`Electrolyte_Formulation` / `Electrode_Interface` / `Mixture`)
"""

from __future__ import annotations

import pandas as pd
import streamlit as st

from .status_explainer import explain_quality_flags

DATA_TYPE_ZH: dict[str, str] = {
    "Experimental": "实验测定 (Experimental)",
    "Predicted": "模型预测/外推 (Predicted)",
    "Calculated": "量化/理论计算 (Calculated)",
}

VERIFICATION_ZH: dict[str, str] = {
    "Verified_Primary": "已核对一手文献原文",
    "Verified_DB_Record": "已核对权威数据库/综述",
    "Verified": "已核对记录",
    "Pending_Verification": "待核验原始出处",
    "Test_Sample_Only": "结构测试样本(不参筛)",
    "Mock_Excluded": "模拟演示数据(已隔离)",
}


def format_property_dataframe_zh(
    df: pd.DataFrame, include_formulation_cols: bool = False
) -> pd.DataFrame:
    """将底层物性表转换为中文字段、带完整测试条件与证据说明的只读展示表。"""
    if df.empty:
        return pd.DataFrame()

    rows: list[dict[str, str]] = []
    for _, r in df.iterrows():
        is_missing = str(r.get("Missing_Flag", "")).lower() == "true"
        if is_missing:
            std_disp = "缺失 (未填补)"
            raw_disp = "—"
        else:
            unc = f" ± {r['Uncertainty']}" if str(r.get("Uncertainty", "")).strip() else ""
            std_disp = f"{r.get('Standard_Value', '')} {r.get('Standard_Unit', '')}{unc}".strip()
            raw_disp = f"{r.get('Raw_Value', '')} {r.get('Raw_Unit', '')}".strip()

        elig = str(r.get("Screening_Eligible", "")).lower() == "true"
        dtype = str(r.get("Data_Type", ""))
        ver = str(r.get("Record_Verification_Status", ""))
        qflag = str(r.get("Quality_Flag", "")) or "Clean"

        if elig:
            gate_disp = "🟢 基础实验准入"
        elif ver == "Mock_Excluded":
            gate_disp = "⚫ MOCK隔离"
        elif ver == "Pending_Verification":
            gate_disp = "🟡 待核验暂缓"
        elif dtype == "Predicted":
            gate_disp = "🔵 预测通道独立展示"
        elif dtype == "Calculated":
            gate_disp = "🔵 计算通道独立展示"
        else:
            gate_disp = "🟠 条件受限/冲突冻结"

        cond_parts: list[str] = []
        if str(r.get("Temperature_C", "")).strip():
            cond_parts.append(f"T={r['Temperature_C']} °C")
        if str(r.get("Pressure_kPa", "")).strip():
            cond_parts.append(f"P={r['Pressure_kPa']} kPa")
        if str(r.get("Test_Method", "")).strip():
            cond_parts.append(f"方法={r['Test_Method']}")
        if str(r.get("Measurement_Condition", "")).strip():
            cond_parts.append(str(r["Measurement_Condition"]))

        item: dict[str, str] = {
            "记录编号": str(r.get("Property_ID", "")),
        }
        if include_formulation_cols:
            item["测量对象"] = str(r.get("Measurement_Object", ""))
            item["关联配方"] = (
                f"{r.get('Formulation_ID', '')} ({r.get('Formulation_Name', '')})".strip(" ()")
            )

        item.update(
            {
                "物性名称": str(r.get("Property_Name", "")),
                "标准数值": std_disp,
                "原始记录值": raw_disp,
                "测定条件与方法": " | ".join(cond_parts) or "未注明 (Unknown)",
                "数据类型": DATA_TYPE_ZH.get(dtype, dtype),
                "核验状态": VERIFICATION_ZH.get(ver, ver),
                "溯源层级": str(r.get("Provenance_Tier", "")),
                "质量说明": explain_quality_flags(qflag),
                "基础门禁": gate_disp,
                "来源定位": f"{r.get('Source_ID', '')} ({r.get('External_Record_ID') or r.get('Source_Name', '')})",
            }
        )
        rows.append(item)

    return pd.DataFrame(rows)


def render_property_section(
    title: str,
    df: pd.DataFrame,
    empty_hint: str,
    include_formulation_cols: bool = False,
    scientific_notice: str = "",
) -> None:
    st.markdown(f"#### {title}")
    if scientific_notice:
        st.caption(scientific_notice)
    if df.empty:
        st.info(empty_hint)
        return
    disp_df = format_property_dataframe_zh(
        df, include_formulation_cols=include_formulation_cols
    )
    st.dataframe(disp_df, width="stretch", hide_index=True)
