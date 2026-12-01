"""分子详情卡片与暂存候选分子核验卡片组件 (Stage 5.1 & 5.2)。"""

from __future__ import annotations

from typing import Any

import pandas as pd
import streamlit as st

from .property_table import render_property_section
from .status_explainer import (
    explain_import_status,
    explain_molecule_role,
)
from .structure_viewer import (
    render_2d_structure,
    render_uploaded_vs_canonical_structures,
)


def render_molecule_detail_card(bundle: dict[str, Any]) -> None:
    """展示已入库分子的完整二维结构、RDKit 结构描述符、官能团追溯与严格分层的物性档案。"""
    mol = bundle["molecule"]
    pure_exp_df: pd.DataFrame = bundle["pure_experimental_df"]
    pure_pred_calc_df: pd.DataFrame = bundle["pure_predicted_or_calculated_df"]
    form_df: pd.DataFrame = bundle["formulation_or_interface_df"]

    mol_id = str(mol.get("Molecule_ID", ""))
    role_str = str(mol.get("Molecule_Status") or "Candidate")
    role_info = explain_molecule_role(role_str)
    cid_str = str(mol.get("PubChem_CID") or "").strip()

    with st.container(border=True):
        h_col1, h_col2 = st.columns([3, 1])
        with h_col1:
            st.subheader(f"[{mol_id}] {mol.get('Name', '')}")
            st.caption(
                f"研究角色：**{role_info['label_zh']}** —— {role_info['meaning']}"
            )
        with h_col2:
            if cid_str:
                st.link_button(
                    f"🔗 打开 PubChem (CID {cid_str})",
                    f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid_str}",
                    width="stretch",
                )

        top_left, top_right = st.columns([1.15, 1.85])
        with top_left:
            render_2d_structure(
                smiles_or_inchi=str(mol.get("SMILES", "")),
                caption=f"{mol.get('Formula', '')} | RDKit 规范化二维结构",
                width=320,
                height=230,
                download_key=mol_id,
            )
        with top_right:
            st.markdown("##### 分子身份与结构溯源")
            id_rows = [
                ("常用别名 (Aliases)", str(mol.get("Aliases") or "—")),
                ("CAS 登记号", str(mol.get("CAS") or "未录入")),
                ("研究目标标签 (Target_Tags)", str(mol.get("Target_Tags") or "未标注")),
                ("分子式 (Formula)", str(mol.get("Formula") or "—")),
                ("规范化 SMILES", str(mol.get("SMILES") or "—")),
                ("原始输入 SMILES", str(mol.get("Raw_SMILES") or mol.get("SMILES") or "—")),
                ("27 位唯一主键 InChIKey", str(mol.get("InChIKey") or "—")),
                ("化学状态检查 (Structure_Flags)", str(mol.get("Structure_Flags") or "Neutral_Single_Component")),
                ("官能团分类 (Functional_Groups)", str(mol.get("Functional_Groups") or "Unclassified")),
                ("SMARTS 命中规则追溯", str(mol.get("Matched_Rule_IDs") or "—")),
                ("来源编号与录入路径", f"{mol.get('Source_ID', '')} | {mol.get('Record_Origin', '')}"),
            ]
            if str(mol.get("Notes") or "").strip():
                id_rows.append(("备注说明", str(mol["Notes"])))
            st.dataframe(
                pd.DataFrame(id_rows, columns=["属性字段", "记录内容"]),
                width="stretch",
                hide_index=True,
            )

        st.divider()
        st.markdown("##### 本地 RDKit 统一重算结构描述符")
        st.info(
            "🔬 **科学边界提示**：下方 RDKit 计算描述符（如 `TPSA`、`RDKit_Crippen_LogP`、分子量等）仅反映单分子拓扑与极性特征，"
            "可用于化学空间 PCA 分析与结构初筛线索，**绝不能代替实验测定的阻燃性、热分解稳定性或高电压氧化稳定性证据**。"
        )
        m1, m2, m3, m4, m5 = st.columns(5)
        m1.metric("分子量 MW", f"{mol.get('Molecular_Weight', '—')}")
        m2.metric("精确质量 Exact Mass", f"{mol.get('Exact_Mass', '—')}")
        m3.metric("极性表面积 TPSA (Å²)", f"{mol.get('TPSA', '—')}")
        m4.metric("RDKit_Crippen_LogP", f"{mol.get('RDKit_Crippen_LogP', '—')}")
        m5.metric("HBD / HBA", f"{mol.get('HBD', '0')} / {mol.get('HBA', '0')}")

        n1, n2, n3, n4, n5 = st.columns(5)
        n1.metric("可旋转键数", f"{mol.get('Rotatable_Bonds', '—')}")
        n2.metric("重原子数", f"{mol.get('Heavy_Atom_Count', '—')}")
        n3.metric("总环数 / 芳香环", f"{mol.get('Ring_Count', '0')} / {mol.get('Aromatic_Ring_Count', '0')}")
        n4.metric("饱和碳比例 Csp3", f"{mol.get('Fraction_Csp3', '—')}")
        n5.metric("拓扑复杂度 BertzCT", f"{mol.get('Bertz_CT', '—')}")

        st.divider()
        tab_exp, tab_pred, tab_form = st.tabs(
            [
                f"🧪 纯溶剂实验物性 ({len(pure_exp_df)})",
                f"📐 纯溶剂预测/理论计算 ({len(pure_pred_calc_df)})",
                f"🔋 参与的电解液配方/界面体系 ({len(form_df)})",
            ]
        )
        with tab_exp:
            render_property_section(
                title="1. 纯物质单分子实验测定记录 (Measurement_Object = Pure_Molecule, Experimental)",
                df=pure_exp_df,
                empty_hint="当前分子暂无已录入的纯物质实验物性记录。",
                include_formulation_cols=False,
                scientific_notice="多来源独立记录同时保留，不自动取平均；具体能否参与某次筛选由三级动态准入引擎按目标温压与方法实时判定。",
            )
        with tab_pred:
            render_property_section(
                title="2. 纯物质模型预测或量化计算记录 (严禁混入纯实验筛选通道)",
                df=pure_pred_calc_df,
                empty_hint="当前分子暂无独立登记的预测或量化计算物性记录。",
                include_formulation_cols=False,
                scientific_notice="模型外推值 (Predicted) 与量化计算值 (Calculated) 独立展示，绝不标注或混充为实验测定值。",
            )
        with tab_form:
            render_property_section(
                title="3. 参与的电解液配方与电极界面记录 (非单分子固有性质！)",
                df=form_df,
                empty_hint="当前分子暂未关联含盐电解液配方或界面电化学记录。",
                include_formulation_cols=True,
                scientific_notice="离子电导率、氧化稳定性电位等高度依赖锂盐种类、浓度、共溶剂配比、电极及氧化判据，严禁归因为单一纯溶剂固有性质。",
            )


def render_staged_candidate_card(
    row: dict[str, Any] | pd.Series,
    uploaded_molblock: str = "",
) -> None:
    """在 Stage 5.2 分子核验界面展示待审核候选分子的全部必检信息与二维结构图。"""
    qid = str(row.get("Queue_ID", ""))
    imp_status = str(row.get("Import_Status", ""))
    imp_info = explain_import_status(imp_status)
    role_info = explain_molecule_role(str(row.get("Molecule_Status") or "Candidate"))

    with st.container(border=True):
        st.markdown(
            f"#### `{qid}` {row.get('Resolved_Name') or row.get('Input_Name') or '未命名候选分子'}  "
            f"— {imp_info['badge']}"
        )
        st.caption(
            f"导入方式：`{row.get('Input_Channel', '')}` | 匹配路径：`{row.get('Matched_By', '')}` | "
            f"拟定研究角色：**{role_info['label_zh']}** | 来源 DOI：`{row.get('Source_DOI') or '未填写'}`"
        )

        if str(row.get("Error_Or_Conflict_Detail") or "").strip():
            st.warning(f"⚠️ **歧义或待处理原因**：{row['Error_Or_Conflict_Detail']}")
        if str(row.get("Verification_Warnings") or "").strip():
            st.info(f"🔍 **人工确认前核验提示**：{row['Verification_Warnings']}")

        canon_smi = str(row.get("Canonical_SMILES") or "").strip()
        if uploaded_molblock and canon_smi:
            render_uploaded_vs_canonical_structures(
                uploaded_molblock=uploaded_molblock,
                canonical_smiles=canon_smi,
                key_prefix=qid,
            )
        elif canon_smi:
            c_left, c_right = st.columns([1.1, 1.9])
            with c_left:
                render_2d_structure(
                    smiles_or_inchi=canon_smi,
                    caption="RDKit 二维结构预览",
                    width=300,
                    height=210,
                    download_key=qid,
                )
            with c_right:
                _render_candidate_core_table(row)
        else:
            _render_candidate_core_table(row)

        if uploaded_molblock and canon_smi:
            _render_candidate_core_table(row)


def _render_candidate_core_table(row: dict[str, Any] | pd.Series) -> None:
    fields = [
        ("输入名称 / 解析名称", f"{row.get('Input_Name') or '—'}  →  {row.get('Resolved_Name') or '—'}"),
        ("CAS 号", str(row.get("Resolved_CAS") or row.get("Input_CAS") or "—")),
        ("PubChem CID", str(row.get("Candidate_CID") or row.get("Input_CID") or "—")),
        ("Canonical SMILES", str(row.get("Canonical_SMILES") or "—")),
        ("Molecular Formula", str(row.get("Molecular_Formula") or "—")),
        ("Parsed InChIKey", str(row.get("Parsed_InChIKey") or "—")),
        ("化学状态标记", str(row.get("Structure_Flags") or "—")),
        ("Functional Groups", f"{row.get('Functional_Groups') or '—'} ({row.get('Matched_Rule_IDs') or ''})"),
        (
            "RDKit 核心描述符",
            f"MW={row.get('Molecular_Weight') or '—'}, TPSA={row.get('TPSA') or '—'} Å², "
            f"HBD/HBA={row.get('HBD') or '—'}/{row.get('HBA') or '—'}, "
            f"RDKit_Crippen_LogP={row.get('RDKit_Crippen_LogP') or '—'}",
        ),
        ("去重核对结论", f"{row.get('Duplicate_Type') or '—'} {row.get('Existing_Molecule_ID') or ''}".strip()),
        ("Target Tags", str(row.get("Target_Tags") or "—")),
        ("已正式入库编号", str(row.get("Committed_Molecule_ID") or "尚未入库")),
    ]
    st.dataframe(
        pd.DataFrame(fields, columns=["核验项目", "当前值"]),
        width="stretch",
        hide_index=True,
    )
