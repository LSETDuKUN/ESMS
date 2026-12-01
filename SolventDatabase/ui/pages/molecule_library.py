"""页面 02：分子库管理与候选溶剂批量导入核验 (Stage 5.1 & Stage 5.2 核心工作台)。"""

from __future__ import annotations

import io
import json
from pathlib import Path
from typing import Any

import pandas as pd
import streamlit as st

from modules.csv_io import read_csv_safe
from modules.descriptor_calculator import calculate_descriptors
from modules.functional_group import identify_functional_groups
from modules.structure_parser import parse_molecule
from ui.components.source_correction import render_correction
from ui.components.molecule_card import (
    render_molecule_detail_card,
    render_staged_candidate_card,
)
from ui.components.status_explainer import (
    IMPORT_STATUS_INFO,
    format_readable_error,
    render_page_state_banner,
)
from ui.components.structure_viewer import render_2d_structure
from ui.services.molecule_service import (
    IMPORT_STATUS_VALUES,
    MOLECULE_IMPORT_TEMPLATE_COLUMNS,
    MoleculeWorkbenchService,
    parse_mol_or_sdf_content,
)

PRESET_TARGET_TAGS: list[str] = [
    "Flame_Retardant",
    "High_Temperature",
    "High_Voltage",
    "Sulfonamide_Cosolvent",
    "Baseline_Reference",
]


def _set_lib_state(state: str, msg: str) -> None:
    st.session_state["mol_lib_state"] = state
    st.session_state["mol_lib_msg"] = msg


def render_molecule_library_page(service: MoleculeWorkbenchService) -> None:
    st.title("🧪 分子库管理与候选溶剂导入核验 (Molecule Library)")
    st.caption(
        "支持本地唯一分子库检索、二维结构与分层物性卡片查看、多通道候选分子批量导入预演及人工消歧入库。"
    )

    cur_state = st.session_state.get("mol_lib_state", "Idle")
    cur_msg = st.session_state.get(
        "mol_lib_msg",
        "浏览与检索均为严格只读操作；候选分子预演仅写入 staging 暂存队列，经人工确认后才会写入正式主库。",
    )
    render_page_state_banner(cur_state, cur_msg)

    queue_df = service.load_import_queue()
    pending_cnt = (
        int(
            queue_df["Import_Status"]
            .isin(["Pending_Identity_Check", "Ambiguous_Identity", "Needs_Structure_Fix"])
            .sum()
        )
        if not queue_df.empty
        else 0
    )

    tab_browse, tab_import, tab_verify = st.tabs(
        [
            "🔎 1. 已入库分子检索与详情卡片",
            "📥 2. 候选分子多通道导入预演",
            f"✅ 3. 结构核验、消歧与正式入库 (待处理: {pending_cnt})",
        ]
    )

    with tab_browse:
        _render_browse_tab(service)

    with tab_import:
        _render_import_tab(service)

    with tab_verify:
        _render_verify_tab(service)


# =============================================================================
# Tab 1: 已入库分子只读浏览、二维结构详情卡片与 Morgan 相似性检索
# =============================================================================
def _render_browse_tab(service: MoleculeWorkbenchService) -> None:
    all_mols = service.db_manager.load_molecules_db()
    if all_mols.empty:
        st.warning("当前主分子库 `data/molecules.csv` 为空。")
        return

    with st.container(border=True):
        f1, f2, f3, f4, f5 = st.columns([1.6, 1.0, 1.1, 1.1, 0.9])
        kw = f1.text_input(
            "关键词检索",
            placeholder="名称 / 别名 / 编号 / SMILES / InChIKey / CID",
            key="browse_kw",
        )
        cas_q = f2.text_input("CAS 号精确匹配", placeholder="如 512-56-1", key="browse_cas")
        fg_q = f3.text_input(
            "官能团或规则号", placeholder="如 Phosphate_Ester / FG_004", key="browse_fg"
        )
        tag_opt = f4.selectbox(
            "研究目标标签",
            options=["", "Flame_Retardant", "High_Temperature", "High_Voltage", "Baseline_Reference"],
            format_func=lambda x: "全部目标" if x == "" else x,
            key="browse_target",
        )
        role_opt = f5.selectbox(
            "分子筛选角色",
            options=["", "Candidate", "Reference", "Excluded"],
            format_func=lambda x: "全部角色" if x == "" else x,
            key="browse_role",
        )

    matched_df = service.search_molecules_df(
        keyword=kw,
        cas=cas_q,
        group_or_rule=fg_q,
        target_tag=tag_opt,
        molecule_status=role_opt,
    )

    head_col1, head_col2 = st.columns([3, 1])
    head_col1.markdown(f"**检索结果：共匹配 `{len(matched_df)}` / `{len(all_mols)}` 个已入库唯一分子**")
    if not matched_df.empty:
        csv_bytes = matched_df.to_csv(index=False, encoding="utf-8-sig", lineterminator="\r\n").encode(
            "utf-8-sig"
        )
        head_col2.download_button(
            "📥 导出当前分子列表 CSV",
            data=csv_bytes,
            file_name="molecules_filtered_export.csv",
            mime="text/csv",
            width="stretch",
            key="dl_filtered_molecules",
        )

    if matched_df.empty:
        st.info("未找到符合筛选条件的已入库分子。您可以切换至“候选分子多通道导入预演”标签页检索并补充新分子。")
        return

    display_cols = [
        "Molecule_ID",
        "Name",
        "Aliases",
        "Molecule_Status",
        "CAS",
        "Formula",
        "Molecular_Weight",
        "TPSA",
        "RDKit_Crippen_LogP",
        "Functional_Groups",
        "Target_Tags",
    ]
    st.dataframe(matched_df[display_cols], width="stretch", hide_index=True)

    st.divider()
    options = matched_df["Molecule_ID"].tolist()
    label_map = {
        str(r["Molecule_ID"]): f"{r['Molecule_ID']} | {r['Name']} ({r['Aliases'] or r['Formula']})"
        for _, r in matched_df.iterrows()
    }
    selected_mol_id = st.selectbox(
        "🔍 选择分子查看二维结构、RDKit 描述符与分层物性详情卡片",
        options=options,
        format_func=lambda mid: label_map.get(mid, mid),
        key="selected_detail_mol_id",
    )

    if selected_mol_id:
        bundle = service.get_molecule_detail_bundle(selected_mol_id)
        if bundle is not None:
            render_molecule_detail_card(bundle)
            render_correction(service,bundle['molecule'])

            with st.expander("🧬 基于 Morgan 指纹 (ECFP4, 2048 bits) 检索库内结构最相似分子", expanded=False):
                top_k = st.slider("返回相似分子数量 (Top-K)", min_value=3, max_value=12, value=5, key="sim_topk")
                sim_df = service.find_similar_molecules_df(
                    query_smiles=str(bundle["molecule"]["SMILES"]), top_k=top_k
                )
                st.dataframe(sim_df, width="stretch", hide_index=True)


# =============================================================================
# Tab 2: 四种候选分子导入方式预演（仅进入 molecule_import_queue.csv，不写主库）
# =============================================================================
def _render_import_tab(service: MoleculeWorkbenchService) -> None:
    st.info(
        "💡 **安全导入原则**：第一版支持 **① 名称/CAS、② PubChem CID、③ 文献 SMILES、④ ChemDraw 导出的 MOL/SDF 文件** 四种可靠方式。"
        "暂不开放“论文截图自动 OCR 识别直接入库”（防止漏识别氟原子、电荷或立体构型污染描述符）。"
        "所有预演结果先写入 `data/staging/molecule_import_queue.csv`，经人工核对确认后才会写入正式主库。"
    )

    mode_sub1, mode_sub2, mode_sub3 = st.tabs(
        [
            "✍️ 方式 A：单条分子检索 / SMILES 录入",
            "📋 方式 B：CSV 候选清单批量导入预演（支持 50+ 分子）",
            "🧪 方式 C：ChemDraw `.mol` / `.sdf` 结构文件导入",
        ]
    )

    # --- 方式 A：单分子录入或即时预览 ---
    with mode_sub1:
        with st.form("single_candidate_stage_form", clear_on_submit=False):
            st.markdown("##### 单条候选溶剂身份与结构录入（可填名称/CAS、CID 或直接填文献 SMILES）")
            r1c1, r1c2, r1c3 = st.columns(3)
            in_name = r1c1.text_input("英文名称 (Name)", placeholder="如 Fluoroethylene carbonate")
            in_cas = r1c2.text_input("CAS 号 (可选)", placeholder="如 114435-02-8")
            in_cid = r1c3.text_input("PubChem CID (可选)", placeholder="如 9990373")

            r2c1, r2c2 = st.columns([2, 1])
            in_smiles = r2c1.text_input(
                "SMILES 或 InChI（文献新分子推荐填写，支持本地离线解析）",
                placeholder="如 O=C1OCC(F)O1",
            )
            in_aliases = r2c2.text_input("缩写/常用别名 (分号分隔)", placeholder="如 FEC")

            r3c1, r3c2, r3c3 = st.columns([1.4, 0.8, 1.2])
            sel_tags = r3c1.multiselect(
                "预设研究目标标签",
                options=PRESET_TARGET_TAGS,
                default=["Flame_Retardant"],
            )
            in_role = r3c2.selectbox(
                "拟定研究角色 (Molecule_Status)",
                options=["Candidate", "Reference", "Excluded"],
            )
            in_doi = r3c3.text_input(
                "结构文献来源 DOI / URL",
                placeholder="如 10.1021/cr500003w",
            )
            in_notes = st.text_input("备注说明 (可选)", placeholder="记录分子来源背景或特殊溶剂化设计意图")
            use_pubchem_single = st.checkbox(
                "启用 PubChem PUG REST 在线身份检索与交叉校验",
                value=True,
                key="single_use_pubchem",
            )

            b_col1, b_col2 = st.columns(2)
            preview_only_btn = b_col1.form_submit_button(
                "👁️ 仅本地即时预览 SMILES 结构与描述符（不进队列）", width="stretch"
            )
            stage_single_btn = b_col2.form_submit_button(
                "📥 解析并加入导入审核队列", type="primary", width="stretch"
            )

        if preview_only_btn:
            if not in_smiles.strip():
                st.warning("本地即时预览需填写 SMILES 或 InChI；若仅知名称/CAS，请点击右侧“解析并加入导入审核队列”。")
            else:
                parsed = parse_molecule(
                    {"Name": in_name, "Aliases": in_aliases, "CAS": in_cas, "Raw_SMILES": in_smiles}
                )
                if not parsed["is_valid"]:
                    _set_lib_state("Failed", format_readable_error(parsed["error"]))
                    st.error(format_readable_error(parsed["error"]))
                else:
                    desc = calculate_descriptors(parsed["Canonical_SMILES"])
                    fg = identify_functional_groups(parsed["Canonical_SMILES"])
                    _set_lib_state("Completed", f"已完成 `{parsed['Name']}` 本地即时结构试算（未写入任何文件）。")
                    p_left, p_right = st.columns([1, 2])
                    with p_left:
                        render_2d_structure(
                            smiles_or_inchi=parsed["Canonical_SMILES"],
                            caption=f"{parsed['Formula']} | {parsed['InChIKey']}",
                        )
                    with p_right:
                        st.json(
                            {
                                "Canonical_SMILES": parsed["Canonical_SMILES"],
                                "Formula": parsed["Formula"],
                                "InChIKey": parsed["InChIKey"],
                                "Structure_Flags": parsed["Structure_Flags"],
                                "Functional_Groups": fg["matched_categories"],
                                "Matched_Rule_IDs": fg["trace_summary"],
                                "RDKit_Descriptors": {
                                    k: v for k, v in desc.items() if k not in {"is_valid", "error"}
                                },
                            }
                        )

        if stage_single_btn:
            try:
                res = service.stage_candidates(
                    candidates=[
                        {
                            "Name": in_name,
                            "CAS": in_cas,
                            "PubChem_CID": in_cid,
                            "SMILES": in_smiles,
                            "Aliases": in_aliases,
                            "Target_Tags": "; ".join(sel_tags),
                            "Molecule_Status": in_role,
                            "Source_DOI": in_doi,
                            "Notes": in_notes,
                        }
                    ],
                    use_pubchem=use_pubchem_single,
                    batch_label="SINGLE",
                )
                _set_lib_state(res["page_status"], res["message"])
                st.rerun()
            except Exception as exc:
                msg = format_readable_error(exc)
                _set_lib_state("Failed", msg)
                st.error(msg)

    # --- 方式 B：CSV 批量导入预演 ---
    with mode_sub2:
        tpl_path = service.data_dir / "templates" / "molecule_import_template.csv"
        if tpl_path.exists():
            st.download_button(
                "📄 下载候选分子批量导入 CSV 模板 (Excel 兼容 UTF-8 BOM)",
                data=tpl_path.read_bytes(),
                file_name="molecule_import_template.csv",
                mime="text/csv",
                key="dl_mol_import_template",
            )
        st.caption(
            f"模板标准字段：`{', '.join(MOLECULE_IMPORT_TEMPLATE_COLUMNS)}`（允许部分字段为空；若查不到结构将保留在待补结构队列，绝不自动编造 SMILES）。"
        )

        uploaded_csv = st.file_uploader(
            "上传候选分子清单 CSV 文件（支持单次 50+ 候选分子增量预演）",
            type=["csv"],
            key="batch_csv_uploader",
        )
        b_opt1, b_opt2 = st.columns(2)
        use_pubchem_batch = b_opt1.checkbox(
            "对缺少 SMILES 的记录调用 PubChem 在线检索身份",
            value=True,
            key="batch_use_pubchem",
        )
        force_refresh = b_opt2.checkbox(
            "忽略本地 PubChem 缓存并强制重新请求外部接口",
            value=False,
            key="batch_force_refresh",
        )

        if uploaded_csv is not None:
            try:
                raw_bytes = uploaded_csv.getvalue()
                try:
                    preview_df = pd.read_csv(
                        io.BytesIO(raw_bytes), dtype=str, keep_default_na=False, encoding="utf-8-sig"
                    )
                except UnicodeDecodeError:
                    preview_df = pd.read_csv(
                        io.BytesIO(raw_bytes), dtype=str, keep_default_na=False, encoding="gb18030"
                    )
                st.markdown(f"**已读取上传文件 `{uploaded_csv.name}`：共 `{len(preview_df)}` 行候选记录**")
                st.dataframe(preview_df.head(20), width="stretch", hide_index=True)

                if st.button(
                    f"🚀 开始批量预演解析全部 {len(preview_df)} 条候选分子（写入暂存队列）",
                    type="primary",
                    key="run_csv_batch_stage_btn",
                ):
                    prog = st.progress(0.0, text="正在准备批量预演...")

                    def _on_step(done: int, total: int, txt: str) -> None:
                        prog.progress(done / max(total, 1), text=txt)

                    rows_in = [
                        {**r.to_dict(), "Input_Channel": "CSV_Batch"}
                        for _, r in preview_df.iterrows()
                    ]
                    res = service.stage_candidates(
                        candidates=rows_in,
                        use_pubchem=use_pubchem_batch,
                        force_refresh_cache=force_refresh,
                        batch_label="CSV_BATCH",
                        progress_callback=_on_step,
                    )
                    _set_lib_state(res["page_status"], res["message"])
                    st.rerun()
            except Exception as exc:
                err_txt = format_readable_error(exc)
                _set_lib_state("Failed", err_txt)
                st.error(err_txt)

    # --- 方式 C：MOL / SDF 文件上传导入 ---
    with mode_sub3:
        st.markdown(
            "支持上传 ChemDraw、MarvinSketch 等结构编辑器导出的 `.mol` 或多分子 `.sdf` 文件；"
            "系统将在核验页**并排展示上传原始二维结构与 RDKit 规范化重绘结构**供对照论文原文核查。"
        )
        uploaded_mols = st.file_uploader(
            "上传一个或多个 `.mol` / `.sdf` 结构文件",
            type=["mol", "sdf"],
            accept_multiple_files=True,
            key="mol_sdf_uploader",
        )
        m_c1, m_c2, m_c3 = st.columns(3)
        sdf_tags = m_c1.multiselect(
            "默认目标标签（若 SDF 属性未自带）",
            options=PRESET_TARGET_TAGS,
            default=["Sulfonamide_Cosolvent"],
            key="sdf_default_tags",
        )
        sdf_role = m_c2.selectbox(
            "默认研究角色",
            options=["Candidate", "Reference", "Excluded"],
            key="sdf_default_role",
        )
        sdf_doi = m_c3.text_input(
            "来源论文 DOI（如 10.1038/...）",
            key="sdf_default_doi",
        )
        sdf_pubchem = st.checkbox(
            "尝试联网关联 PubChem CID（新合成未收录分子仍可离线完成解析）",
            value=False,
            key="sdf_use_pubchem",
        )

        if uploaded_mols and st.button(
            "📥 解析上传的 MOL/SDF 结构并加入审核队列",
            type="primary",
            key="run_mol_sdf_stage_btn",
        ):
            try:
                extracted_all: list[dict[str, Any]] = []
                for uf in uploaded_mols:
                    extracted_all.extend(
                        parse_mol_or_sdf_content(
                            content=uf.getvalue(),
                            source_filename=uf.name,
                            default_target_tags="; ".join(sdf_tags),
                            default_molecule_status=sdf_role,
                            default_source_doi=sdf_doi,
                        )
                    )
                res = service.stage_candidates(
                    candidates=extracted_all,
                    use_pubchem=sdf_pubchem,
                    batch_label="MOL_SDF",
                )
                _set_lib_state(res["page_status"], res["message"])
                st.rerun()
            except Exception as exc:
                err_txt = format_readable_error(exc)
                _set_lib_state("Failed", err_txt)
                st.error(err_txt)


# =============================================================================
# Tab 3: 候选队列核验、多候选消歧、人工确认与安全入库
# =============================================================================
def _render_verify_tab(service: MoleculeWorkbenchService) -> None:
    queue_df = service.load_import_queue()
    if queue_df.empty:
        st.info("当前 `data/staging/molecule_import_queue.csv` 暂存队列为空。请先在标签页 2 导入候选分子。")
        return

    # 队列总体状态统计卡片
    st_counts = queue_df["Import_Status"].value_counts().to_dict()
    uncommitted_confirmed = int(
        (
            (queue_df["Import_Status"] == "Identity_Confirmed")
            & (queue_df["Committed_Molecule_ID"] == "")
        ).sum()
    )
    already_committed = int((queue_df["Committed_Molecule_ID"] != "").sum())

    k1, k2, k3, k4, k5, k6 = st.columns(6)
    k1.metric("队列总记录", f"{len(queue_df)}")
    k2.metric("待核对结构", f"{st_counts.get('Pending_Identity_Check', 0)}")
    k3.metric("多候选/冲突歧义", f"{st_counts.get('Ambiguous_Identity', 0)}")
    k4.metric("待补结构/需修正", f"{st_counts.get('Needs_Structure_Fix', 0)}")
    k5.metric("已确认待入库", f"{uncommitted_confirmed}")
    k6.metric("已完成正式入库", f"{already_committed}")

    # 顶部快捷批量操作栏
    act_col1, act_col2, act_col3, act_col4 = st.columns([1.2, 1.2, 1.2, 1.4])
    reviewer_name = act_col1.text_input(
        "当前审核人标识", value="Local_Researcher", key="queue_reviewer_name"
    )
    status_filter = act_col2.selectbox(
        "按导入状态筛选队列",
        options=["ALL", *IMPORT_STATUS_VALUES],
        format_func=lambda s: (
            "全部状态"
            if s == "ALL"
            else f"{IMPORT_STATUS_INFO[s]['label_zh']} ({s})"
        ),
        key="queue_status_filter",
    )

    if act_col3.button("🔄 断点重试网络中断项", width="stretch", key="btn_retry_network"):
        r_res = service.retry_unfinished_queue_items()
        _set_lib_state(
            "Completed" if r_res["retried_count"] >= 0 else "Failed",
            f"断点重试完成：共重试 {r_res['retried_count']} 条，新解析成功 {r_res['resolved_count']} 条。",
        )
        st.rerun()

    if act_col4.button(
        f"💾 正式写入全部已确认分子 ({uncommitted_confirmed} 条)",
        type="primary",
        disabled=(uncommitted_confirmed == 0),
        width="stretch",
        key="btn_commit_confirmed_db",
    ):
        try:
            c_res = service.commit_confirmed_molecules(reviewer=reviewer_name)
            _set_lib_state("Completed", c_res.get("message", "入库完成"))
            st.rerun()
        except Exception as exc:
            err_txt = format_readable_error(exc)
            _set_lib_state("Failed", err_txt)
            st.error(err_txt)

    view_df = (
        queue_df[queue_df["Import_Status"] == status_filter].copy()
        if status_filter != "ALL"
        else queue_df.copy()
    )
    if view_df.empty:
        st.info("当前筛选条件下没有队列记录。")
        return

    # 使用应用自管副本配合 st.form 提交批量勾选（遵循任务书 3.1.2 节不直接篡改 data_editor 内部 state 规范）
    with st.form("batch_queue_decision_form", clear_on_submit=False):
        st.markdown("##### 队列总览与批量核验操作（勾选行后点击底部按钮集中提交）")
        editor_copy = pd.DataFrame(
            {
                "选择": [False] * len(view_df),
                "Queue_ID": view_df["Queue_ID"].tolist(),
                "Import_Status": view_df["Import_Status"].tolist(),
                "Input_Name": view_df["Input_Name"].tolist(),
                "Resolved_Name": view_df["Resolved_Name"].tolist(),
                "Resolved_CAS": view_df["Resolved_CAS"].tolist(),
                "Candidate_CID": view_df["Candidate_CID"].tolist(),
                "Molecular_Formula": view_df["Molecular_Formula"].tolist(),
                "Functional_Groups": view_df["Functional_Groups"].tolist(),
                "Duplicate_Type": view_df["Duplicate_Type"].tolist(),
                "Molecule_Status": view_df["Molecule_Status"].tolist(),
                "Source_DOI": view_df["Source_DOI"].tolist(),
                "Committed_Molecule_ID": view_df["Committed_Molecule_ID"].tolist(),
            }
        )
        edited_table = st.data_editor(
            editor_copy,
            width="stretch",
            hide_index=True,
            disabled=[
                "Queue_ID",
                "Import_Status",
                "Input_Name",
                "Resolved_Name",
                "Resolved_CAS",
                "Candidate_CID",
                "Molecular_Formula",
                "Functional_Groups",
                "Duplicate_Type",
                "Molecule_Status",
                "Source_DOI",
                "Committed_Molecule_ID",
            ],
            key="queue_batch_selector_editor",
        )
        batch_note = st.text_input("批量审核备注 (可选)", placeholder="如：已核对二维结构与官能团无误")
        fb1, fb2 = st.columns(2)
        confirm_selected_btn = fb1.form_submit_button(
            "✅ 将勾选记录设为“结构已确认 (Identity_Confirmed)”", width="stretch"
        )
        reject_selected_btn = fb2.form_submit_button(
            "🚫 将勾选记录设为“拒绝入库 (Rejected)”", width="stretch"
        )

    if confirm_selected_btn or reject_selected_btn:
        chosen_qids = edited_table.loc[edited_table["选择"] == True, "Queue_ID"].tolist()  # noqa: E712
        if not chosen_qids:
            st.warning("请先在上方表格第一列勾选至少一条记录。")
        else:
            target_dec = "Identity_Confirmed" if confirm_selected_btn else "Rejected"
            d_res = service.set_queue_review_decision(
                queue_ids=chosen_qids,
                decision=target_dec,
                review_note=batch_note,
                reviewer=reviewer_name,
            )
            if d_res["blocked"]:
                _set_lib_state(
                    "Partial_Success",
                    f"已更新 {d_res['updated_count']} 条；另有 {len(d_res['blocked'])} 条因存在歧义或缺少有效结构被拦截: {d_res['blocked']}",
                )
            else:
                _set_lib_state(
                    "Completed",
                    f"已成功将 {d_res['updated_count']} 条记录更新为 `{target_dec}`。",
                )
            st.rerun()

    st.divider()
    st.subheader("🔬 单条候选分子精细结构核验、歧义消除与修订工作区")
    q_options = view_df["Queue_ID"].tolist()
    q_labels = {
        str(r["Queue_ID"]): (
            f"{r['Queue_ID']} | [{r['Import_Status']}] "
            f"{r['Resolved_Name'] or r['Input_Name'] or '未命名'} "
            f"({r['Molecular_Formula'] or '待解析结构'})"
        )
        for _, r in view_df.iterrows()
    }
    active_qid = st.selectbox(
        "选择要逐项核对二维结构、消解 CID 冲突或补充 SMILES 的队列记录",
        options=q_options,
        format_func=lambda q: q_labels.get(q, q),
        key="active_inspect_queue_id",
    )

    if active_qid:
        sel_row = view_df[view_df["Queue_ID"] == active_qid].iloc[0]
        mol_block_str = service.get_uploaded_molblock(sel_row)
        render_staged_candidate_card(sel_row, uploaded_molblock=mol_block_str)

        # 若为 Ambiguous_Identity 且含多个候选 CID，渲染多候选二维结构并排预览供人工甄别！
        cand_list: list[dict[str, Any]] = []
        if str(sel_row.get("Candidates_Preview_JSON") or "").strip():
            try:
                cand_list = json.loads(str(sel_row["Candidates_Preview_JSON"]))
            except Exception:
                cand_list = []

        if cand_list:
            st.markdown("##### 🧩 多候选 PubChem CID 二维结构对照面板（请对照原文核实后在下方表单选定）")
            cols = st.columns(min(len(cand_list), 3))
            for idx_c, c_item in enumerate(cand_list):
                with cols[idx_c % len(cols)]:
                    with st.container(border=True):
                        st.markdown(
                            f"**CID `{c_item.get('CID')}`** — {c_item.get('Title') or c_item.get('IUPACName') or ''}"
                        )
                        st.caption(
                            f"分子式：`{c_item.get('MolecularFormula', '')}` | InChIKey：`{c_item.get('InChIKey', '')}`"
                        )
                        render_2d_structure(
                            smiles_or_inchi=str(c_item.get("PubChem_SMILES", "")),
                            width=240,
                            height=180,
                        )
                        st.code(str(c_item.get("PubChem_SMILES", "")), language="text")

        is_committed = bool(str(sel_row.get("Committed_Molecule_ID") or "").strip())
        if is_committed:
            st.success(
                f"该记录已正式写入主分子库，分配编号为 **{sel_row['Committed_Molecule_ID']}**（来源编号 `{sel_row['Committed_Source_ID']}`）。"
            )
        else:
            with st.form(f"edit_resolve_form_{active_qid}", clear_on_submit=False):
                st.markdown(f"##### ✏️ 修正 / 消歧 / 人工确认表单（针对 `{active_qid}`）")
                cid_choices = [""] + [str(c.get("CID")) for c in cand_list if c.get("CID")]
                ec1, ec2, ec3 = st.columns(3)
                chosen_cid = ec1.selectbox(
                    "选定候选 PubChem CID（若有歧义）",
                    options=cid_choices,
                    format_func=lambda x: "保持当前 / 手工输入结构" if x == "" else f"选用 CID {x}",
                )
                ed_name = ec2.text_input(
                    "确认分子标准英文名",
                    value=str(sel_row.get("Resolved_Name") or sel_row.get("Input_Name") or ""),
                )
                ed_cas = ec3.text_input(
                    "确认 CAS 号",
                    value=str(sel_row.get("Resolved_CAS") or sel_row.get("Input_CAS") or ""),
                )

                ed_smiles = st.text_input(
                    "确认或补充 SMILES（若上方已选定候选 CID，留空将自动提取该 CID 的结构）",
                    value=str(sel_row.get("Canonical_SMILES") or sel_row.get("Input_SMILES") or ""),
                )
                ec4, ec5, ec6 = st.columns(3)
                ed_aliases = ec4.text_input(
                    "别名列表 (分号分隔)",
                    value=str(sel_row.get("Resolved_Aliases") or sel_row.get("Input_Aliases") or ""),
                )
                role_choices = ["Candidate", "Reference", "Excluded"]
                cur_role = str(sel_row.get("Molecule_Status") or "Candidate")
                ed_role = ec5.selectbox(
                    "研究角色 (Molecule_Status)",
                    options=role_choices,
                    index=role_choices.index(cur_role) if cur_role in role_choices else 0,
                )
                ed_doi = ec6.text_input(
                    "来源论文 DOI / URL",
                    value=str(sel_row.get("Source_DOI") or ""),
                )
                ed_tags = st.text_input(
                    "研究目标标签 (分号分隔)",
                    value=str(sel_row.get("Target_Tags") or ""),
                )
                ed_rev_note = st.text_input(
                    "核验依据备注 (必填或建议填写)",
                    value=str(sel_row.get("Review_Note") or ""),
                    placeholder="如：对照原文 Fig.1 化学结构确认无误，非盐类单组分",
                )

                sb1, sb2, sb3 = st.columns(3)
                save_only_btn = sb1.form_submit_button("💾 保存修正并重算描述符", width="stretch")
                save_and_confirm_btn = sb2.form_submit_button(
                    "✅ 保存修正并直接设为“结构已确认”", type="primary", width="stretch"
                )
                reject_one_btn = sb3.form_submit_button("🚫 拒绝此候选分子", width="stretch")

            if reject_one_btn:
                service.set_queue_review_decision(
                    queue_ids=[active_qid],
                    decision="Rejected",
                    review_note=ed_rev_note or "单条检视后拒绝入库",
                    reviewer=reviewer_name,
                )
                _set_lib_state("Completed", f"已将 `{active_qid}` 标记为已拒绝入库 (Rejected)。")
                st.rerun()

            if save_only_btn or save_and_confirm_btn:
                # 若选定了候选 CID，允许用该 CID 的结构覆盖旧冲突 SMILES
                smiles_arg = "" if chosen_cid else ed_smiles
                r_out = service.resolve_or_edit_queue_item(
                    queue_id=active_qid,
                    selected_cid=chosen_cid,
                    edited_name=ed_name,
                    edited_aliases=ed_aliases,
                    edited_cas=ed_cas,
                    edited_smiles=smiles_arg,
                    molecule_status=ed_role,
                    target_tags=ed_tags,
                    source_doi=ed_doi,
                    review_note=ed_rev_note,
                    reviewer=reviewer_name,
                    confirm_after_resolve=save_and_confirm_btn,
                )
                if not r_out["success"]:
                    err_txt = format_readable_error(r_out["error"])
                    _set_lib_state("Failed", err_txt)
                    st.error(err_txt)
                else:
                    _set_lib_state(
                        "Completed",
                        f"已更新 `{active_qid}` -> 当前状态 `{r_out['row']['Import_Status']}`。",
                    )
                    st.rerun()


if __name__ == "__main__":
    from ui.services import get_active_workbench_service

    render_molecule_library_page(get_active_workbench_service())
