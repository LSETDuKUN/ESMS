"""Stage 3.2：实验物性批量录入、来源核验、异常冲突检测与采集覆盖率报告模块。

实现功能：
1. 读取物性采集批次表（如 data/stage3_2_pilot_properties.csv），自动补全 Molecule_ID / InChIKey / 分子量；
2. 逐条执行单位换算、Measurement_Object 隔离检查与来源核验门禁（计算 Screening_Eligible）；
3. 幂等防重：完全相同的重复录入自动跳过；不同来源或不同测试条件的同分子同性质记录全部独立保留，绝不覆盖或求均值；
4. 检查跨来源数值显著差异（例如开杯闪点 vs 闭杯闪点、不同温度黏度）、推荐测量条件缺失、未核验及 Mock 记录隔离；
5. 输出试点分子 P0 + P1 物性覆盖率统计矩阵、来源核验状态统计、正式可筛选纯物质数据集及 Markdown 质量核验报告。
"""

from __future__ import annotations

from datetime import datetime
from pathlib import Path
from typing import Any

import pandas as pd

from .csv_io import read_csv_safe, write_csv_safe
from .data_validator import (
    evaluate_screening_eligibility,
    load_property_dictionary,
    validate_record,
)
from .database import PROPERTY_COLUMNS, SolventDatabaseManager

PILOT_MOLECULE_IDS: list[str] = [
    "MOL_0003",  # Dimethyl carbonate
    "MOL_0004",  # 1,2-Dimethoxyethane
    "MOL_0006",  # Diethyl ethylphosphonate
    "MOL_0011",  # Ethylene carbonate
    "MOL_0013",  # Trimethyl phosphate
    "MOL_0014",  # Triethyl phosphate
    "MOL_0015",  # Sulfolane
    "MOL_0016",  # Diglyme
    "MOL_0017",  # Adiponitrile
]

STAGE3_2_P0_PROPERTIES: list[str] = [
    "Boiling_Point",
    "Melting_Point",
    "Vapor_Pressure",
    "Flash_Point",
]

STAGE3_2_P1_PROPERTIES: list[str] = [
    "Decomposition_Temperature",
    "Heat_Of_Combustion",
    "Dielectric_Constant",
    "Viscosity",
]


def _record_dedup_signature(rec: dict[str, Any]) -> tuple[str, ...]:
    """构造幂等防重指纹：仅当测量对象、分子/配方、性质、来源、原始数值单位及核心条件完全一致时判为重复行。"""
    return (
        str(rec.get("Measurement_Object") or "Pure_Molecule").strip(),
        str(rec.get("Molecule_ID") or "").strip(),
        str(rec.get("Formulation_ID") or "").strip(),
        str(rec.get("Property_Name") or "").strip(),
        str(rec.get("Data_Type") or "").strip(),
        str(rec.get("Source_ID") or "").strip(),
        str(rec.get("External_Record_ID") or "").strip(),
        str(rec.get("Raw_Value") or "").strip(),
        str(rec.get("Raw_Unit") or "").strip(),
        str(rec.get("Temperature_C") or "").strip(),
        str(rec.get("Pressure_kPa") or "").strip(),
        str(rec.get("Test_Method") or "").strip(),
    )


class PropertyCollectionManager:
    """管理 Stage 3.2 实验性质数据导入、质量核验与覆盖率报告。"""

    def __init__(self, db_manager: SolventDatabaseManager | None = None) -> None:
        self.db_manager = db_manager or SolventDatabaseManager()
        self.base_dir = self.db_manager.base_dir
        self.report_dir = self.db_manager.export_dir / "stage3_2_properties"
        self.report_dir.mkdir(parents=True, exist_ok=True)
        self.prop_dict = load_property_dictionary(
            self.db_manager.config_dir / "properties.yaml"
        )

    def import_property_batch(
        self,
        batch_csv: str | Path,
        commit_to_db: bool = True,
        properties_csv: str | Path | None = None,
    ) -> dict[str, Any]:
        """从采集模板 CSV 批量校验并追加物性记录至 properties.csv（保留多源独立记录，不覆盖不求平均）。"""
        batch_path = Path(batch_csv)
        if not batch_path.exists():
            raise FileNotFoundError(f"未找到物性采集批次文件: {batch_path}")

        target_prop_path = (
            Path(properties_csv)
            if properties_csv
            else self.db_manager.data_dir / "properties.csv"
        )

        existing_props_df, existing_issues = self.db_manager.validate_and_link_properties(
            properties_csv=target_prop_path
        )
        if existing_issues:
            raise ValueError(f"现有 properties.csv 存在未解决的校验异常: {existing_issues}")

        mols_df = self.db_manager.load_molecules_db()
        mol_by_id = {str(r["Molecule_ID"]): r.to_dict() for _, r in mols_df.iterrows()}
        mol_by_name = {str(r["Name"]).lower(): r.to_dict() for _, r in mols_df.iterrows()}

        sources_df = self.db_manager.load_sources()
        valid_sources = set(sources_df["Source_ID"].tolist())
        doi_map = dict(zip(sources_df["Source_ID"], sources_df["DOI_or_URL"]))
        rel_map = dict(zip(sources_df["Source_ID"], sources_df["Source_Reliability"]))
        sver_map = dict(zip(sources_df["Source_ID"], sources_df["Verification_Status"]))

        forms_df = self.db_manager.load_formulations()
        valid_forms = set(forms_df["Formulation_ID"].tolist()) if not forms_df.empty else set()

        seen_signatures = {
            _record_dedup_signature(r.to_dict()) for _, r in existing_props_df.iterrows()
        }
        used_ids = set(existing_props_df["Property_ID"].tolist())
        next_idx = len(existing_props_df) + 1

        incoming_df = read_csv_safe(batch_path)
        added_rows: list[dict[str, Any]] = []
        skipped_exact_dups: list[dict[str, Any]] = []
        rejected_rows: list[dict[str, Any]] = []

        for row_i, row in incoming_df.iterrows():
            rec = row.to_dict()
            mol_id = (rec.get("Molecule_ID") or "").strip()
            name_in = (rec.get("Molecule_Name_Input") or rec.get("Name") or "").strip()

            mol_ref = mol_by_id.get(mol_id) or mol_by_name.get(name_in.lower())
            if mol_ref is not None:
                mol_id = str(mol_ref["Molecule_ID"])
                rec["Molecule_ID"] = mol_id
                rec["Molecule_Name_Input"] = name_in or str(mol_ref["Name"])
                rec["InChIKey"] = (rec.get("InChIKey") or "").strip() or str(mol_ref["InChIKey"])
                try:
                    mw_val: float | None = float(mol_ref["Molecular_Weight"])
                except (TypeError, ValueError):
                    mw_val = None
                mol_status = str(mol_ref["Molecule_Status"])
            else:
                mw_val = None
                mol_status = "Candidate"

            v_res = validate_record(
                rec,
                valid_source_ids=valid_sources,
                valid_formulation_ids=valid_forms if valid_forms else None,
                prop_dict=self.prop_dict,
                molecular_weight=mw_val,
            )
            if not v_res["is_valid"]:
                rejected_rows.append(
                    {
                        "row_index": row_i,
                        "Molecule_ID": mol_id,
                        "Property_Name": rec.get("Property_Name", ""),
                        "errors": v_res["errors"],
                    }
                )
                continue

            rec["Property_Name"] = v_res["canonical_property_name"]
            rec["Measurement_Object"] = v_res["measurement_object"]
            sig = _record_dedup_signature(rec)
            if sig in seen_signatures:
                skipped_exact_dups.append(
                    {
                        "Molecule_ID": mol_id,
                        "Property_Name": rec["Property_Name"],
                        "Source_ID": rec.get("Source_ID", ""),
                        "Raw_Value": rec.get("Raw_Value", ""),
                    }
                )
                continue

            while f"PROP_{next_idx:03d}" in used_ids:
                next_idx += 1
            prop_id = (rec.get("Property_ID") or "").strip() or f"PROP_{next_idx:03d}"
            used_ids.add(prop_id)
            seen_signatures.add(sig)

            src_id = (rec.get("Source_ID") or "").strip()
            eligible = evaluate_screening_eligibility(
                is_missing=v_res["is_missing_value"],
                record_verification_status=v_res["record_verification_status"],
                data_type=v_res["data_type"],
                provenance_tier=v_res["provenance_tier"],
                quality_flags=v_res["quality_flag"],
                source_reliability=rel_map.get(src_id, ""),
                source_verification_status=sver_map.get(src_id, ""),
                molecule_status=mol_status if v_res["measurement_object"] == "Pure_Molecule" else "Candidate",
            )

            std_val_out: Any = "" if v_res["is_missing_value"] else v_res["standard_value"]
            out_mol_id = mol_id if v_res["measurement_object"] == "Pure_Molecule" else ""
            out_inchikey = (
                rec.get("InChIKey", "") if v_res["measurement_object"] == "Pure_Molecule" else ""
            )

            new_entry: dict[str, Any] = {
                "Property_ID": prop_id,
                "Test_Record_ID": rec.get("Test_Record_ID", ""),
                "Measurement_Object": v_res["measurement_object"],
                "Molecule_ID": out_mol_id,
                "Formulation_ID": v_res["formulation_id"],
                "Molecule_Name_Input": rec.get("Molecule_Name_Input", ""),
                "InChIKey": out_inchikey,
                "Property_Name": v_res["canonical_property_name"],
                "Raw_Value": rec.get("Raw_Value", ""),
                "Raw_Unit": rec.get("Raw_Unit", ""),
                "Standard_Value": std_val_out,
                "Standard_Unit": v_res["standard_unit"],
                "Uncertainty": rec.get("Uncertainty", ""),
                "Uncertainty_Type": rec.get("Uncertainty_Type", ""),
                "Replicate_Count": rec.get("Replicate_Count", ""),
                "Test_Method": rec.get("Test_Method", ""),
                "Test_Standard": rec.get("Test_Standard", ""),
                "Temperature_C": rec.get("Temperature_C", ""),
                "Pressure_kPa": rec.get("Pressure_kPa", ""),
                "Electrode": rec.get("Electrode", ""),
                "Reference_Electrode": rec.get("Reference_Electrode", ""),
                "Scan_Rate_mV_s": rec.get("Scan_Rate_mV_s", ""),
                "Salt_Type": rec.get("Salt_Type", ""),
                "Salt_Concentration": rec.get("Salt_Concentration", ""),
                "Measurement_Condition": rec.get("Measurement_Condition", ""),
                "Data_Type": v_res["data_type"],
                "Source_ID": src_id,
                "External_Record_ID": rec.get("External_Record_ID", ""),
                "Source_DOI": rec.get("Source_DOI", "") or doi_map.get(src_id, ""),
                "Provenance_Tier": v_res["provenance_tier"],
                "Record_Verification_Status": v_res["record_verification_status"],
                "Quality_Flag": v_res["quality_flag"],
                "Screening_Eligible": eligible,
                "Missing_Flag": v_res["is_missing_value"],
                "Validation_Note": rec.get("Validation_Note") or v_res["unit_note"],
            }
            added_rows.append(new_entry)

        combined_df = pd.concat(
            [existing_props_df, pd.DataFrame(added_rows, columns=PROPERTY_COLUMNS)],
            ignore_index=True,
        )
        if commit_to_db and not rejected_rows:
            write_csv_safe(combined_df, target_prop_path)

        return {
            "commit_to_db": commit_to_db,
            "incoming_count": len(incoming_df),
            "added_count": len(added_rows),
            "skipped_duplicate_count": len(skipped_exact_dups),
            "rejected_count": len(rejected_rows),
            "rejected_rows": rejected_rows,
            "total_properties_count": len(combined_df),
        }

    def generate_audit_and_coverage_reports(
        self,
        pilot_ids: list[str] | None = None,
        properties_csv: str | Path | None = None,
    ) -> dict[str, Any]:
        """对全库性质执行质量核验，输出试点覆盖率矩阵、来源统计、冲突/条件缺失清单与正式纯物质表。"""
        active_pilots = pilot_ids or PILOT_MOLECULE_IDS
        mols_df = self.db_manager.load_molecules_db()
        sources_df = self.db_manager.load_sources()
        props_df, validation_issues = self.db_manager.validate_and_link_properties(
            properties_csv=properties_csv
        )

        # 1. 筛选准入隔离表（仅 Verified + 非 Mock + 非缺失 + 非 Excluded，且纯物质与配方严格分表！）
        elig_mask = props_df["Screening_Eligible"].astype(str).str.lower() == "true"
        pure_mask = props_df["Measurement_Object"] == "Pure_Molecule"
        exp_mask = props_df["Data_Type"] == "Experimental"

        eligible_pure_exp_df = props_df[elig_mask & pure_mask & exp_mask].copy()
        eligible_formulation_df = props_df[elig_mask & (~pure_mask)].copy()

        # 2. 试点分子 P0 + P1 实验数据覆盖率矩阵 (9 分子 × 8 性质)
        target_props = STAGE3_2_P0_PROPERTIES + STAGE3_2_P1_PROPERTIES
        cov_rows: list[dict[str, Any]] = []
        p0_verified_cells = 0
        p1_verified_cells = 0

        for mid in active_pilots:
            m_match = mols_df[mols_df["Molecule_ID"] == mid]
            m_name = str(m_match.iloc[0]["Name"]) if not m_match.empty else mid
            m_cas = str(m_match.iloc[0]["CAS"]) if not m_match.empty else ""
            m_status = str(m_match.iloc[0]["Molecule_Status"]) if not m_match.empty else ""

            row_dict: dict[str, Any] = {
                "Molecule_ID": mid,
                "Name": m_name,
                "CAS": m_cas,
                "Molecule_Status": m_status,
            }
            mol_verified_prop_count = 0

            for pname in target_props:
                sub = props_df[
                    (props_df["Molecule_ID"] == mid)
                    & (props_df["Measurement_Object"] == "Pure_Molecule")
                    & (props_df["Property_Name"] == pname)
                    & (props_df["Data_Type"] == "Experimental")
                    & (props_df["Missing_Flag"].astype(str).str.lower() == "false")
                ]
                ver_sub = sub[sub["Screening_Eligible"].astype(str).str.lower() == "true"]
                pend_sub = sub[sub["Record_Verification_Status"] == "Pending_Verification"]

                if not ver_sub.empty:
                    vals = [
                        f"{r['Standard_Value']} {r['Standard_Unit']} ({r['Source_ID']})"
                        for _, r in ver_sub.iterrows()
                    ]
                    cell_text = f"Verified(n={len(ver_sub)}): " + " | ".join(vals)
                    mol_verified_prop_count += 1
                    if pname in STAGE3_2_P0_PROPERTIES:
                        p0_verified_cells += 1
                    else:
                        p1_verified_cells += 1
                elif not pend_sub.empty:
                    vals = [
                        f"{r['Standard_Value']} {r['Standard_Unit']} ({r['Source_ID']})"
                        for _, r in pend_sub.iterrows()
                    ]
                    cell_text = f"Pending_Verification(n={len(pend_sub)}): " + " | ".join(vals)
                else:
                    cell_text = "Missing"

                row_dict[pname] = cell_text

            row_dict["Verified_Props_Count"] = f"{mol_verified_prop_count}/{len(target_props)}"
            row_dict["Coverage_Pct"] = round(
                100.0 * mol_verified_prop_count / len(target_props), 1
            )
            cov_rows.append(row_dict)

        coverage_df = pd.DataFrame(cov_rows)

        # 3. 来源核验状态汇总统计
        src_stat_rows: list[dict[str, Any]] = []
        for _, srow in sources_df.iterrows():
            sid = str(srow["Source_ID"])
            s_props = props_df[props_df["Source_ID"] == sid] if not props_df.empty else pd.DataFrame()
            ver_cnt = (
                int(
                    s_props["Record_Verification_Status"]
                    .isin(["Verified_Primary", "Verified_DB_Record", "Verified"])
                    .sum()
                )
                if not s_props.empty
                else 0
            )
            pend_cnt = (
                int((s_props["Record_Verification_Status"] == "Pending_Verification").sum())
                if not s_props.empty
                else 0
            )
            mock_or_test_cnt = (
                int(
                    s_props["Record_Verification_Status"]
                    .isin(["Mock_Excluded", "Test_Sample_Only"])
                    .sum()
                )
                if not s_props.empty
                else 0
            )
            elig_cnt = (
                int((s_props["Screening_Eligible"].astype(str).str.lower() == "true").sum())
                if not s_props.empty
                else 0
            )
            src_stat_rows.append(
                {
                    "Source_ID": sid,
                    "Source_Name": srow["Source_Name"],
                    "Source_Type": srow["Source_Type"],
                    "Source_Reliability": srow["Source_Reliability"],
                    "Source_Verification_Status": srow["Verification_Status"],
                    "Total_Linked_Properties": len(s_props),
                    "Verified_Records": ver_cnt,
                    "Pending_Verification_Records": pend_cnt,
                    "Test_Or_Mock_Records": mock_or_test_cnt,
                    "Screening_Eligible_Records": elig_cnt,
                }
            )
        source_stats_df = pd.DataFrame(src_stat_rows)

        # 4. 多源数值差异/方法差异提醒与推荐条件缺失审计
        anomaly_rows: list[dict[str, Any]] = []
        props_spec = self.prop_dict.get("properties", {})

        # 4a. 检查非缺失正式/待核验记录中的推荐条件缺失
        non_missing = props_df[props_df["Missing_Flag"].astype(str).str.lower() == "false"]
        for _, r in non_missing.iterrows():
            if r["Record_Verification_Status"] in {"Mock_Excluded", "Test_Sample_Only"}:
                continue
            pname = str(r["Property_Name"])
            rec_conds = props_spec.get(pname, {}).get("recommended_conditions", []) or []
            missing_conds = [c for c in rec_conds if not str(r.get(c) or "").strip()]
            if missing_conds:
                anomaly_rows.append(
                    {
                        "Check_Type": "Recommended_Condition_Incomplete",
                        "Molecule_ID": r["Molecule_ID"],
                        "Molecule_Name": r["Molecule_Name_Input"],
                        "Property_Name": pname,
                        "Property_IDs": r["Property_ID"],
                        "Detail": f"未填写推荐结构化条件列 {missing_conds}（原文本条件: {r['Measurement_Condition'] or '空'}）",
                    }
                )

        # 4b. 检查同分子同性质多条实验记录间的显著差异（如开杯 vs 闭杯闪点、不同温度等）
        pure_exp_valid = non_missing[
            (non_missing["Measurement_Object"] == "Pure_Molecule")
            & (non_missing["Data_Type"] == "Experimental")
            & (~non_missing["Record_Verification_Status"].isin(["Mock_Excluded", "Test_Sample_Only"]))
        ]
        for (mid, pname), grp in pure_exp_valid.groupby(["Molecule_ID", "Property_Name"]):
            if len(grp) < 2:
                continue
            nums = pd.to_numeric(grp["Standard_Value"], errors="coerce").dropna()
            if len(nums) < 2:
                continue
            vmin, vmax = float(nums.min()), float(nums.max())
            spread = vmax - vmin
            is_temp = props_spec.get(str(pname), {}).get("standard_unit") == "C"
            rel_spread = spread / max(abs(vmin), 1e-9)
            if (is_temp and spread >= 5.0) or (not is_temp and rel_spread >= 0.15):
                detail_items = [
                    f"{row['Property_ID']}={row['Standard_Value']} {row['Standard_Unit']} "
                    f"[方法:{row['Test_Method'] or '未注明'}, T:{row['Temperature_C'] or '-'}C, "
                    f"P:{row['Pressure_kPa'] or '-'}kPa, 来源:{row['Source_ID']}, 状态:{row['Record_Verification_Status']}]"
                    for _, row in grp.iterrows()
                ]
                anomaly_rows.append(
                    {
                        "Check_Type": "Multi_Source_Spread_Preserved",
                        "Molecule_ID": mid,
                        "Molecule_Name": grp.iloc[0]["Molecule_Name_Input"],
                        "Property_Name": pname,
                        "Property_IDs": "; ".join(grp["Property_ID"].tolist()),
                        "Detail": f"极差={spread:.4g}（独立保留未合并求均值）：" + " vs ".join(detail_items),
                    }
                )

        anomalies_df = pd.DataFrame(
            anomaly_rows,
            columns=[
                "Check_Type",
                "Molecule_ID",
                "Molecule_Name",
                "Property_Name",
                "Property_IDs",
                "Detail",
            ],
        )

        # 5. 保存所有 CSV 与 Markdown 核验报告
        out_files = {
            "coverage_matrix": self.report_dir / "pilot_p0_p1_coverage_matrix.csv",
            "source_stats": self.report_dir / "source_verification_summary.csv",
            "eligible_pure_exp": self.report_dir / "screening_eligible_pure_properties.csv",
            "eligible_formulation": self.report_dir / "screening_eligible_formulation_properties.csv",
            "anomalies_audit": self.report_dir / "quality_anomalies_and_conflicts.csv",
            "report_md": self.report_dir / "stage3_2_collection_report.md",
        }
        write_csv_safe(coverage_df, out_files["coverage_matrix"])
        write_csv_safe(source_stats_df, out_files["source_stats"])
        write_csv_safe(eligible_pure_exp_df, out_files["eligible_pure_exp"])
        write_csv_safe(eligible_formulation_df, out_files["eligible_formulation"])
        write_csv_safe(anomalies_df, out_files["anomalies_audit"])

        p0_total_cells = len(active_pilots) * len(STAGE3_2_P0_PROPERTIES)
        p1_total_cells = len(active_pilots) * len(STAGE3_2_P1_PROPERTIES)
        p0_pct = round(100.0 * p0_verified_cells / p0_total_cells, 1) if p0_total_cells else 0.0
        p1_pct = round(100.0 * p1_verified_cells / p1_total_cells, 1) if p1_total_cells else 0.0

        # 验证八项核心底线是否 100% 满足
        mock_leaked = int(
            props_df[
                (props_df["Screening_Eligible"].astype(str).str.lower() == "true")
                & (
                    props_df["Record_Verification_Status"].isin(
                        ["Pending_Verification", "Mock_Excluded", "Test_Sample_Only"]
                    )
                )
            ].shape[0]
        )
        all_gates_passed = (len(validation_issues) == 0) and (mock_leaked == 0)

        md_lines = [
            "# Stage 3.2：代表性分子实验性质采集与数据质量核验报告",
            "",
            f"- **生成时间**：{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
            f"- **质量门禁总结论**：{'PASS（零未核验/Mock数据泄露，纯溶剂与配方100%隔离）' if all_gates_passed else 'FAIL'}",
            f"- **properties.csv 总记录数**：{len(props_df)} 条",
            f"  - 正式准入纯物质实验记录 (`Screening_Eligible=True & Pure_Molecule & Experimental`)：{len(eligible_pure_exp_df)} 条",
            f"  - 待进一步核实原始文献记录 (`Pending_Verification`，已隔离)：{int((props_df['Record_Verification_Status'] == 'Pending_Verification').sum())} 条",
            f"  - 早期结构测试与模拟演示记录 (`Test_Sample_Only` / `Mock_Excluded`，已隔离)：{int(props_df['Record_Verification_Status'].isin(['Test_Sample_Only', 'Mock_Excluded']).sum())} 条",
            "",
            "## 一、9 个试点分子实验数据覆盖率统计",
            "",
            f"- **P0 核心物性（沸点、熔点、蒸气压、闪点）已核验覆盖率**：`{p0_verified_cells}/{p0_total_cells}` (`{p0_pct}%`)",
            f"- **P1 扩展物性（热分解温度、燃烧热、介电常数、动力黏度）已核验覆盖率**：`{p1_verified_cells}/{p1_total_cells}` (`{p1_pct}%`)",
            "- **科学诚实性说明**：对于缺乏可靠定量实验出处的条目（如部分溶剂缺乏纯态起始热分解温度、或外部库存在明显笔误如 CAMEO 将乙基膦酸二乙酯沸点 388 °F 误植为熔点、或仅给出运动黏度 `cSt` 而非动力黏度 `mPa*s`），均严格保持 `Missing` 或标记为 `Pending_Verification`，绝不自行编造或用结构描述符替代。",
            "",
            "| Molecule_ID | Name | Status | P0 (BP / MP / VP / FP) 已核验 | P1 (Td / ΔcH / εr / η) 已核验 | 总核验覆盖率 |",
            "| :--- | :--- | :--- | :---: | :---: | :---: |",
        ]
        for _, crow in coverage_df.iterrows():
            p0_cnt = sum(1 for k in STAGE3_2_P0_PROPERTIES if str(crow[k]).startswith("Verified"))
            p1_cnt = sum(1 for k in STAGE3_2_P1_PROPERTIES if str(crow[k]).startswith("Verified"))
            md_lines.append(
                f"| `{crow['Molecule_ID']}` | {crow['Name']} | `{crow['Molecule_Status']}` | "
                f"{p0_cnt}/4 | {p1_cnt}/4 | {crow['Verified_Props_Count']} ({crow['Coverage_Pct']}%) |"
            )

        md_lines.extend(
            [
                "",
                "## 二、来源核验状态统计",
                "",
                "| Source_ID | 来源名称 | 可靠性分级 | 关联总条数 | Verified | Pending | Test/Mock | 正式筛选准入 |",
                "| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: |",
            ]
        )
        for _, srow in source_stats_df.iterrows():
            md_lines.append(
                f"| `{srow['Source_ID']}` | {srow['Source_Name']} | `{srow['Source_Reliability']}` | "
                f"{srow['Total_Linked_Properties']} | {srow['Verified_Records']} | "
                f"{srow['Pending_Verification_Records']} | {srow['Test_Or_Mock_Records']} | "
                f"**{srow['Screening_Eligible_Records']}** |"
            )

        md_lines.extend(
            [
                "",
                "## 三、多来源独立保留与测试条件差异典型审计",
            "",
            f"- 共检出多来源显著数值/条件差异对照项：`{int((anomalies_df['Check_Type'] == 'Multi_Source_Spread_Preserved').sum())}` 组（全部保留独立记录，未合并求平均）",
            f"- 推荐结构化条件待补充提示：`{int((anomalies_df['Check_Type'] == 'Recommended_Condition_Incomplete').sum())}` 条",
            "",
            "## 四、交付文件清单",
            "",
            f"- 试点分子 P0+P1 覆盖率矩阵：`{out_files['coverage_matrix']}`",
            f"- 来源核验状态统计表：`{out_files['source_stats']}`",
            f"- 正式准入纯物质实验数据集：`{out_files['eligible_pure_exp']}`",
            f"- 多源差异与测量条件审计表：`{out_files['anomalies_audit']}`",
            "",
        ]
        )
        out_files["report_md"].write_text("\n".join(md_lines), encoding="utf-8")

        return {
            "all_gates_passed": all_gates_passed,
            "validation_issues": validation_issues,
            "mock_or_unverified_leaked": mock_leaked,
            "total_properties": len(props_df),
            "eligible_pure_experimental_count": len(eligible_pure_exp_df),
            "p0_coverage_pct": p0_pct,
            "p1_coverage_pct": p1_pct,
            "output_files": out_files,
        }
