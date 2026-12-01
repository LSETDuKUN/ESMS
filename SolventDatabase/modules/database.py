"""数据库管理与流水线整合模块 (Stage 3.1 四表分离架构)。

四表职责严格分离：
- `molecules.csv`    : 管理分子身份、结构、RDKit 描述符、官能团及 Molecule_Status
- `formulations.csv` : 管理混合溶剂及含盐电解液配方组成
- `properties.csv`   : 管理测量结果、不确定度、结构化测量条件及 Measurement_Object 归属
- `sources.csv`      : 唯一证据来源注册中心（出版方、版本、可靠性及真实性核验状态）
"""

from __future__ import annotations

from datetime import date
from pathlib import Path
from typing import Any

import pandas as pd

from .csv_io import read_csv_safe, write_csv_safe
from .data_validator import (
    evaluate_screening_eligibility,
    infer_provenance_tier,
    load_property_dictionary,
    validate_record,
)
from .descriptor_calculator import calculate_descriptors
from .duplicate_checker import DuplicateRegistry, merge_semicolon_tags
from .functional_group import identify_functional_groups, load_functional_group_rules

MOLECULE_COLUMNS: list[str] = [
    "Molecule_ID",
    "Name",
    "Aliases",
    "CAS",
    "PubChem_CID",
    "Raw_SMILES",
    "SMILES",
    "InChI",
    "InChIKey",
    "Formula",
    "Structure_Flags",
    "Molecular_Weight",
    "Exact_Mass",
    "TPSA",
    "HBD",
    "HBA",
    "RDKit_Crippen_LogP",
    "Rotatable_Bonds",
    "Heavy_Atom_Count",
    "Ring_Count",
    "Aromatic_Ring_Count",
    "Fraction_Csp3",
    "Bertz_CT",
    "Functional_Groups",
    "Matched_Rule_IDs",
    "Target_Tags",
    "Molecule_Status",
    "Source_ID",
    "Record_Origin",
    "Validation_Status",
    "Notes",
]

FORMULATION_COLUMNS: list[str] = [
    "Formulation_ID",
    "Formulation_Name",
    "System_Type",
    "Solvent_Components",
    "Solvent_Ratio",
    "Ratio_Basis",
    "Salt_Type",
    "Salt_Concentration",
    "Concentration_Unit",
    "Additives",
    "Source_ID",
    "Data_Authenticity",
    "Notes",
]

PROPERTY_COLUMNS: list[str] = [
    "Property_ID",
    "Test_Record_ID",
    "Measurement_Object",
    "Molecule_ID",
    "Formulation_ID",
    "Molecule_Name_Input",
    "InChIKey",
    "Property_Name",
    "Raw_Value",
    "Raw_Unit",
    "Standard_Value",
    "Standard_Unit",
    "Uncertainty",
    "Uncertainty_Type",
    "Replicate_Count",
    "Test_Method",
    "Test_Standard",
    "Temperature_C",
    "Pressure_kPa",
    "Electrode",
    "Reference_Electrode",
    "Scan_Rate_mV_s",
    "Salt_Type",
    "Salt_Concentration",
    "Measurement_Condition",
    "Data_Type",
    "Source_ID",
    "External_Record_ID",
    "Source_DOI",
    "Provenance_Tier",
    "Record_Verification_Status",
    "Quality_Flag",
    "Screening_Eligible",
    "Missing_Flag",
    "Validation_Note",
]

SOURCE_COLUMNS: list[str] = [
    "Source_ID",
    "Source_Name",
    "Source_Type",
    "Publisher",
    "Source_Version",
    "DOI_or_URL",
    "Access_Date",
    "Raw_Location",
    "Source_Reliability",
    "Verification_Status",
    "Notes",
]


class SolventDatabaseManager:
    """管理电解液分子、配方、物性记录与来源注册四张核心 CSV 表。"""

    def __init__(self, base_dir: str | Path | None = None) -> None:
        self.base_dir = Path(base_dir) if base_dir else Path(__file__).resolve().parent.parent
        self.data_dir = self.base_dir / "data"
        self.config_dir = self.base_dir / "config"
        self.export_dir = self.base_dir / "exports"
        self.export_dir.mkdir(parents=True, exist_ok=True)

        self.rules = load_functional_group_rules(self.config_dir / "functional_groups.yaml")
        prop_cfg = self.config_dir / "properties.yaml"
        self.prop_dict = load_property_dictionary(prop_cfg) if prop_cfg.exists() else None
        self.registry = DuplicateRegistry()

    def load_sources(self, sources_csv: str | Path | None = None) -> pd.DataFrame:
        """读取唯一来源注册表 sources.csv。"""
        path = Path(sources_csv) if sources_csv else self.data_dir / "sources.csv"
        if not path.exists():
            return pd.DataFrame(columns=SOURCE_COLUMNS)
        df = read_csv_safe(path)
        for col in SOURCE_COLUMNS:
            if col not in df.columns:
                df[col] = ""
        return df[SOURCE_COLUMNS]

    def load_formulations(self, formulations_csv: str | Path | None = None) -> pd.DataFrame:
        """读取电解液配方与混合体系表 formulations.csv。"""
        path = (
            Path(formulations_csv)
            if formulations_csv
            else self.data_dir / "formulations.csv"
        )
        if not path.exists():
            return pd.DataFrame(columns=FORMULATION_COLUMNS)
        df = read_csv_safe(path)
        for col in FORMULATION_COLUMNS:
            if col not in df.columns:
                df[col] = ""
        return df[FORMULATION_COLUMNS]

    def register_source(
        self,
        source_name: str,
        source_type: str,
        doi_or_url: str,
        raw_location: str = "",
        notes: str = "",
        publisher: str = "",
        source_version: str = "",
        source_reliability: str = "High_Authoritative_DB",
        verification_status: str = "Verified",
        access_date: str | None = None,
        sources_csv: str | Path | None = None,
    ) -> str:
        """在 sources.csv 中查找或新增一条来源记录，返回对应的 Source_ID。"""
        path = Path(sources_csv) if sources_csv else self.data_dir / "sources.csv"
        df = self.load_sources(path)

        if not df.empty and doi_or_url:
            matched = df[
                (df["DOI_or_URL"] == doi_or_url) & (df["Source_Type"] == source_type)
            ]
            if not matched.empty:
                return str(matched.iloc[0]["Source_ID"])

        next_num = len(df) + 1
        while f"SRC_{next_num:03d}" in set(df["Source_ID"].tolist()):
            next_num += 1
        source_id = f"SRC_{next_num:03d}"

        new_row = pd.DataFrame(
            [
                {
                    "Source_ID": source_id,
                    "Source_Name": source_name,
                    "Source_Type": source_type,
                    "Publisher": publisher,
                    "Source_Version": source_version,
                    "DOI_or_URL": doi_or_url,
                    "Access_Date": access_date or date.today().isoformat(),
                    "Raw_Location": raw_location,
                    "Source_Reliability": source_reliability,
                    "Verification_Status": verification_status,
                    "Notes": notes,
                }
            ],
            columns=SOURCE_COLUMNS,
        )
        updated = pd.concat([df, new_row], ignore_index=True)
        write_csv_safe(updated, path)
        return source_id

    def build_enriched_molecule_record(
        self,
        parsed: dict[str, Any],
        origin_id: str,
        source_id: str = "SRC_LOCAL",
        pubchem_cid: str = "",
        target_tags: str = "",
        molecule_status: str = "Candidate",
        notes: str = "",
        warnings: list[str] | None = None,
    ) -> dict[str, Any]:
        """由解析后的分子身份对象统一调用 RDKit 计算描述符和官能团，构造标准主表行。"""
        canonical_smiles = parsed["Canonical_SMILES"]
        desc = calculate_descriptors(canonical_smiles)
        fg = identify_functional_groups(canonical_smiles, rules=self.rules)

        # 自动对含活泼醇羟基的教学分子默认建议 Excluded（除非用户显式指定）
        status_clean = (molecule_status or "").strip() or "Candidate"
        warn_count = len(warnings or [])

        return {
            "Name": parsed["Name"],
            "Aliases": parsed["Aliases_Str"],
            "CAS": parsed["CAS"],
            "PubChem_CID": str(pubchem_cid or "").strip(),
            "Raw_SMILES": parsed["Raw_SMILES"],
            "Input_Structure": parsed["Input_Structure"],
            "SMILES": canonical_smiles,
            "InChI": parsed["InChI"],
            "InChIKey": parsed["InChIKey"],
            "Formula": parsed["Formula"],
            "Structure_Flags": parsed["Structure_Flags"],
            "Molecular_Weight": desc["Molecular_Weight"],
            "Exact_Mass": desc["Exact_Mass"],
            "TPSA": desc["TPSA"],
            "HBD": desc["HBD"],
            "HBA": desc["HBA"],
            "RDKit_Crippen_LogP": desc["RDKit_Crippen_LogP"],
            "Rotatable_Bonds": desc["Rotatable_Bonds"],
            "Heavy_Atom_Count": desc["Heavy_Atom_Count"],
            "Ring_Count": desc["Ring_Count"],
            "Aromatic_Ring_Count": desc["Aromatic_Ring_Count"],
            "Fraction_Csp3": desc["Fraction_Csp3"],
            "Bertz_CT": desc["Bertz_CT"],
            "Functional_Groups": "; ".join(fg["matched_categories"]) or "Unclassified",
            "Matched_Rule_IDs": fg["trace_summary"],
            "Target_Tags": merge_semicolon_tags(target_tags),
            "Molecule_Status": status_clean,
            "Source_ID": source_id,
            "Record_Origin": origin_id,
            "Validation_Status": "Valid" if warn_count == 0 else f"Valid_With_Note ({warn_count})",
            "Notes": (notes or "").strip(),
        }

    def ingest_molecule_records(
        self, input_csv: str | Path
    ) -> tuple[pd.DataFrame, list[dict[str, Any]], list[dict[str, Any]]]:
        """从输入 CSV 批量读取记录，完成结构解析、去重合并、RDKit 描述符计算与官能团标注。"""
        raw_df = read_csv_safe(input_csv)
        rejected_records: list[dict[str, Any]] = []

        for idx, row in raw_df.iterrows():
            record = row.to_dict()
            seen_keys = {m["InChIKey"] for m in self.registry.unique_molecules}
            validation = validate_record(
                record, existing_inchikeys=seen_keys, prop_dict=self.prop_dict
            )

            if not validation["is_valid"]:
                rejected_records.append(
                    {
                        "row_index": idx,
                        "record": record,
                        "errors": validation["errors"],
                    }
                )
                continue

            parsed = validation["parsed"]
            origin_id = (
                record.get("Test_ID")
                or record.get("Candidate_ID")
                or record.get("Record_Origin")
                or f"ROW_{idx + 1:03d}"
            )
            source_id = (record.get("Source_ID") or "SRC_LOCAL").strip()
            pubchem_cid = (record.get("PubChem_CID") or "").strip()
            target_tags = (record.get("Target_Tags") or "").strip()

            # 若输入未显式写 Molecule_Status，教学演示标签默认设为 Excluded，基准标签设为 Reference
            explicit_status = (record.get("Molecule_Status") or "").strip()
            if not explicit_status:
                if "Teaching_Demo" in target_tags:
                    explicit_status = "Excluded"
                elif "Baseline_Reference" in target_tags:
                    explicit_status = "Reference"
                else:
                    explicit_status = "Candidate"

            enriched = self.build_enriched_molecule_record(
                parsed=parsed,
                origin_id=origin_id,
                source_id=source_id,
                pubchem_cid=pubchem_cid,
                target_tags=target_tags,
                molecule_status=explicit_status,
                notes=(record.get("Notes") or "").strip(),
                warnings=validation["warnings"],
            )
            self.registry.register_or_merge(enriched)

        molecules_df = pd.DataFrame(self.registry.unique_molecules)
        if molecules_df.empty:
            molecules_df = pd.DataFrame(columns=MOLECULE_COLUMNS)
        else:
            for col in MOLECULE_COLUMNS:
                if col not in molecules_df.columns:
                    molecules_df[col] = ""
            molecules_df = molecules_df[MOLECULE_COLUMNS]

        return molecules_df, self.registry.merge_events, rejected_records

    def validate_and_link_properties(
        self,
        properties_csv: str | Path | None = None,
        sources_csv: str | Path | None = None,
        formulations_csv: str | Path | None = None,
    ) -> tuple[pd.DataFrame, list[dict[str, Any]]]:
        """读取并校验 properties.csv，核验 Measurement_Object、Formulation_ID 与 Source_ID 外键。"""
        prop_path = Path(properties_csv) if properties_csv else self.data_dir / "properties.csv"
        if not prop_path.exists():
            return pd.DataFrame(columns=PROPERTY_COLUMNS), []

        sources_df = self.load_sources(sources_csv)
        valid_sources = set(sources_df["Source_ID"].tolist()) if not sources_df.empty else None
        doi_lookup = (
            dict(zip(sources_df["Source_ID"], sources_df["DOI_or_URL"]))
            if not sources_df.empty
            else {}
        )
        src_rel_lookup = (
            dict(zip(sources_df["Source_ID"], sources_df["Source_Reliability"]))
            if not sources_df.empty
            else {}
        )
        src_ver_lookup = (
            dict(zip(sources_df["Source_ID"], sources_df["Verification_Status"]))
            if not sources_df.empty
            else {}
        )

        mols_db = self.load_molecules_db()
        mw_by_id = {}
        mw_by_ik = {}
        status_by_id = {}
        status_by_ik = {}
        if not mols_db.empty:
            for _, mr in mols_db.iterrows():
                try:
                    mw_val = float(mr["Molecular_Weight"])
                except (TypeError, ValueError):
                    mw_val = None
                mw_by_id[str(mr["Molecule_ID"])] = mw_val
                mw_by_ik[str(mr["InChIKey"])] = mw_val
                status_by_id[str(mr["Molecule_ID"])] = str(mr["Molecule_Status"])
                status_by_ik[str(mr["InChIKey"])] = str(mr["Molecule_Status"])

        forms_df = self.load_formulations(formulations_csv)
        valid_forms = (
            set(forms_df["Formulation_ID"].tolist()) if not forms_df.empty else set()
        )

        raw_props = read_csv_safe(prop_path)
        processed_rows: list[dict[str, Any]] = []
        validation_issues: list[dict[str, Any]] = []

        for idx, row in raw_props.iterrows():
            rec = row.to_dict()
            inchikey = (rec.get("InChIKey") or "").strip()
            linked_mol = self.registry.get_by_inchikey(inchikey)
            mol_id = (
                linked_mol["Molecule_ID"]
                if linked_mol is not None
                else (rec.get("Molecule_ID") or "").strip()
            )
            mw_hint = mw_by_id.get(mol_id) or mw_by_ik.get(inchikey)
            mol_status = (
                status_by_id.get(mol_id)
                or status_by_ik.get(inchikey)
                or "Candidate"
            )

            # 若旧记录未填 Record_Verification_Status，按来源真实性保守推断
            src_id = (rec.get("Source_ID") or "").strip()
            src_rel = src_rel_lookup.get(src_id, "")
            src_ver = src_ver_lookup.get(src_id, "")
            if not (rec.get("Record_Verification_Status") or "").strip():
                if "mock" in src_rel.lower() or "mock" in src_ver.lower():
                    rec["Record_Verification_Status"] = "Mock_Excluded"
                elif rec.get("Test_Record_ID"):
                    rec["Record_Verification_Status"] = "Test_Sample_Only"
                else:
                    rec["Record_Verification_Status"] = "Pending_Verification"

            v_res = validate_record(
                rec,
                valid_source_ids=valid_sources,
                valid_formulation_ids=valid_forms if forms_df is not None and not forms_df.empty else None,
                prop_dict=self.prop_dict,
                molecular_weight=mw_hint,
            )
            if not v_res["is_valid"]:
                validation_issues.append(
                    {
                        "row_index": idx,
                        "Property_ID": rec.get("Property_ID", ""),
                        "errors": v_res["errors"],
                    }
                )
                continue

            std_val_out: Any = "" if v_res["is_missing_value"] else v_res["standard_value"]
            legacy_doi = rec.get("Source_DOI", "") or doi_lookup.get(src_id, "")
            eligible = evaluate_screening_eligibility(
                is_missing=v_res["is_missing_value"],
                record_verification_status=v_res["record_verification_status"],
                data_type=v_res["data_type"],
                provenance_tier=v_res["provenance_tier"],
                quality_flags=v_res["quality_flag"],
                source_reliability=src_rel,
                source_verification_status=src_ver,
                molecule_status=mol_status if v_res["measurement_object"] == "Pure_Molecule" else "Candidate",
            )

            # 非 Pure_Molecule 配方记录不强绑定单一 Molecule_ID / InChIKey，避免下游按单分子错误聚合
            out_mol_id = mol_id if v_res["measurement_object"] == "Pure_Molecule" else ""
            out_inchikey = inchikey if v_res["measurement_object"] == "Pure_Molecule" else ""

            row_out: dict[str, Any] = {
                "Property_ID": rec.get("Property_ID") or f"PROP_{idx + 1:03d}",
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
                "Source_DOI": legacy_doi,
                "Provenance_Tier": v_res["provenance_tier"],
                "Record_Verification_Status": v_res["record_verification_status"],
                "Quality_Flag": v_res["quality_flag"],
                "Screening_Eligible": eligible,
                "Missing_Flag": v_res["is_missing_value"],
                "Validation_Note": rec.get("Validation_Note") or v_res["unit_note"],
            }
            processed_rows.append(row_out)

        props_df = pd.DataFrame(processed_rows, columns=PROPERTY_COLUMNS)
        return props_df, validation_issues

    def _get_participating_formulation_ids(
        self, mol_id: str, forms_df: pd.DataFrame
    ) -> set[str]:
        """在 formulations.csv 的 Solvent_Components 中检索包含指定 Molecule_ID 的配方编号。"""
        if not mol_id or forms_df.empty:
            return set()
        matched_fids: set[str] = set()
        token = f"{mol_id}:"
        for _, frow in forms_df.iterrows():
            comps = str(frow.get("Solvent_Components", ""))
            if token in comps or mol_id in [c.strip() for c in comps.split(";")]:
                matched_fids.add(str(frow["Formulation_ID"]))
        return matched_fids

    def build_property_overview(
        self, molecules_df: pd.DataFrame, properties_df: pd.DataFrame
    ) -> pd.DataFrame:
        """构建分子-性质汇总审计视图：纯物质按 InChIKey 关联，配方性质严格经由 formulations.csv 关联分栏！"""
        forms_df = self.load_formulations()
        overview_rows: list[dict[str, Any]] = []
        for _, mol in molecules_df.iterrows():
            ik = str(mol["InChIKey"])
            mid = str(mol["Molecule_ID"])
            rel_fids = self._get_participating_formulation_ids(mid, forms_df)

            if not properties_df.empty:
                pure_all = properties_df[
                    (properties_df["Measurement_Object"] == "Pure_Molecule")
                    & (properties_df["InChIKey"] == ik)
                ]
                form_all = (
                    properties_df[
                        (properties_df["Measurement_Object"] != "Pure_Molecule")
                        & (properties_df["Formulation_ID"].isin(rel_fids))
                    ]
                    if rel_fids
                    else pd.DataFrame()
                )
                sub = pd.concat([pure_all, form_all], ignore_index=True)
            else:
                sub = pd.DataFrame()
            valid_sub = sub[sub["Missing_Flag"] == False] if not sub.empty else pd.DataFrame()  # noqa: E712
            missing_sub = sub[sub["Missing_Flag"] == True] if not sub.empty else pd.DataFrame()  # noqa: E712

            pure_sub = (
                valid_sub[valid_sub["Measurement_Object"] == "Pure_Molecule"]
                if not valid_sub.empty
                else pd.DataFrame()
            )
            form_sub = (
                valid_sub[valid_sub["Measurement_Object"] != "Pure_Molecule"]
                if not valid_sub.empty
                else pd.DataFrame()
            )

            exp_pure = (
                pure_sub[pure_sub["Data_Type"] == "Experimental"]
                if not pure_sub.empty
                else pd.DataFrame()
            )
            pred_pure = (
                pure_sub[pure_sub["Data_Type"] == "Predicted"]
                if not pure_sub.empty
                else pd.DataFrame()
            )
            calc_pure = (
                pure_sub[pure_sub["Data_Type"] == "Calculated"]
                if not pure_sub.empty
                else pd.DataFrame()
            )

            def _fmt_entries(df_part: pd.DataFrame, show_form: bool = False) -> str:
                if df_part.empty:
                    return ""
                items = []
                for _, r in df_part.iterrows():
                    prefix = f"({r['Measurement_Object']}:{r['Formulation_ID']}) " if show_form else ""
                    items.append(
                        f"{prefix}{r['Property_Name']}={r['Standard_Value']} {r['Standard_Unit']} [{r['Source_ID']}]"
                    )
                return "; ".join(items)

            missing_props = (
                "; ".join(
                    f"{r['Property_Name']}({r['Measurement_Object']})"
                    for _, r in missing_sub.iterrows()
                )
                if not missing_sub.empty
                else ""
            )

            overview_rows.append(
                {
                    "Molecule_ID": mol["Molecule_ID"],
                    "Name": mol["Name"],
                    "Molecule_Status": mol.get("Molecule_Status", "Candidate"),
                    "SMILES": mol["SMILES"],
                    "Formula": mol["Formula"],
                    "Molecular_Weight": mol["Molecular_Weight"],
                    "TPSA": mol["TPSA"],
                    "RDKit_Crippen_LogP": mol["RDKit_Crippen_LogP"],
                    "Functional_Groups": mol["Functional_Groups"],
                    "Target_Tags": mol["Target_Tags"],
                    "Pure_Experimental_Records": _fmt_entries(exp_pure),
                    "Pure_Predicted_Records": _fmt_entries(pred_pure),
                    "Pure_Calculated_Records": _fmt_entries(calc_pure),
                    "Formulation_Or_Interface_Records": _fmt_entries(form_sub, show_form=True),
                    "Explicitly_Missing_Properties": missing_props,
                }
            )
        return pd.DataFrame(overview_rows)

    def load_molecules_db(self, molecules_csv: str | Path | None = None) -> pd.DataFrame:
        """读取主分子库 data/molecules.csv（兼容补齐 Molecule_Status 等新增列）。"""
        path = Path(molecules_csv) if molecules_csv else self.data_dir / "molecules.csv"
        if not path.exists():
            return pd.DataFrame(columns=MOLECULE_COLUMNS)
        df = read_csv_safe(path)
        if "RDKit_Crippen_LogP" not in df.columns and "LogP" in df.columns:
            df["RDKit_Crippen_LogP"] = df["LogP"]
        if "Molecule_Status" not in df.columns:
            df["Molecule_Status"] = "Candidate"
        for col in MOLECULE_COLUMNS:
            if col not in df.columns:
                df[col] = ""
        df["Molecule_Status"] = df["Molecule_Status"].replace("", "Candidate")
        return df[MOLECULE_COLUMNS]

    def search_molecules(
        self,
        keyword: str = "",
        cas: str = "",
        group_or_rule: str = "",
        target_tag: str = "",
        molecule_status: str = "",
        molecules_csv: str | Path | None = None,
    ) -> pd.DataFrame:
        """按名称/别名/CAS/CID/官能团/目标标签/分子状态 (Candidate/Reference/Excluded) 检索分子。"""
        df = self.load_molecules_db(molecules_csv)
        if df.empty:
            return df

        mask = pd.Series([True] * len(df), index=df.index)

        if keyword.strip():
            kw = keyword.strip().lower()
            search_cols = [
                "Molecule_ID",
                "Name",
                "Aliases",
                "CAS",
                "PubChem_CID",
                "Formula",
                "Raw_SMILES",
                "SMILES",
                "InChIKey",
            ]
            kw_mask = pd.Series([False] * len(df), index=df.index)
            for col in search_cols:
                kw_mask = kw_mask | df[col].str.lower().str.contains(kw, regex=False)
            mask = mask & kw_mask

        if cas.strip():
            cas_clean = cas.strip().lower()
            mask = mask & (df["CAS"].str.lower() == cas_clean)

        if group_or_rule.strip():
            gr = group_or_rule.strip().lower()
            gr_mask = df["Functional_Groups"].str.lower().str.contains(
                gr, regex=False
            ) | df["Matched_Rule_IDs"].str.lower().str.contains(gr, regex=False)
            mask = mask & gr_mask

        if target_tag.strip():
            tt = target_tag.strip().lower()
            mask = mask & df["Target_Tags"].str.lower().str.contains(tt, regex=False)

        if molecule_status.strip():
            st = molecule_status.strip().lower()
            mask = mask & (df["Molecule_Status"].str.lower() == st)

        return df[mask].copy()

    def get_molecule_properties_detail(
        self,
        inchikey: str,
        properties_csv: str | Path | None = None,
        sources_csv: str | Path | None = None,
        formulations_csv: str | Path | None = None,
    ) -> pd.DataFrame:
        """获取指定分子关联的全部物性记录，附带来源真实性状态与电解液配方名称。"""
        props_df, _ = self.validate_and_link_properties(
            properties_csv, sources_csv, formulations_csv
        )
        if props_df.empty:
            return props_df

        forms_df = self.load_formulations(formulations_csv)
        mols_db = self.load_molecules_db()
        mol_match = mols_db[mols_db["InChIKey"] == inchikey]
        mol_id = str(mol_match.iloc[0]["Molecule_ID"]) if not mol_match.empty else ""
        rel_fids = self._get_participating_formulation_ids(mol_id, forms_df)

        pure_mask = (props_df["Measurement_Object"] == "Pure_Molecule") & (
            props_df["InChIKey"] == inchikey
        )
        form_mask = (props_df["Measurement_Object"] != "Pure_Molecule") & (
            props_df["Formulation_ID"].isin(rel_fids)
        )
        sub = props_df[pure_mask | form_mask].copy()
        if sub.empty:
            return sub

        sources_df = self.load_sources(sources_csv)
        if not sources_df.empty:
            source_map = dict(zip(sources_df["Source_ID"], sources_df["Source_Name"]))
            ver_map = dict(zip(sources_df["Source_ID"], sources_df["Verification_Status"]))
            sub["Source_Name"] = sub["Source_ID"].map(lambda s: source_map.get(s, s))
            sub["Source_Verification"] = sub["Source_ID"].map(lambda s: ver_map.get(s, ""))
        else:
            sub["Source_Name"] = sub["Source_ID"]
            sub["Source_Verification"] = ""

        forms_df = self.load_formulations(formulations_csv)
        if not forms_df.empty:
            form_map = dict(zip(forms_df["Formulation_ID"], forms_df["Formulation_Name"]))
            sub["Formulation_Name"] = sub["Formulation_ID"].map(
                lambda fid: form_map.get(fid, fid)
            )
        else:
            sub["Formulation_Name"] = sub["Formulation_ID"]
        return sub

    def add_single_molecule_to_db(
        self,
        smiles: str,
        name: str,
        aliases: str = "",
        cas: str = "",
        pubchem_cid: str = "",
        target_tags: str = "",
        molecule_status: str = "Candidate",
        source_id: str = "SRC_LOCAL",
        origin_id: str = "CLI_Manual_Add",
        notes: str = "",
        molecules_csv: str | Path | None = None,
    ) -> dict[str, Any]:
        """向主库 data/molecules.csv 新增单个分子（若完整 InChIKey 已存在则自动合并别名与目标标签）。"""
        target_path = (
            Path(molecules_csv) if molecules_csv else self.data_dir / "molecules.csv"
        )
        existing_df = self.load_molecules_db(target_path)

        reg = DuplicateRegistry()
        for _, row in existing_df.iterrows():
            reg.register_or_merge(row.to_dict())

        incoming = {
            "Name": name,
            "Aliases": aliases,
            "CAS": cas,
            "Raw_SMILES": smiles,
            "SMILES": smiles,
            "Molecule_Status": molecule_status,
            "Notes": notes,
        }
        seen_keys = {m["InChIKey"] for m in reg.unique_molecules}
        validation = validate_record(
            incoming, existing_inchikeys=seen_keys, prop_dict=self.prop_dict
        )
        if not validation["is_valid"]:
            return {"success": False, "errors": validation["errors"]}

        parsed = validation["parsed"]
        enriched = self.build_enriched_molecule_record(
            parsed=parsed,
            origin_id=origin_id,
            source_id=source_id,
            pubchem_cid=pubchem_cid,
            target_tags=target_tags,
            molecule_status=validation["molecule_status"],
            notes=notes,
            warnings=validation["warnings"],
        )

        stored_rec, is_new = reg.register_or_merge(enriched)
        updated_df = pd.DataFrame(reg.unique_molecules)
        for col in MOLECULE_COLUMNS:
            if col not in updated_df.columns:
                updated_df[col] = ""
        updated_df = updated_df[MOLECULE_COLUMNS]
        write_csv_safe(updated_df, target_path)

        return {
            "success": True,
            "is_new": is_new,
            "record": {col: stored_rec.get(col, "") for col in MOLECULE_COLUMNS},
            "warnings": validation["warnings"],
            "variant_events": reg.variant_events,
        }
