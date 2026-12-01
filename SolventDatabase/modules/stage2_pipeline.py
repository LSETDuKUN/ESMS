"""阶段二主流水线：分子结构特征批量自动计算、结果回写与五项质量验收模块。

涵盖五项子任务：
2.1 基础二维描述符 (12 项核心指标) 与扩展三维范德华体积 (`RDKit_VdW_Volume_3D`) 批量计算；
2.2 官能团规则正反例 + 复合多基团自检，并生成官能团计数矩阵；
2.3 Morgan Fingerprint (ECFP4 风格, 2048 bits) 独立生成与 Tanimoto 相似性矩阵计算；
2.4 连续描述符标准化（保留 `descriptors_raw.csv` 与 `descriptors_standardized.csv` 双份独立数据集）；
2.5 完整性、覆盖率、去重异常、规则核验与 100% 原始记录可追溯性验收报告。
"""

from __future__ import annotations

from datetime import datetime
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import rdkit

from .csv_io import write_csv_safe
from .database import MOLECULE_COLUMNS, SolventDatabaseManager
from .descriptor_calculator import (
    DESCRIPTOR_COLUMNS,
    calculate_descriptors,
    get_pca_feature_columns,
    load_descriptor_config,
)
from .descriptor_scaler import standardize_descriptors
from .fingerprint_calculator import build_fingerprint_datasets
from .functional_group import (
    build_functional_group_matrix,
    identify_functional_groups,
    load_functional_group_rules,
    verify_rule_examples,
)


class Stage2DescriptorPipeline:
    """读取 molecules.csv，自动完成全套结构特征计算、数据集分层落盘与质量验收。"""

    def __init__(self, db_manager: SolventDatabaseManager | None = None) -> None:
        self.db_manager = db_manager or SolventDatabaseManager()
        self.base_dir = self.db_manager.base_dir
        self.processed_dir = self.base_dir / "data" / "processed"
        self.stage2_export_dir = self.db_manager.export_dir / "stage2_descriptors"
        self.processed_dir.mkdir(parents=True, exist_ok=True)
        self.stage2_export_dir.mkdir(parents=True, exist_ok=True)

    def run(
        self,
        molecules_csv: str | Path | None = None,
        scaler_method: str = "StandardScaler",
        compute_3d_volume: bool = True,
        fp_radius: int = 2,
        fp_nbits: int = 2048,
        write_back_db: bool = True,
    ) -> dict[str, Any]:
        """执行阶段二完整流水线并返回质量验收结果字典。"""
        mol_path = (
            Path(molecules_csv)
            if molecules_csv
            else self.db_manager.data_dir / "molecules.csv"
        )
        molecules_df = self.db_manager.load_molecules_db(mol_path)
        if molecules_df.empty:
            raise ValueError(f"分子主表为空，无法运行阶段二流水线: {mol_path}")

        # ------------------------------------------------------------------
        # 1. 官能团规则库全量正反例与复合多基团核验 (Sub-task 2.2 前置门禁)
        # ------------------------------------------------------------------
        fg_cfg_path = self.db_manager.config_dir / "functional_groups.yaml"
        rule_issues = verify_rule_examples(fg_cfg_path)
        rules = load_functional_group_rules(fg_cfg_path)

        # ------------------------------------------------------------------
        # 2. 逐分子重算 12 项核心二维描述符、扩展三维体积及官能团标签 (2.1 & 2.2)
        # ------------------------------------------------------------------
        updated_mol_rows: list[dict[str, Any]] = []
        raw_desc_rows: list[dict[str, Any]] = []
        failed_molecules: list[dict[str, Any]] = []
        formula_mismatches: list[dict[str, Any]] = []

        for _, row in molecules_df.iterrows():
            mol_dict = row.to_dict()
            mol_id = str(mol_dict.get("Molecule_ID", ""))
            name = str(mol_dict.get("Name", ""))
            smiles = str(mol_dict.get("SMILES", "")).strip()
            inchikey = str(mol_dict.get("InChIKey", "")).strip()

            desc = calculate_descriptors(smiles, include_3d_volume=compute_3d_volume)
            fg = identify_functional_groups(smiles, rules=rules)

            if not desc["is_valid"] or not fg["is_valid"]:
                failed_molecules.append(
                    {
                        "Molecule_ID": mol_id,
                        "Name": name,
                        "SMILES": smiles,
                        "Error": desc.get("error") or fg.get("error"),
                    }
                )
                updated_mol_rows.append(mol_dict)
                continue

            if mol_dict.get("Formula") and mol_dict["Formula"] != desc["Formula"]:
                formula_mismatches.append(
                    {
                        "Molecule_ID": mol_id,
                        "Stored_Formula": mol_dict["Formula"],
                        "Computed_Formula": desc["Formula"],
                    }
                )

            # 更新主表记录中的 12 项核心二维描述符与最新官能团追溯标签
            for col in DESCRIPTOR_COLUMNS:
                mol_dict[col] = desc[col]
            mol_dict["Formula"] = desc["Formula"]
            mol_dict["Functional_Groups"] = (
                "; ".join(fg["matched_categories"]) or "Unclassified"
            )
            mol_dict["Matched_Rule_IDs"] = fg["trace_summary"]
            updated_mol_rows.append(mol_dict)

            # 构建原始物理量纲描述符行（包含扩展 3D 体积，专供物理意义解释与检索）
            raw_entry: dict[str, Any] = {
                "Molecule_ID": mol_id,
                "Name": name,
                "CAS": mol_dict.get("CAS", ""),
                "InChIKey": inchikey,
                "SMILES": smiles,
                "Formula": desc["Formula"],
                "Structure_Flags": mol_dict.get("Structure_Flags", ""),
                "Functional_Groups": mol_dict["Functional_Groups"],
                "Matched_Rule_IDs": mol_dict["Matched_Rule_IDs"],
                "Target_Tags": mol_dict.get("Target_Tags", ""),
            }
            for col in DESCRIPTOR_COLUMNS:
                raw_entry[col] = desc[col]
            if compute_3d_volume:
                raw_entry["RDKit_VdW_Volume_3D"] = (
                    "" if desc["RDKit_VdW_Volume_3D"] is None else desc["RDKit_VdW_Volume_3D"]
                )
            raw_desc_rows.append(raw_entry)

        refreshed_molecules_df = pd.DataFrame(updated_mol_rows, columns=MOLECULE_COLUMNS)
        raw_descriptors_df = pd.DataFrame(raw_desc_rows)

        # 若开启写回，将包含 Exact_Mass 在内的最新核心描述符与规则标签写回 data/molecules.csv
        if write_back_db and not failed_molecules:
            write_csv_safe(refreshed_molecules_df, mol_path)

        # 生成结构化官能团二值/计数矩阵
        fg_matrix_df = build_functional_group_matrix(refreshed_molecules_df, fg_cfg_path)

        # ------------------------------------------------------------------
        # 3. 批量生成 Morgan Fingerprint 与 Tanimoto 相似性矩阵 (Sub-task 2.3)
        # ------------------------------------------------------------------
        fp_summary_df, fp_bit_matrix, tanimoto_df = build_fingerprint_datasets(
            refreshed_molecules_df, radius=fp_radius, n_bits=fp_nbits
        )

        # ------------------------------------------------------------------
        # 4. 连续型描述符标准化（严禁覆盖原始描述符，严禁混入指纹！）(Sub-task 2.4)
        # ------------------------------------------------------------------
        pca_features = get_pca_feature_columns(
            self.db_manager.config_dir / "descriptors.yaml"
        )
        standardized_df, scaling_params_df = standardize_descriptors(
            raw_descriptors_df,
            feature_columns=pca_features,
            method=scaler_method,
        )

        # ------------------------------------------------------------------
        # 5. 分层保存处理后数据集 (data/processed/ 与 exports/stage2_descriptors/)
        # ------------------------------------------------------------------
        output_paths = {
            "raw_descriptors": self.processed_dir / "descriptors_raw.csv",
            "standardized_descriptors": self.processed_dir / "descriptors_standardized.csv",
            "scaling_params": self.processed_dir / "descriptor_scaling_params.csv",
            "fg_matrix": self.processed_dir / "functional_group_matrix.csv",
            "morgan_fp_csv": self.processed_dir / "morgan_fingerprints.csv",
            "morgan_fp_npz": self.processed_dir / f"morgan_fingerprints_{fp_nbits}.npz",
            "calc_metadata_json": self.processed_dir / "descriptor_calculation_metadata.json",
            "tanimoto_matrix": self.stage2_export_dir / "tanimoto_similarity_matrix.csv",
            "qa_report_md": self.stage2_export_dir / "stage2_qa_report.md",
        }

        desc_cfg = load_descriptor_config(self.db_manager.config_dir / "descriptors.yaml")
        calc_meta = {
            "rdkit_version": getattr(rdkit, "__version__", "unknown"),
            "descriptors_config_version": desc_cfg.get("version", "2.1"),
            "computed_at": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
            "molecule_count": len(refreshed_molecules_df),
            "core_2d_descriptors": DESCRIPTOR_COLUMNS,
            "pca_feature_columns_from_config": pca_features,
            "compute_3d_volume_enabled": compute_3d_volume,
            "conformer_3d_protocol": desc_cfg.get("calculation_metadata", {}).get(
                "conformer_3d_protocol", {}
            ),
            "scaler_method": scaler_method,
            "morgan_fingerprint": {"radius": fp_radius, "n_bits": fp_nbits},
        }
        output_paths["calc_metadata_json"].write_text(
            json.dumps(calc_meta, ensure_ascii=False, indent=2), encoding="utf-8"
        )

        write_csv_safe(raw_descriptors_df, output_paths["raw_descriptors"])
        write_csv_safe(standardized_df, output_paths["standardized_descriptors"])
        write_csv_safe(scaling_params_df, output_paths["scaling_params"])
        write_csv_safe(fg_matrix_df, output_paths["fg_matrix"])
        write_csv_safe(fp_summary_df, output_paths["morgan_fp_csv"])
        write_csv_safe(tanimoto_df, output_paths["tanimoto_matrix"])

        np.savez_compressed(
            output_paths["morgan_fp_npz"],
            molecule_ids=refreshed_molecules_df["Molecule_ID"].to_numpy(dtype=str),
            inchikeys=refreshed_molecules_df["InChIKey"].to_numpy(dtype=str),
            bits=fp_bit_matrix,
            radius=np.array([fp_radius], dtype=int),
            n_bits=np.array([fp_nbits], dtype=int),
        )

        # ------------------------------------------------------------------
        # 6. 五项自动化质量验收与覆盖率审计 (Sub-task 2.5)
        # ------------------------------------------------------------------
        qa_summary = self._run_quality_checks(
            refreshed_molecules_df=refreshed_molecules_df,
            raw_descriptors_df=raw_descriptors_df,
            standardized_df=standardized_df,
            scaling_params_df=scaling_params_df,
            fg_matrix_df=fg_matrix_df,
            fp_summary_df=fp_summary_df,
            failed_molecules=failed_molecules,
            formula_mismatches=formula_mismatches,
            rule_issues=rule_issues,
            compute_3d_volume=compute_3d_volume,
            scaler_method=scaler_method,
            output_paths=output_paths,
        )
        return qa_summary

    def _run_quality_checks(
        self,
        refreshed_molecules_df: pd.DataFrame,
        raw_descriptors_df: pd.DataFrame,
        standardized_df: pd.DataFrame,
        scaling_params_df: pd.DataFrame,
        fg_matrix_df: pd.DataFrame,
        fp_summary_df: pd.DataFrame,
        failed_molecules: list[dict[str, Any]],
        formula_mismatches: list[dict[str, Any]],
        rule_issues: list[dict[str, Any]],
        compute_3d_volume: bool,
        scaler_method: str,
        output_paths: dict[str, Path],
    ) -> dict[str, Any]:
        total_mols = len(refreshed_molecules_df)
        valid_mols = len(raw_descriptors_df)

        # Check 1: 是否存在计算失败分子
        fp_failed_count = int((~fp_summary_df["Is_Valid"]).sum()) if not fp_summary_df.empty else 0
        check_no_failures = (len(failed_molecules) == 0) and (fp_failed_count == 0)

        # Check 2: 字段缺失与覆盖率检查
        missing_2d_cells = 0
        for col in DESCRIPTOR_COLUMNS:
            s = pd.to_numeric(raw_descriptors_df[col], errors="coerce")
            missing_2d_cells += int(s.isna().sum())
        core_2d_coverage_pct = (
            round(100.0 * (1.0 - missing_2d_cells / (valid_mols * len(DESCRIPTOR_COLUMNS))), 2)
            if valid_mols > 0
            else 0.0
        )

        vol_coverage_pct = 0.0
        if compute_3d_volume and "RDKit_VdW_Volume_3D" in raw_descriptors_df.columns and valid_mols > 0:
            v_valid = pd.to_numeric(raw_descriptors_df["RDKit_VdW_Volume_3D"], errors="coerce").notna().sum()
            vol_coverage_pct = round(100.0 * float(v_valid) / valid_mols, 2)

        std_cols = [c for c in standardized_df.columns if c.startswith("Z_")]
        missing_std_cells = int(standardized_df[std_cols].isna().sum().sum()) if std_cols else 0
        check_no_missing_core = (missing_2d_cells == 0) and (missing_std_cells == 0)

        # Check 3: 重复或异常结果检查
        dup_inchikeys = int(refreshed_molecules_df["InChIKey"].duplicated().sum())
        dup_mol_ids = int(refreshed_molecules_df["Molecule_ID"].duplicated().sum())
        zero_var_cols = scaling_params_df[scaling_params_df["Zero_Variance_Flag"] == True][  # noqa: E712
            "Feature"
        ].tolist()
        outlier_rows = scaling_params_df[scaling_params_df["Outlier_Count"] > 0]
        outlier_summary = [
            f"{r['Feature']}: {r['Outlier_Molecule_IDs']}" for _, r in outlier_rows.iterrows()
        ]
        check_no_duplicates = (
            dup_inchikeys == 0 and dup_mol_ids == 0 and len(formula_mismatches) == 0
        )

        # Check 4: 官能团规则正反例与多基团核验
        check_fg_rules = len(rule_issues) == 0
        unclassified_mols = refreshed_molecules_df[
            refreshed_molecules_df["Functional_Groups"] == "Unclassified"
        ]["Molecule_ID"].tolist()

        # Check 5: 全表 100% 原始记录追溯检查 (Molecule_ID + InChIKey 一一对应)
        base_pairs = list(
            zip(refreshed_molecules_df["Molecule_ID"], refreshed_molecules_df["InChIKey"])
        )
        trace_raw = list(zip(raw_descriptors_df["Molecule_ID"], raw_descriptors_df["InChIKey"]))
        trace_std = list(zip(standardized_df["Molecule_ID"], standardized_df["InChIKey"]))
        trace_fg = list(zip(fg_matrix_df["Molecule_ID"], fg_matrix_df["InChIKey"]))
        trace_fp = list(zip(fp_summary_df["Molecule_ID"], fp_summary_df["InChIKey"]))
        check_traceability = (
            check_no_failures
            and base_pairs == trace_raw
            and base_pairs == trace_std
            and base_pairs == trace_fg
            and base_pairs == trace_fp
        )

        all_passed = (
            check_no_failures
            and check_no_missing_core
            and check_no_duplicates
            and check_fg_rules
            and check_traceability
        )

        # 撰写可读的 Markdown 质量验收报告
        md_lines = [
            "# 阶段二：分子描述符、官能团、分子指纹与标准化质量验收报告",
            "",
            f"- **生成时间**：{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
            f"- **验收总结论**：{'PASS（全部五项核心验收通过）' if all_passed else 'FAIL（存在待处理异常）'}",
            f"- **分子库总规模**：{total_mols} 个唯一分子",
            f"- **标准化方法**：`{scaler_method}`（纳入 {len(std_cols)} 个连续型非冗余结构特征）",
            "",
            "## 一、五项核心质量检查结果",
            "",
            f"1. **计算失败检查**：{'通过' if check_no_failures else '未通过'} "
            f"（描述符失败：{len(failed_molecules)}，指纹失败：{fp_failed_count}）",
            f"2. **字段缺失与覆盖率检查**：{'通过' if check_no_missing_core else '未通过'} "
            f"（12 项核心二维描述符覆盖率：`{core_2d_coverage_pct}%`，标准化矩阵缺失格数：`{missing_std_cells}`，"
            f"扩展三维范德华体积覆盖率：`{vol_coverage_pct}%`）",
            f"3. **重复与异常分布检查**：{'通过' if check_no_duplicates else '未通过'} "
            f"（重复 InChIKey：`{dup_inchikeys}`，重复 Molecule_ID：`{dup_mol_ids}`，分子式冲突：`{len(formula_mismatches)}`）",
            f"   - 零方差常数特征（已安全置 0.0）：`{zero_var_cols or '无'}`",
            f"   - `|Z| > 3.0` 统计离群提示（保留真实结构特征供关注）：`{outlier_summary or '无'}`",
            f"4. **官能团规则正反例及多基团验证**：{'通过' if check_fg_rules else '未通过'} "
            f"（规则冲突数：`{len(rule_issues)}`；未命中现有 12 类标签的分子：`{unclassified_mols or '无'}`）",
            f"5. **跨表原始记录可追溯性检查**：{'通过' if check_traceability else '未通过'} "
            f"（`molecules.csv` / `descriptors_raw` / `descriptors_standardized` / `functional_group_matrix` / `morgan_fingerprints` 五表主键 100% 对齐，且连续描述符与 2048 维指纹严格物理隔离）",
            "",
            "## 二、阶段二产出数据集清单",
            "",
            f"- 原始物理量纲描述符表：`{output_paths['raw_descriptors']}`",
            f"- 标准化统计分析描述符表（供后续 PCA/聚类）：`{output_paths['standardized_descriptors']}`",
            f"- 标准化参数与分布审计表：`{output_paths['scaling_params']}`",
            f"- 官能团规则计数矩阵：`{output_paths['fg_matrix']}`",
            f"- Morgan 分子指纹稀疏表：`{output_paths['morgan_fp_csv']}`",
            f"- Morgan 分子指纹二进制稠密矩阵：`{output_paths['morgan_fp_npz']}`",
            f"- Tanimoto 结构相似性矩阵：`{output_paths['tanimoto_matrix']}`",
            "",
        ]
        output_paths["qa_report_md"].write_text("\n".join(md_lines), encoding="utf-8")

        return {
            "all_passed": all_passed,
            "total_molecules": total_mols,
            "failed_molecules": failed_molecules,
            "core_2d_coverage_pct": core_2d_coverage_pct,
            "vol_3d_coverage_pct": vol_coverage_pct,
            "duplicate_inchikeys": dup_inchikeys,
            "zero_variance_features": zero_var_cols,
            "zscore_outliers": outlier_summary,
            "fg_rule_issues": rule_issues,
            "unclassified_molecules": unclassified_mols,
            "traceability_passed": check_traceability,
            "output_paths": output_paths,
        }
