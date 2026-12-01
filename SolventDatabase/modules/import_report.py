"""PubChem 批量检索与导入报告生成模块 (Import Report Generator)。

负责输出五类标准化核验清单与可读汇总报告：
1. added_molecules.csv       —— 新增分子记录
2. duplicate_molecules.csv   —— 重复分子与立体/质子化近亲变体报告
3. ambiguous_candidates.csv  —— 多个候选匹配的待人工确认列表
4. not_found_molecules.csv   —— 未找到的分子列表
5. failed_queries.csv        —— 数据获取或交叉校验失败报告
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd

from .csv_io import write_csv_safe


class ImportReportBundle:
    """收集单批次 PubChem 检索导入结果并导出五张分类核验表。"""

    def __init__(self) -> None:
        self.added_rows: list[dict[str, Any]] = []
        self.duplicate_rows: list[dict[str, Any]] = []
        self.ambiguous_rows: list[dict[str, Any]] = []
        self.not_found_rows: list[dict[str, Any]] = []
        self.failed_rows: list[dict[str, Any]] = []

    def record_added(self, mol_record: dict[str, Any], matched_by: str, retrieved_utc: str) -> None:
        self.added_rows.append(
            {
                "Molecule_ID": mol_record.get("Molecule_ID", ""),
                "Name": mol_record.get("Name", ""),
                "Aliases": mol_record.get("Aliases", ""),
                "CAS": mol_record.get("CAS", ""),
                "PubChem_CID": mol_record.get("PubChem_CID", ""),
                "Formula": mol_record.get("Formula", ""),
                "Raw_SMILES": mol_record.get("Raw_SMILES", ""),
                "Canonical_SMILES": mol_record.get("SMILES", ""),
                "InChIKey": mol_record.get("InChIKey", ""),
                "Structure_Flags": mol_record.get("Structure_Flags", ""),
                "Molecular_Weight": mol_record.get("Molecular_Weight", ""),
                "TPSA": mol_record.get("TPSA", ""),
                "RDKit_Crippen_LogP": mol_record.get("RDKit_Crippen_LogP", ""),
                "Matched_Rule_IDs": mol_record.get("Matched_Rule_IDs", ""),
                "Target_Tags": mol_record.get("Target_Tags", ""),
                "Matched_By": matched_by,
                "Source_ID": mol_record.get("Source_ID", ""),
                "Retrieved_At_UTC": retrieved_utc,
            }
        )

    def record_duplicate(
        self,
        candidate_id: str,
        input_name: str,
        pubchem_cid: int | str,
        inchikey: str,
        target_molecule_id: str,
        primary_name: str,
        merged_aliases: str,
        duplicate_type: str = "Exact_InChIKey_Merged",
    ) -> None:
        self.duplicate_rows.append(
            {
                "Candidate_ID": candidate_id,
                "Input_Name": input_name,
                "PubChem_CID": pubchem_cid,
                "InChIKey": inchikey,
                "Duplicate_Type": duplicate_type,
                "Target_Molecule_ID": target_molecule_id,
                "Existing_Primary_Name": primary_name,
                "Updated_Aliases": merged_aliases,
            }
        )

    def record_ambiguous(self, amb_result: dict[str, Any]) -> None:
        previews = amb_result.get("Candidates_Preview", [])
        preview_summary = " | ".join(
            f"CID:{p['CID']} ({p['Title'] or p['IUPACName']}, {p['MolecularFormula']}, SMILES={p['PubChem_SMILES']})"
            for p in previews
        )
        self.ambiguous_rows.append(
            {
                "Candidate_ID": amb_result.get("Candidate_ID", ""),
                "Input_Name": amb_result.get("Input_Name", ""),
                "Input_CAS": amb_result.get("Input_CAS", ""),
                "Matched_By": amb_result.get("Matched_By", ""),
                "Total_Candidate_CIDs": amb_result.get("Total_Candidate_CIDs", 0),
                "Candidate_CID_List": "; ".join(str(c) for c in amb_result.get("Candidate_CIDs", [])),
                "Candidates_Detail": preview_summary,
                "Reason": amb_result.get("Reason", ""),
                "Action_Required": "请在 candidate_list.csv 的 Preferred_CID 列填入确认后的唯一 CID 后重跑",
            }
        )

    def record_not_found(self, nf_result: dict[str, Any]) -> None:
        self.not_found_rows.append(
            {
                "Candidate_ID": nf_result.get("Candidate_ID", ""),
                "Input_Name": nf_result.get("Input_Name", ""),
                "Input_CAS": nf_result.get("Input_CAS", ""),
                "Input_SMILES": nf_result.get("Input_SMILES", ""),
                "Query_Mode": nf_result.get("Query_Mode", ""),
                "Reason": nf_result.get("Reason", ""),
            }
        )

    def record_failed(self, fail_result: dict[str, Any]) -> None:
        self.failed_rows.append(
            {
                "Candidate_ID": fail_result.get("Candidate_ID", ""),
                "Input_Name": fail_result.get("Input_Name", ""),
                "Input_CAS": fail_result.get("Input_CAS", ""),
                "Input_SMILES": fail_result.get("Input_SMILES", ""),
                "Error": fail_result.get("Error", ""),
            }
        )

    def export_all(self, output_dir: str | Path) -> dict[str, Path]:
        """将五类报告保存为 UTF-8 with BOM 编码的 CSV 及一份 Markdown 摘要。"""
        out_path = Path(output_dir)
        out_path.mkdir(parents=True, exist_ok=True)

        files = {
            "added": out_path / "added_molecules.csv",
            "duplicates": out_path / "duplicate_molecules.csv",
            "ambiguous": out_path / "ambiguous_candidates.csv",
            "not_found": out_path / "not_found_molecules.csv",
            "failed": out_path / "failed_queries.csv",
            "summary_md": out_path / "import_summary.md",
        }

        write_csv_safe(
            pd.DataFrame(
                self.added_rows,
                columns=[
                    "Molecule_ID",
                    "Name",
                    "Aliases",
                    "CAS",
                    "PubChem_CID",
                    "Formula",
                    "Raw_SMILES",
                    "Canonical_SMILES",
                    "InChIKey",
                    "Structure_Flags",
                    "Molecular_Weight",
                    "TPSA",
                    "RDKit_Crippen_LogP",
                    "Matched_Rule_IDs",
                    "Target_Tags",
                    "Matched_By",
                    "Source_ID",
                    "Retrieved_At_UTC",
                ],
            ),
            files["added"],
        )

        write_csv_safe(
            pd.DataFrame(
                self.duplicate_rows,
                columns=[
                    "Candidate_ID",
                    "Input_Name",
                    "PubChem_CID",
                    "InChIKey",
                    "Duplicate_Type",
                    "Target_Molecule_ID",
                    "Existing_Primary_Name",
                    "Updated_Aliases",
                ],
            ),
            files["duplicates"],
        )

        write_csv_safe(
            pd.DataFrame(
                self.ambiguous_rows,
                columns=[
                    "Candidate_ID",
                    "Input_Name",
                    "Input_CAS",
                    "Matched_By",
                    "Total_Candidate_CIDs",
                    "Candidate_CID_List",
                    "Candidates_Detail",
                    "Reason",
                    "Action_Required",
                ],
            ),
            files["ambiguous"],
        )

        write_csv_safe(
            pd.DataFrame(
                self.not_found_rows,
                columns=[
                    "Candidate_ID",
                    "Input_Name",
                    "Input_CAS",
                    "Input_SMILES",
                    "Query_Mode",
                    "Reason",
                ],
            ),
            files["not_found"],
        )

        write_csv_safe(
            pd.DataFrame(
                self.failed_rows,
                columns=[
                    "Candidate_ID",
                    "Input_Name",
                    "Input_CAS",
                    "Input_SMILES",
                    "Error",
                ],
            ),
            files["failed"],
        )

        total = (
            len(self.added_rows)
            + len(self.duplicate_rows)
            + len(self.ambiguous_rows)
            + len(self.not_found_rows)
            + len(self.failed_rows)
        )
        md_lines = [
            "# PubChem Collector 批量检索与导入报告",
            "",
            f"- **处理候选记录总数**：{total}",
            f"- **新增唯一分子数 (`added_molecules.csv`)**：{len(self.added_rows)}",
            f"- **重复归并/近亲记录 (`duplicate_molecules.csv`)**：{len(self.duplicate_rows)}",
            f"- **多候选待人工确认 (`ambiguous_candidates.csv`)**：{len(self.ambiguous_rows)}",
            f"- **未检索到记录 (`not_found_molecules.csv`)**：{len(self.not_found_rows)}",
            f"- **获取或校验失败 (`failed_queries.csv`)**：{len(self.failed_rows)}",
            "",
        ]
        files["summary_md"].write_text("\n".join(md_lines), encoding="utf-8")
        return files
