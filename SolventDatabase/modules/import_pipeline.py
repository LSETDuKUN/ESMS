"""PubChem 批量导入流水线模块 (Import Pipeline)。

主流程：
candidate_list.csv
  -> PubChem 检索与交叉验证 (molecule_search)
  -> 唯一命中结构规范化 + RDKit 本地重算基础描述符与官能团
  -> 本地数据库 InChIKey 查重（合并同构别名与多目标标签；独立标记立体/质子化变体）
  -> 自动在 sources.csv 登记 PubChem 检索批次与时间戳
  -> 导出五类核验报告 (import_report)
  -> 可选确认写入 data/molecules.csv
"""

from __future__ import annotations

from datetime import date
from pathlib import Path
from typing import Any

import pandas as pd

from .csv_io import read_csv_safe, write_csv_safe
from .database import MOLECULE_COLUMNS, SolventDatabaseManager
from .duplicate_checker import DuplicateRegistry
from .import_report import ImportReportBundle
from .molecule_search import PubChemMoleculeSearcher


class PubChemImportPipeline:
    """协调候选清单检索、RDKit 重算、本地去重与报告输出。"""

    def __init__(
        self,
        db_manager: SolventDatabaseManager | None = None,
        searcher: PubChemMoleculeSearcher | None = None,
    ) -> None:
        self.db_manager = db_manager or SolventDatabaseManager()
        self.searcher = searcher or PubChemMoleculeSearcher()

    def run_from_candidates_csv(
        self,
        candidate_csv: str | Path,
        commit_to_db: bool = False,
        report_dir: str | Path | None = None,
        molecules_csv: str | Path | None = None,
    ) -> dict[str, Any]:
        """读取候选分子名单 CSV，执行检索、去重、校验并输出全套报告。"""
        cand_path = Path(candidate_csv)
        if not cand_path.exists():
            raise FileNotFoundError(f"未找到候选分子清单文件: {cand_path}")

        target_mol_csv = (
            Path(molecules_csv)
            if molecules_csv
            else self.db_manager.data_dir / "molecules.csv"
        )
        out_report_dir = (
            Path(report_dir)
            if report_dir
            else self.db_manager.export_dir / "pubchem_import"
        )

        # 1. 载入当前已入库分子至去重注册器
        existing_df = self.db_manager.load_molecules_db(target_mol_csv)
        reg = DuplicateRegistry()
        for _, row in existing_df.iterrows():
            reg.register_or_merge(row.to_dict())

        # 2. 在 sources.csv 注册本次 PubChem PUG REST 数据源标识
        today_str = date.today().isoformat()
        pubchem_source_id = self.db_manager.register_source(
            source_name="PubChem Compound Database (PUG REST API)",
            source_type="Database_API",
            doi_or_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug",
            raw_location="PubChem Compound CID Identity + Local RDKit Descriptors",
            notes="外部数据库提供分子身份与SMILES，本地RDKit重算全部结构描述符",
            access_date=today_str,
        )

        cand_df = read_csv_safe(cand_path)
        report = ImportReportBundle()

        for idx, row in cand_df.iterrows():
            cand = row.to_dict()
            cand_id = cand.get("Candidate_ID") or f"CAND_{idx + 1:03d}"
            cand["Candidate_ID"] = cand_id

            res = self.searcher.search_candidate(cand)
            status = res["status"]

            if status == "not_found":
                report.record_not_found(res)
                continue

            if status == "failed":
                report.record_failed(res)
                continue

            if status == "ambiguous":
                report.record_ambiguous(res)
                continue

            # status == "matched_unique"
            pub_rec = res["PubChem_Record"]
            parsed = res["Parsed"]
            cid_str = str(pub_rec["CID"])
            origin_str = f"{cand_id}(PubChem_CID:{cid_str})"

            enriched = self.db_manager.build_enriched_molecule_record(
                parsed=parsed,
                origin_id=origin_str,
                source_id=pubchem_source_id,
                pubchem_cid=cid_str,
                target_tags=res.get("Target_Tags", ""),
                notes=res.get("Notes", ""),
            )

            pre_variant_count = len(reg.variant_events)
            stored_rec, is_new = reg.register_or_merge(enriched)

            if is_new:
                report.record_added(
                    stored_rec,
                    matched_by=res["Matched_By"],
                    retrieved_utc=pub_rec["Retrieved_At_UTC"],
                )
                # 若触发了同骨架立体异构/质子化变体提醒，也在重复与变体报告中留痕提示
                if len(reg.variant_events) > pre_variant_count:
                    latest_var = reg.variant_events[-1]
                    report.record_duplicate(
                        candidate_id=cand_id,
                        input_name=parsed["Name"],
                        pubchem_cid=cid_str,
                        inchikey=parsed["InChIKey"],
                        target_molecule_id=latest_var["Related_Molecule_IDs"],
                        primary_name=f"[独立保留为 {stored_rec['Molecule_ID']}]",
                        merged_aliases=stored_rec["Aliases"],
                        duplicate_type=latest_var["Variant_Kind"],
                    )
            else:
                report.record_duplicate(
                    candidate_id=cand_id,
                    input_name=parsed["Name"],
                    pubchem_cid=cid_str,
                    inchikey=parsed["InChIKey"],
                    target_molecule_id=stored_rec["Molecule_ID"],
                    primary_name=stored_rec["Name"],
                    merged_aliases=stored_rec["Aliases"],
                    duplicate_type="Exact_InChIKey_Merged",
                )

        report_files = report.export_all(out_report_dir)

        if commit_to_db:
            final_df = pd.DataFrame(reg.unique_molecules)
            if final_df.empty:
                final_df = pd.DataFrame(columns=MOLECULE_COLUMNS)
            else:
                for col in MOLECULE_COLUMNS:
                    if col not in final_df.columns:
                        final_df[col] = ""
                final_df = final_df[MOLECULE_COLUMNS]
            write_csv_safe(final_df, target_mol_csv)

        return {
            "commit_to_db": commit_to_db,
            "total_candidates": len(cand_df),
            "added_count": len(report.added_rows),
            "duplicate_count": len(report.duplicate_rows),
            "ambiguous_count": len(report.ambiguous_rows),
            "not_found_count": len(report.not_found_rows),
            "failed_count": len(report.failed_rows),
            "total_db_molecules": len(reg.unique_molecules),
            "report_files": report_files,
            "source_id": pubchem_source_id,
        }
