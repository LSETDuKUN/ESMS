"""测试 Project 1.5 PubChem Collector：唯一命中、去重合并、多候选歧义隔离、未找到与失败报告。"""

from __future__ import annotations

import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Any

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from modules.database import SolventDatabaseManager  # noqa: E402
from modules.import_pipeline import PubChemImportPipeline  # noqa: E402
from modules.molecule_search import PubChemMoleculeSearcher  # noqa: E402


class MockPubChemClient:
    """离线确定性模拟 PubChem PUG REST 客户端，覆盖全部五种检索状态。"""

    NAME_TO_CIDS = {
        "Trimethyl phosphate": [31381],
        "512-56-1": [31381],
        "1,2-Dimethoxyethane": [8071],
        "110-71-4": [8071],
        "Ambiguous Ester": [9001, 9002],
        "WrongCAS_Conflict_Name": [31381],
        "96-49-1": [7303],  # Ethylene carbonate CAS, 与 WrongCAS_Conflict_Name 故意制造冲突
    }

    CID_RECORDS = {
        31381: {
            "CID": 31381,
            "Title": "Trimethyl phosphate",
            "IUPACName": "trimethyl phosphate",
            "MolecularFormula": "C3H9O4P",
            "PubChem_SMILES": "COP(=O)(OC)OC",
            "PubChem_Connectivity_SMILES": "COP(=O)(OC)OC",
            "InChI": "InChI=1S/C3H9O4P/c1-5-8(4,6-2)7-3/h1-3H3",
            "InChIKey": "WVLBCYQTWNRGJH-UHFFFAOYSA-N",
            "PubChem_URL": "https://pubchem.ncbi.nlm.nih.gov/compound/31381",
            "Retrieved_At_UTC": "2026-11-30T10:00:00Z",
        },
        8071: {
            "CID": 8071,
            "Title": "1,2-Dimethoxyethane",
            "IUPACName": "1,2-dimethoxyethane",
            "MolecularFormula": "C4H10O2",
            "PubChem_SMILES": "COCCOC",
            "PubChem_Connectivity_SMILES": "COCCOC",
            "InChI": "InChI=1S/C4H10O2/c1-5-3-4-6-2/h3-4H2,1-2H3",
            "InChIKey": "XTHFKEDIFFGKHM-UHFFFAOYSA-N",
            "PubChem_URL": "https://pubchem.ncbi.nlm.nih.gov/compound/8071",
            "Retrieved_At_UTC": "2026-11-30T10:00:01Z",
        },
        7303: {
            "CID": 7303,
            "Title": "Ethylene carbonate",
            "IUPACName": "1,3-dioxolan-2-one",
            "MolecularFormula": "C3H4O3",
            "PubChem_SMILES": "C1COC(=O)O1",
            "PubChem_Connectivity_SMILES": "C1COC(=O)O1",
            "InChI": "InChI=1S/C3H4O3/c4-3-5-1-2-6-3/h1-2H2",
            "InChIKey": "KMTRUDSVKNLOMY-UHFFFAOYSA-N",
            "PubChem_URL": "https://pubchem.ncbi.nlm.nih.gov/compound/7303",
            "Retrieved_At_UTC": "2026-11-30T10:00:02Z",
        },
        9001: {
            "CID": 9001,
            "Title": "Isomer Alpha",
            "IUPACName": "methyl propanoate",
            "MolecularFormula": "C4H8O2",
            "PubChem_SMILES": "CCC(=O)OC",
            "PubChem_Connectivity_SMILES": "CCC(=O)OC",
            "InChI": "",
            "InChIKey": "RJUFJBKOKNCXHH-UHFFFAOYSA-N",
            "PubChem_URL": "https://pubchem.ncbi.nlm.nih.gov/compound/9001",
            "Retrieved_At_UTC": "2026-11-30T10:00:03Z",
        },
        9002: {
            "CID": 9002,
            "Title": "Isomer Beta",
            "IUPACName": "propyl formate",
            "MolecularFormula": "C4H8O2",
            "PubChem_SMILES": "CCCOC=O",
            "PubChem_Connectivity_SMILES": "CCCOC=O",
            "InChI": "",
            "InChIKey": "KFZMUXHSZQKFBJ-UHFFFAOYSA-N",
            "PubChem_URL": "https://pubchem.ncbi.nlm.nih.gov/compound/9002",
            "Retrieved_At_UTC": "2026-11-30T10:00:03Z",
        },
    }

    def get_cids_by_name(self, name_or_cas: str) -> dict[str, Any]:
        if name_or_cas == "Trigger_Network_Error":
            return {"status": "error", "cids": [], "error": "模拟网络超时"}
        if name_or_cas in self.NAME_TO_CIDS:
            return {"status": "ok", "cids": self.NAME_TO_CIDS[name_or_cas], "error": ""}
        return {"status": "not_found", "cids": [], "error": "未找到"}

    def get_cids_by_smiles(self, smiles: str) -> dict[str, Any]:
        return {"status": "not_found", "cids": [], "error": "未找到"}

    def get_compound_identities(self, cids: list[int]) -> dict[str, Any]:
        recs = [self.CID_RECORDS[c] for c in cids if c in self.CID_RECORDS]
        return {"status": "ok", "records": recs, "error": ""}

    def get_synonyms_and_cas(self, cid: int, max_aliases: int = 8) -> dict[str, Any]:
        if cid == 31381:
            return {"cas": "512-56-1", "aliases": ["TMP", "Trimethyl orthophosphate"]}
        return {"cas": "", "aliases": []}


class TestPubChemImportPipeline(unittest.TestCase):
    def setUp(self) -> None:
        self.temp_dir = Path(tempfile.mkdtemp())
        (self.temp_dir / "data").mkdir()
        (self.temp_dir / "config").mkdir()
        (self.temp_dir / "exports").mkdir()
        shutil.copy(
            PROJECT_ROOT / "config" / "functional_groups.yaml",
            self.temp_dir / "config" / "functional_groups.yaml",
        )
        shutil.copy(
            PROJECT_ROOT / "data" / "sources.csv",
            self.temp_dir / "data" / "sources.csv",
        )

        self.manager = SolventDatabaseManager(base_dir=self.temp_dir)
        # 预先写入 1,2-Dimethoxyethane 以验证重复去重
        self.manager.add_single_molecule_to_db(
            smiles="COCCOC",
            name="1,2-Dimethoxyethane",
            aliases="Monoglyme",
            cas="110-71-4",
            target_tags="Baseline_Reference",
        )

    def tearDown(self) -> None:
        shutil.rmtree(self.temp_dir, ignore_errors=True)

    def test_five_category_pipeline_reports_and_rdkit_recalculation(self) -> None:
        """验证批量导入准确产出：新增、重复归并、多候选歧义（含Name/CAS冲突）、未找到、失败五张报告。"""
        cand_csv = self.temp_dir / "data" / "candidate_list.csv"
        pd.DataFrame(
            [
                {
                    "Candidate_ID": "C1",
                    "Name": "Trimethyl phosphate",
                    "CAS": "512-56-1",
                    "Target_Tags": "Flame_Retardant; High_Temperature",
                },
                {
                    "Candidate_ID": "C2",
                    "Name": "1,2-Dimethoxyethane",
                    "Aliases": "DME_From_PubChem",
                    "CAS": "110-71-4",
                    "Target_Tags": "Li_Metal_Reference",
                },
                {
                    "Candidate_ID": "C3",
                    "Name": "Ambiguous Ester",
                    "CAS": "",
                    "Target_Tags": "",
                },
                {
                    "Candidate_ID": "C4",
                    "Name": "WrongCAS_Conflict_Name",
                    "CAS": "96-49-1",
                    "Target_Tags": "",
                },
                {
                    "Candidate_ID": "C5",
                    "Name": "NonExistentSolvent_XYZ_999",
                    "CAS": "",
                    "Target_Tags": "",
                },
                {
                    "Candidate_ID": "C6",
                    "Name": "Trigger_Network_Error",
                    "CAS": "",
                    "Target_Tags": "",
                },
            ]
        ).to_csv(cand_csv, index=False, encoding="utf-8")

        searcher = PubChemMoleculeSearcher(client=MockPubChemClient())  # type: ignore[arg-type]
        pipeline = PubChemImportPipeline(db_manager=self.manager, searcher=searcher)

        summary = pipeline.run_from_candidates_csv(cand_csv, commit_to_db=True)
        self.assertEqual(summary["total_candidates"], 6)
        self.assertEqual(summary["added_count"], 1)       # Trimethyl phosphate
        self.assertEqual(summary["duplicate_count"], 1)   # 1,2-Dimethoxyethane
        self.assertEqual(summary["ambiguous_count"], 2)   # C3 多CID + C4 Name/CAS冲突
        self.assertEqual(summary["not_found_count"], 1)   # C5
        self.assertEqual(summary["failed_count"], 1)      # C6
        self.assertEqual(summary["total_db_molecules"], 2)

        # 验证新增的 TMP 由本地 RDKit 计算了描述符并写入主库
        db_df = self.manager.load_molecules_db()
        tmp_row = db_df[db_df["Name"] == "Trimethyl phosphate"].iloc[0]
        self.assertEqual(tmp_row["PubChem_CID"], "31381")
        self.assertEqual(tmp_row["Matched_Rule_IDs"], "FG_004:Phosphate_Ester")
        self.assertAlmostEqual(float(tmp_row["TPSA"]), 44.76, places=2)
        self.assertTrue(tmp_row["Source_ID"].startswith("SRC_"))


if __name__ == "__main__":
    unittest.main()
