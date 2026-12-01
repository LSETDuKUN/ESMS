"""Stage 5.2 候选分子多通道导入、歧义隔离、断点恢复、安全原子写入与备份恢复单元测试。

覆盖验收用例：
- T5-01: 名称/CAS/CID/SMILES 批量导入及 55 分子单批容量验证
- T5-02: 已存在分子重复导入不新增重复主键（自动合并别名与目标标签）
- T5-03: 输入名称与 CAS 冲突（或多候选 CID）自动进入 Ambiguous_Identity 歧义队列并拦截未确认入库
- T5-04: ChemDraw MOL / 多记录 SDF 文件解析、原始二维坐标保留与重绘对比图生成
- T5-05: 非法 SMILES 与损坏 MOL 结构报错并保留原始输入，绝不编造结构、绝不写入主库
- T5-07: 批量检索中途网络异常可断点恢复，已完成记录不丢失不重复
- T5-13: 重复点击正式入库完全幂等（不重复建行、不重复记日志）
- T5-17: 模拟中途写入异常时原 CSV 字节零损坏，且支持从备份完整恢复
"""

from __future__ import annotations

import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

from modules.molecule_search import PubChemMoleculeSearcher  # noqa: E402
from modules.safe_storage import (  # noqa: E402
    create_db_backup,
    restore_db_backup,
    snapshot_core_db_hashes,
)
from ui.components.structure_viewer import mol_to_png_bytes, mol_to_svg  # noqa: E402
from ui.services.molecule_service import (  # noqa: E402
    MoleculeWorkbenchService,
    parse_mol_or_sdf_content,
)


class _FakePubChemClient:
    """可控离线 PubChem 桩客户端：支持唯一命中、多候选歧义、Name/CAS 冲突与指定次数网络超时模拟。"""

    def __init__(self, fail_once_queries: set[str] | None = None) -> None:
        self.fail_once_queries = set(fail_once_queries or set())
        self.call_log: list[str] = []

    def get_cids_by_name(self, name_or_cas: str) -> dict[str, Any]:
        q = name_or_cas.strip()
        self.call_log.append(f"name:{q}")
        if q in self.fail_once_queries:
            self.fail_once_queries.remove(q)
            return {"status": "error", "cids": [], "error": "Simulated network timeout"}

        mapping = {
            "Fluoroethylene carbonate": [9990373],
            "114435-02-8": [9990373],
            "Tris(2,2,2-trifluoroethyl) phosphate": [67739],
            "358-63-4": [67739],
            "Trimethyl phosphate": [31381],
            "512-56-1": [31381],
            "96-49-1": [7303],  # Ethylene carbonate -> 用于构造 Name/CAS 冲突
            "Ambiguous sulfone": [11101, 11102],
        }
        if q in mapping:
            return {"status": "ok", "cids": mapping[q], "error": ""}
        return {"status": "not_found", "cids": [], "error": "Not found"}

    def get_cids_by_smiles(self, smiles: str) -> dict[str, Any]:
        self.call_log.append(f"smiles:{smiles}")
        return {"status": "not_found", "cids": [], "error": "Novel literature molecule"}

    def get_compound_identities(self, cids: list[int]) -> dict[str, Any]:
        db = {
            9990373: {
                "CID": 9990373,
                "Title": "Fluoroethylene carbonate",
                "IUPACName": "4-fluoro-1,3-dioxolan-2-one",
                "MolecularFormula": "C3H3FO3",
                "PubChem_SMILES": "O=C1OCC(F)O1",
                "PubChem_Connectivity_SMILES": "O=C1OCC(F)O1",
                "InChI": "InChI=1S/C3H3FO3/c4-2-1-6-3(5)7-2/h2H,1H2",
                "InChIKey": "RWWYLEGWBNMMLJ-UHFFFAOYSA-N",
                "PubChem_URL": "https://pubchem.ncbi.nlm.nih.gov/compound/9990373",
                "Retrieved_At_UTC": "2026-12-01T08:00:00Z",
            },
            67739: {
                "CID": 67739,
                "Title": "Tris(2,2,2-trifluoroethyl) phosphate",
                "IUPACName": "tris(2,2,2-trifluoroethyl) phosphate",
                "MolecularFormula": "C6H6F9O4P",
                "PubChem_SMILES": "O=P(OCC(F)(F)F)(OCC(F)(F)F)OCC(F)(F)F",
                "PubChem_Connectivity_SMILES": "O=P(OCC(F)(F)F)(OCC(F)(F)F)OCC(F)(F)F",
                "InChI": "",
                "InChIKey": "TVYLLZQTGLZFBW-UHFFFAOYSA-N",
                "PubChem_URL": "https://pubchem.ncbi.nlm.nih.gov/compound/67739",
                "Retrieved_At_UTC": "2026-12-01T08:00:00Z",
            },
            31381: {
                "CID": 31381,
                "Title": "Trimethyl phosphate",
                "IUPACName": "trimethyl phosphate",
                "MolecularFormula": "C3H9O4P",
                "PubChem_SMILES": "COP(=O)(OC)OC",
                "PubChem_Connectivity_SMILES": "COP(=O)(OC)OC",
                "InChI": "",
                "InChIKey": "WVLBCYQITXONBZ-UHFFFAOYSA-N",
                "PubChem_URL": "https://pubchem.ncbi.nlm.nih.gov/compound/31381",
                "Retrieved_At_UTC": "2026-12-01T08:00:00Z",
            },
            7303: {
                "CID": 7303,
                "Title": "Ethylene carbonate",
                "IUPACName": "1,3-dioxolan-2-one",
                "MolecularFormula": "C3H4O3",
                "PubChem_SMILES": "O=C1OCCO1",
                "PubChem_Connectivity_SMILES": "O=C1OCCO1",
                "InChI": "",
                "InChIKey": "KMTRUDSVKNLOMY-UHFFFAOYSA-N",
                "PubChem_URL": "https://pubchem.ncbi.nlm.nih.gov/compound/7303",
                "Retrieved_At_UTC": "2026-12-01T08:00:00Z",
            },
            11101: {
                "CID": 11101,
                "Title": "Ethyl methyl sulfone",
                "IUPACName": "1-methylsulfonylethane",
                "MolecularFormula": "C3H8O2S",
                "PubChem_SMILES": "CCS(=O)(=O)C",
                "PubChem_Connectivity_SMILES": "CCS(=O)(=O)C",
                "InChI": "",
                "InChIKey": "XJWSAJYUBXQQDR-UHFFFAOYSA-N",
                "PubChem_URL": "https://pubchem.ncbi.nlm.nih.gov/compound/11101",
                "Retrieved_At_UTC": "2026-12-01T08:00:00Z",
            },
            11102: {
                "CID": 11102,
                "Title": "Dipropyl sulfone",
                "IUPACName": "1-propylsulfonylpropane",
                "MolecularFormula": "C6H14O2S",
                "PubChem_SMILES": "CCCS(=O)(=O)CCC",
                "PubChem_Connectivity_SMILES": "CCCS(=O)(=O)CCC",
                "InChI": "",
                "InChIKey": "BCHPAWOBZFAVMR-UHFFFAOYSA-N",
                "PubChem_URL": "https://pubchem.ncbi.nlm.nih.gov/compound/11102",
                "Retrieved_At_UTC": "2026-12-01T08:00:00Z",
            },
        }
        recs = [db[c] for c in cids if c in db]
        if not recs:
            return {"status": "not_found", "records": [], "error": "No CID"}
        return {"status": "ok", "records": recs, "error": ""}

    def get_synonyms_and_cas(self, cid: int, max_aliases: int = 8) -> dict[str, Any]:
        cas_map = {9990373: "114435-02-8", 67739: "358-63-4", 31381: "512-56-1"}
        return {"cas": cas_map.get(cid, ""), "aliases": []}


class TestStage5MoleculeImportAndSafety(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp_dir = tempfile.TemporaryDirectory()
        self.sandbox_root = Path(self.tmp_dir.name)
        shutil.copytree(PROJECT_ROOT / "config", self.sandbox_root / "config")
        shutil.copytree(PROJECT_ROOT / "data", self.sandbox_root / "data")
        baseline = self.sandbox_root / "data/backups/stage5_commits/20261201_185209_813748_stage5_2_molecule_commit"
        for name in ("molecules.csv","sources.csv"):
            shutil.copyfile(baseline / name,self.sandbox_root / "data" / name)
        # 清理可能残留的 staging/audit 以保证洁净测试沙盒
        shutil.rmtree(self.sandbox_root / "data" / "staging", ignore_errors=True)
        shutil.rmtree(self.sandbox_root / "data" / "audit", ignore_errors=True)

        self.fake_client = _FakePubChemClient()
        self.searcher = PubChemMoleculeSearcher(client=self.fake_client)  # type: ignore[arg-type]
        self.service = MoleculeWorkbenchService(
            base_dir=self.sandbox_root, searcher=self.searcher
        )

    def tearDown(self) -> None:
        self.tmp_dir.cleanup()

    def test_t5_01_02_03_05_13_batch_stage_disambiguate_dedup_and_idempotent_commit(self) -> None:
        """覆盖 T5-01(批量导入)、T5-02(重复不建新主键)、T5-03(Name/CAS冲突隔离)、T5-05(坏结构保留拦截)、T5-13(幂等提交)。"""
        before_hashes = snapshot_core_db_hashes(self.sandbox_root / "data")
        initial_mol_count = len(self.service.db_manager.load_molecules_db())

        batch_input = [
            # 1. Name + CAS 唯一命中新分子 (FEC)
            {
                "Name": "Fluoroethylene carbonate",
                "CAS": "114435-02-8",
                "Aliases": "FEC",
                "Target_Tags": "High_Voltage",
                "Source_DOI": "10.1021/cr500003w",
            },
            # 2. 文献新分子仅提供 SMILES + DOI (DMTMSA，不在 FakePubChem 中，仍由本地 RDKit 精确解析)
            {
                "Name": "N,N-Dimethyltrifluoromethanesulfonamide",
                "SMILES": "CN(C)S(=O)(=O)C(F)(F)F",
                "Aliases": "DMTMSA",
                "Target_Tags": "High_Voltage; High_Temperature",
                "Source_DOI": "10.1038/s41560-020-0667-y",
            },
            # 3. 与库内已有 MOL_0013 (Trimethyl phosphate) 完全同构 -> T5-02
            {
                "Name": "Trimethyl phosphate",
                "CAS": "512-56-1",
                "Aliases": "TMP_Stage5_Alias",
                "Target_Tags": "Flame_Retardant; Sulfonamide_Cosolvent",
            },
            # 4. Name (TMP) 与 CAS (96-49-1, EC) 严重冲突 -> T5-03 必须进入 Ambiguous_Identity
            {
                "Name": "Trimethyl phosphate",
                "CAS": "96-49-1",
            },
            # 5. 非法 SMILES -> T5-05 报错并保留输入，不写入主库
            {
                "Name": "Broken_Fluorophosphonate",
                "SMILES": "C(F)(F)(F)(F)(F)P===O",
            },
        ]

        stage_res = self.service.stage_candidates(batch_input, use_pubchem=True)
        self.assertEqual(stage_res["page_status"], "Partial_Success")
        self.assertEqual(stage_res["total_submitted"], 5)

        # 关键检查：预演阶段绝不改动任何正式 CSV 主表！
        self.assertEqual(snapshot_core_db_hashes(self.sandbox_root / "data"), before_hashes)

        qdf = self.service.load_import_queue().set_index("Queue_ID")
        self.assertEqual(qdf.at["MQ_0001", "Import_Status"], "Pending_Identity_Check")
        self.assertEqual(qdf.at["MQ_0002", "Import_Status"], "Pending_Identity_Check")
        self.assertIn("Sulfonamide", qdf.at["MQ_0002", "Functional_Groups"])
        self.assertEqual(qdf.at["MQ_0003", "Duplicate_Type"], "Exact_InChIKey_Duplicate")
        self.assertEqual(qdf.at["MQ_0003", "Existing_Molecule_ID"], "MOL_0013")
        self.assertEqual(qdf.at["MQ_0004", "Import_Status"], "Ambiguous_Identity")
        self.assertEqual(qdf.at["MQ_0005", "Import_Status"], "Needs_Structure_Fix")
        self.assertEqual(qdf.at["MQ_0005", "Input_SMILES"], "C(F)(F)(F)(F)(F)P===O")

        # 试图直接将歧义项 MQ_0004 和坏结构项 MQ_0005 标记为 Identity_Confirmed 必须被硬门禁拦截！
        dec = self.service.set_queue_review_decision(
            queue_ids=["MQ_0001", "MQ_0002", "MQ_0003", "MQ_0004", "MQ_0005"],
            decision="Identity_Confirmed",
            review_note="第一轮审核",
            reviewer="Tester",
        )
        self.assertEqual(dec["updated_count"], 3)
        self.assertEqual(len(dec["blocked"]), 2)

        # 人工消解 MQ_0004：在预览中选择 CID 67739 或修正为 TFP 后确认
        resolve_res = self.service.resolve_or_edit_queue_item(
            queue_id="MQ_0004",
            edited_name="Tris(2,2,2-trifluoroethyl) phosphate",
            edited_cas="358-63-4",
            edited_smiles="O=P(OCC(F)(F)F)(OCC(F)(F)F)OCC(F)(F)F",
            source_doi="10.1149/1.1553789",
            review_note="人工核实修正冲突 CAS 为 TFP",
            reviewer="Tester",
            confirm_after_resolve=True,
        )
        self.assertTrue(resolve_res["success"])

        # 正式提交入库（新增 FEC、DMTMSA、TFP 共 3 个唯一新分子；TMP 合并别名不新建主键；MQ_0005 仍被排除）
        commit1 = self.service.commit_confirmed_molecules(reviewer="Tester")
        self.assertTrue(commit1["success"])
        self.assertEqual(commit1["added_count"], 3)
        self.assertEqual(commit1["merged_duplicate_count"], 1)

        after_mols = self.service.db_manager.load_molecules_db()
        self.assertEqual(len(after_mols), initial_mol_count + 3)
        self.assertEqual(after_mols["InChIKey"].nunique(), len(after_mols))

        # 验证 MOL_0013 合并了新别名和新目标标签且主键未变
        tmp_row = after_mols[after_mols["Molecule_ID"] == "MOL_0013"].iloc[0]
        self.assertIn("TMP_Stage5_Alias", tmp_row["Aliases"])
        self.assertIn("Sulfonamide_Cosolvent", tmp_row["Target_Tags"])

        # 验证 Source_DOI 已正式注册到 sources.csv
        sources_df = self.service.db_manager.load_sources()
        self.assertIn("10.1038/s41560-020-0667-y", sources_df["DOI_or_URL"].tolist())

        # T5-13：重复点击确认入库 100% 幂等，0 新增行
        commit2 = self.service.commit_confirmed_molecules(reviewer="Tester")
        self.assertEqual(commit2["added_count"], 0)
        self.assertEqual(commit2["merged_duplicate_count"], 0)
        self.assertEqual(commit2["skipped_already_committed_count"], 4)
        self.assertEqual(len(self.service.db_manager.load_molecules_db()), initial_mol_count + 3)

    def test_t5_04_and_capacity_55_molecules_mol_sdf_and_2d_rendering(self) -> None:
        """覆盖 T5-04(MOL/SDF解析与二维图对比渲染) 及 4.6 节单次导入 >= 50 个候选分子能力验收。"""
        mol_a = Chem.MolFromSmiles("O=C1OCC(F)O1")
        AllChem.Compute2DCoords(mol_a)
        block_a = Chem.MolToMolBlock(mol_a)

        mol_b = Chem.MolFromSmiles("CCS(=O)(=O)CC")
        AllChem.Compute2DCoords(mol_b)
        block_b = Chem.MolToMolBlock(mol_b)

        sdf_content = (
            f"{block_a}> <Name>\nFluoroethylene carbonate\n\n> <CAS>\n114435-02-8\n\n"
            f"> <Source_DOI>\n10.1021/fec\n\n$$$$\n"
            f"INVALID_MOL_HEADER\nBROKEN_COUNTS_LINE\nM  END\n$$$$\n"
            f"{block_b}> <Name>\nDiethyl sulfone\n\n$$$$\n"
        )
        extracted = parse_mol_or_sdf_content(sdf_content, source_filename="chemdraw_export.sdf")
        self.assertEqual(len(extracted), 3)
        self.assertEqual(extracted[0]["Name"], "Fluoroethylene carbonate")
        self.assertTrue(bool(extracted[1].get("_parse_error")))
        self.assertEqual(extracted[2]["Name"], "Diethyl sulfone")

        res = self.service.stage_candidates(extracted, use_pubchem=False)
        self.assertEqual(res["page_status"], "Partial_Success")

        qdf = self.service.load_import_queue()
        saved_molblock = self.service.get_uploaded_molblock(qdf.iloc[0])
        self.assertIn("M  END", saved_molblock)

        # 验证上传原始 MolBlock 与 RDKit Canonical SMILES 均可生成非空 SVG 与 PNG 二维图像
        svg_up = mol_to_svg(mol_block=saved_molblock, preserve_coords=True)
        svg_canon = mol_to_svg(smiles_or_inchi=str(qdf.iloc[0]["Canonical_SMILES"]))
        png_bytes = mol_to_png_bytes(smiles_or_inchi=str(qdf.iloc[0]["Canonical_SMILES"]))
        self.assertIn("<svg", svg_up)
        self.assertIn("<svg", svg_canon)
        self.assertTrue(png_bytes.startswith(b"\x89PNG"))

        # 验证单批次导入 55 个不同烷基链/含氟酯醚分子 (> 50 分子验收门槛)
        batch_55 = [
            {
                "Name": f"Synthetic_Alkoxy_Ether_{i}",
                "SMILES": f"{'C' * ((i % 8) + 1)}OCCO{'C' * ((i // 8) + 1)}",
                "Target_Tags": "High_Temperature",
            }
            for i in range(55)
        ]
        res_55 = self.service.stage_candidates(batch_55, use_pubchem=False, batch_label="CAP55")
        self.assertEqual(res_55["total_submitted"], 55)
        self.assertEqual(res_55["counts_by_status"].get("Pending_Identity_Check"), 55)

    def test_t5_07_and_t5_17_network_resume_and_atomic_write_failure_recovery(self) -> None:
        """覆盖 T5-07(外部服务超时可断点恢复) 与 T5-17(模拟中途写入失败原 CSV 零损坏且支持备份恢复)。"""
        flaky_client = _FakePubChemClient(fail_once_queries={"358-63-4"})
        flaky_service = MoleculeWorkbenchService(
            base_dir=self.sandbox_root,
            searcher=PubChemMoleculeSearcher(client=flaky_client),  # type: ignore[arg-type]
        )
        cands = [
            {"Name": "Fluoroethylene carbonate", "CAS": "114435-02-8"},
            {"Name": "Tris(2,2,2-trifluoroethyl) phosphate", "CAS": "358-63-4"},
        ]
        r1 = flaky_service.stage_candidates(cands, use_pubchem=True)
        self.assertEqual(r1["page_status"], "Partial_Success")
        q1 = flaky_service.load_import_queue().set_index("Queue_ID")
        self.assertEqual(q1.at["MQ_0001", "Import_Status"], "Pending_Identity_Check")
        self.assertEqual(q1.at["MQ_0002", "Import_Status"], "Needs_Structure_Fix")

        # 断点重试：仅重试失败的 MQ_0002，MQ_0001 保留且队列总行数仍为 2
        retry_out = flaky_service.retry_unfinished_queue_items()
        self.assertEqual(retry_out["retried_count"], 1)
        self.assertEqual(retry_out["resolved_count"], 1)
        q2 = flaky_service.load_import_queue()
        self.assertEqual(len(q2), 2)
        self.assertEqual(q2.set_index("Queue_ID").at["MQ_0002", "Import_Status"], "Pending_Identity_Check")

        # T5-17：确认后模拟中途写入崩溃 -> 验证原 molecules.csv SHA-256 100% 未变！
        flaky_service.set_queue_review_decision(["MQ_0001"], decision="Identity_Confirmed")
        pre_commit_hashes = snapshot_core_db_hashes(self.sandbox_root / "data")
        with self.assertRaises(RuntimeError):
            flaky_service.commit_confirmed_molecules(simulate_write_failure=True)
        self.assertEqual(snapshot_core_db_hashes(self.sandbox_root / "data"), pre_commit_hashes)

        # 验证备份与恢复闭环
        bdir = create_db_backup(self.sandbox_root / "data", label="recovery_test")
        flaky_service.commit_confirmed_molecules(simulate_write_failure=False)
        self.assertNotEqual(
            snapshot_core_db_hashes(self.sandbox_root / "data")["molecules.csv"],
            pre_commit_hashes["molecules.csv"],
        )
        restore_db_backup(bdir, self.sandbox_root / "data")
        self.assertEqual(snapshot_core_db_hashes(self.sandbox_root / "data"), pre_commit_hashes)


if __name__ == "__main__":
    unittest.main()
