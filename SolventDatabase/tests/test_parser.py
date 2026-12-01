"""测试分子结构解析、原始 SMILES 保留及盐/质子化/立体异构/互变异构状态检测。"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from modules.structure_parser import parse_molecule, validate_cas_checksum  # noqa: E402


class TestStructureParser(unittest.TestCase):
    def test_canonicalization_and_raw_smiles_preservation(self) -> None:
        """非规范 SMILES 应标准化且同时保留原始 Raw_SMILES。"""
        r1 = parse_molecule({"Name": "Dimethyl carbonate", "SMILES": "O=C(OC)OC", "CAS": "616-38-6"})
        r2 = parse_molecule({"Name": "Methyl carbonate", "SMILES": "COC(=O)OC", "CAS": "616-38-6"})

        self.assertTrue(r1["is_valid"])
        self.assertTrue(r2["is_valid"])
        self.assertEqual(r1["Raw_SMILES"], "O=C(OC)OC")
        self.assertEqual(r1["Canonical_SMILES"], r2["Canonical_SMILES"])
        self.assertEqual(r1["Formula"], "C3H6O3")
        self.assertEqual(r1["InChIKey"], r2["InChIKey"])
        self.assertTrue(r1["CAS_Valid"])

    def test_salt_charge_stereo_and_tautomer_flags(self) -> None:
        """测试锂盐多组分、带电离子、手性指定/未指定中心以及互变异构体的识别标记。"""
        # 1. 锂盐多组分 (LiFSI)
        lifsi = parse_molecule("[Li+].O=S(=O)(F)[N-]S(=O)(=O)F")
        self.assertTrue(lifsi["is_valid"])
        self.assertIn("MultiComponent_Or_Salt(2_frags)", lifsi["Structure_Flags"])

        # 2. 去质子化带电阴离子 (FSI-)
        fsi_anion = parse_molecule("O=S(=O)(F)[N-]S(=O)(=O)F")
        self.assertIn("NetCharge(-1)", fsi_anion["Structure_Flags"])

        # 3. 立体中心未指定 vs 指定 ((R)-PC vs 未指定 PC)
        pc_unspec = parse_molecule("CC1COC(=O)O1")
        pc_r = parse_molecule("C[C@H]1COC(=O)O1")
        self.assertIn("Stereo_Unspecified(1)", pc_unspec["Structure_Flags"])
        self.assertIn("Stereo_Specified(1)", pc_r["Structure_Flags"])
        # 二者共享前 14 位连接层，但完整 27 位 InChIKey 不同！
        self.assertEqual(pc_unspec["InChIKey_Connectivity"], pc_r["InChIKey_Connectivity"])
        self.assertNotEqual(pc_unspec["InChIKey"], pc_r["InChIKey"])

        # 4. 乙烯醇 vs 乙醛 互变异构体检测
        vinyl_alcohol = parse_molecule("C=CO")
        self.assertIn("Tautomer_Variant", vinyl_alcohol["Structure_Flags"])

    def test_inchi_input_support(self) -> None:
        eth_from_smiles = parse_molecule("CCO")
        eth_from_inchi = parse_molecule(eth_from_smiles["InChI"])
        self.assertTrue(eth_from_inchi["is_valid"])
        self.assertEqual(eth_from_inchi["InChIKey"], eth_from_smiles["InChIKey"])
        self.assertEqual(eth_from_inchi["Formula"], "C2H6O")

    def test_invalid_smiles_graceful_handling(self) -> None:
        bad = parse_molecule({"Name": "BrokenMol", "SMILES": "C1CC("})
        empty = parse_molecule("")
        self.assertFalse(bad["is_valid"])
        self.assertIn("无法解析", bad["error"])
        self.assertFalse(empty["is_valid"])

    def test_cas_checksum_validation(self) -> None:
        self.assertTrue(validate_cas_checksum("64-17-5"))
        self.assertTrue(validate_cas_checksum("512-56-1"))  # Trimethyl phosphate
        self.assertFalse(validate_cas_checksum("64-17-9"))


if __name__ == "__main__":
    unittest.main()
