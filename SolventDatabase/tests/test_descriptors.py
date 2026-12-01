"""测试 RDKit_Crippen_LogP 描述符命名与有机磷/有机硫细分官能团边界识别。"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from modules.descriptor_calculator import calculate_descriptors  # noqa: E402
from modules.functional_group import (  # noqa: E402
    identify_functional_groups,
    verify_rule_examples,
)


class TestDescriptorsAndFunctionalGroups(unittest.TestCase):
    def test_rdkit_crippen_logp_explicit_naming_and_tmp_check(self) -> None:
        """验证描述符明确命名为 RDKit_Crippen_LogP（移除易混淆的裸 LogP 键），并核对 TMP 计算值。"""
        tmp = calculate_descriptors("COP(=O)(OC)OC")
        self.assertTrue(tmp["is_valid"])
        self.assertNotIn("LogP", tmp)
        self.assertIn("RDKit_Crippen_LogP", tmp)
        self.assertEqual(tmp["Formula"], "C3H9O4P")
        self.assertAlmostEqual(tmp["Molecular_Weight"], 140.075, places=2)
        self.assertAlmostEqual(tmp["TPSA"], 44.76, places=2)
        self.assertEqual(tmp["HBD"], 0)
        self.assertEqual(tmp["HBA"], 4)

    def test_all_yaml_rule_examples(self) -> None:
        """验证 functional_groups.yaml 全部 12 条规则的正例与反例零冲突。"""
        issues = verify_rule_examples()
        self.assertEqual(issues, [], f"规则表正反例核验失败: {issues}")

    def test_boundary_ester_vs_ether_vs_carbonate(self) -> None:
        ea = identify_functional_groups("CCOC(=O)C")
        self.assertEqual(ea["matched_rule_ids"], ["FG_002"])

        dmc = identify_functional_groups("COC(=O)OC")
        self.assertEqual(dmc["matched_rule_ids"], ["FG_001"])

        dme = identify_functional_groups("COCCOC")
        self.assertEqual(dme["matched_rule_ids"], ["FG_003"])

    def test_organophosphorus_four_way_boundary(self) -> None:
        """严格区分：磷酸酯 (FG_004)、膦酸酯 (FG_005)、亚磷酸酯 (FG_011)、次膦酸酯 (FG_012)。"""
        phosphate = identify_functional_groups("COP(=O)(OC)OC")       # 磷酸三甲酯
        phosphonate = identify_functional_groups("CCOP(=O)(CC)OCC")   # 乙基膦酸二乙酯
        phosphite = identify_functional_groups("COP(OC)OC")           # 亚磷酸三甲酯
        phosphinate = identify_functional_groups("CCOP(=O)(C)C")      # 二甲基次膦酸乙酯

        self.assertEqual(phosphate["matched_rule_ids"], ["FG_004"])
        self.assertEqual(phosphonate["matched_rule_ids"], ["FG_005"])
        self.assertEqual(phosphite["matched_rule_ids"], ["FG_011"])
        self.assertEqual(phosphinate["matched_rule_ids"], ["FG_012"])


if __name__ == "__main__":
    unittest.main()
