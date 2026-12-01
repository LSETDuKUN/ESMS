"""测试 Stage 3.1 数据库结构升级：Measurement_Object 门禁、统一物性字典、配方表关联与候选状态管理。"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from modules.data_validator import validate_record  # noqa: E402
from modules.database import SolventDatabaseManager  # noqa: E402


class TestStage31SchemaUpgrade(unittest.TestCase):
    def setUp(self) -> None:
        self.manager = SolventDatabaseManager(base_dir=PROJECT_ROOT)

    def test_four_tables_load_and_validate_cleanly(self) -> None:
        """验证升级后的 molecules / formulations / properties / sources 四表全部合法且无外键错误。"""
        mols = self.manager.load_molecules_db()
        forms = self.manager.load_formulations()
        sources = self.manager.load_sources()
        props, prop_issues = self.manager.validate_and_link_properties()

        self.assertGreaterEqual(len(mols), 17)
        self.assertGreaterEqual(len(forms), 2)
        self.assertGreaterEqual(len(sources), 7)
        self.assertEqual(prop_issues, [])
        self.assertGreaterEqual(len(props), 12)

        # 验证乙醇被正确标记为 Excluded，EC 标记为 Reference
        eth_status = mols[mols["Name"] == "Ethanol"].iloc[0]["Molecule_Status"]
        ec_status = mols[mols["Name"] == "Ethylene carbonate"].iloc[0]["Molecule_Status"]
        self.assertEqual(eth_status, "Excluded")
        self.assertEqual(ec_status, "Reference")

        # 验证 PROP_012 已关联至 FORM_TEST_01 且标记为 Electrolyte_Formulation
        p12 = props[props["Property_ID"] == "PROP_012"].iloc[0]
        self.assertEqual(p12["Measurement_Object"], "Electrolyte_Formulation")
        self.assertEqual(p12["Formulation_ID"], "FORM_TEST_01")

    def test_pure_molecule_vs_formulation_guardrails(self) -> None:
        """核心科学门禁：严禁将含锂盐或配方条件归因于 Pure_Molecule，严禁纯物质拥有离子电导率。"""
        # 1. 在 Pure_Molecule 下出现 1M salt 条件 -> 必须拒绝
        conflict_cond = validate_record(
            {
                "Property_Name": "Oxidation_Stability",
                "Measurement_Object": "Pure_Molecule",
                "Raw_Value": "4.8",
                "Raw_Unit": "V",
                "Measurement_Condition": "Pt vs Li/Li+ (1M LiFSI)",
                "Data_Type": "Experimental",
                "Source_ID": "SRC_001",
            }
        )
        self.assertFalse(conflict_cond["is_valid"])
        self.assertTrue(any("科学归因冲突" in e for e in conflict_cond["errors"]))

        # 2. 将 Ionic_Conductivity 赋予 Pure_Molecule -> 必须拒绝
        bad_cond_obj = validate_record(
            {
                "Property_Name": "Ionic_Conductivity",
                "Measurement_Object": "Pure_Molecule",
                "Raw_Value": "8.5",
                "Raw_Unit": "mS/cm",
                "Data_Type": "Experimental",
                "Source_ID": "SRC_001",
            }
        )
        self.assertFalse(bad_cond_obj["is_valid"])

        # 3. Electrolyte_Formulation 未填 Formulation_ID -> 必须拒绝
        missing_form_id = validate_record(
            {
                "Property_Name": "Ionic_Conductivity",
                "Measurement_Object": "Electrolyte_Formulation",
                "Formulation_ID": "",
                "Raw_Value": "8.5",
                "Raw_Unit": "mS/cm",
                "Data_Type": "Experimental",
                "Source_ID": "SRC_001",
            }
        )
        self.assertFalse(missing_form_id["is_valid"])

        # 4. 正确填写的配方电导率（含 S/cm -> mS/cm 换算与误差） -> 必须通过
        valid_form_prop = validate_record(
            {
                "Property_Name": "Ionic_Conductivity",
                "Measurement_Object": "Electrolyte_Formulation",
                "Formulation_ID": "FORM_REF_01",
                "Raw_Value": "0.0092",
                "Raw_Unit": "S/cm",
                "Uncertainty": "0.2",
                "Uncertainty_Type": "SD",
                "Replicate_Count": "3",
                "Temperature_C": "25.0",
                "Salt_Type": "LiPF6",
                "Salt_Concentration": "1.0 M",
                "Data_Type": "Experimental",
                "Source_ID": "SRC_001",
            },
            valid_formulation_ids={"FORM_REF_01"},
        )
        self.assertTrue(valid_form_prop["is_valid"], valid_form_prop["errors"])
        self.assertAlmostEqual(valid_form_prop["standard_value"], 9.2, places=3)
        self.assertEqual(valid_form_prop["standard_unit"], "mS/cm")

    def test_unregistered_property_name_rejected(self) -> None:
        """自由拼写的非标准性质名（如 Bp 替代 Boiling_Point）必须被字典拦截。"""
        res = validate_record(
            {
                "Property_Name": "Bp_Custom_Typo",
                "Measurement_Object": "Pure_Molecule",
                "Raw_Value": "100",
                "Raw_Unit": "C",
                "Data_Type": "Experimental",
                "Source_ID": "SRC_001",
            }
        )
        self.assertFalse(res["is_valid"])
        self.assertTrue(any("未注册的 Property_Name" in e for e in res["errors"]))


if __name__ == "__main__":
    unittest.main()
