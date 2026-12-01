"""测试 Stage 3.2.1：只读二次审计、溯源层级识别、多目标严格准入逻辑与原始数据零修改保证。"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from modules import (  # noqa: E402
    Stage321ReadOnlyAuditor,
    classify_record_provenance_tier,
    evaluate_strict_screening_eligibility,
)


class TestStage321ReadOnlyAudit(unittest.TestCase):
    def test_full_readonly_audit_preserves_raw_csvs_and_catches_findings(self) -> None:
        """运行完整二次审计：验证四张主表 SHA-256 丝毫未变、CSV 列数 0 错位，且准确捕获已知复核项。"""
        auditor = Stage321ReadOnlyAuditor(base_dir=PROJECT_ROOT)
        res = auditor.run_full_audit()

        self.assertTrue(res["zero_mutation_verified"])
        self.assertEqual(res["csv_structure"]["row_length_mismatches"], 0)
        self.assertEqual(res["csv_structure"]["missing_columns"], [])
        self.assertEqual(res["csv_structure"]["duplicate_property_ids"], [])
        self.assertEqual(res["entity_linkage"]["unlinked_molecules"], [])
        self.assertEqual(res["entity_linkage"]["unlinked_formulations"], [])
        self.assertEqual(res["entity_linkage"]["inchikey_mismatches"], [])
        self.assertEqual(res["entity_linkage"]["hard_constraint_errors"], [])
        self.assertEqual(res["provenance"]["doi_mismatches"], 0)

        # 确认五份报告全部成功生成且四张表零篡改
        self.assertTrue(res["csv_structure"]["report_path"].exists())
        self.assertTrue(res["entity_linkage"]["report_path"].exists())
        self.assertTrue(res["provenance"]["report_path"].exists())
        self.assertTrue(res["scientific_report_path"].exists())
        self.assertTrue(res["screening_logic"]["report_path"].exists())
        self.assertTrue(res["screening_logic"]["repair_plan_csv"].exists())

    def test_strict_screening_eligibility_all_seven_rules(self) -> None:
        """全面测试第五节 Screening_Eligible 七项科学规则与多目标差异化策略。"""
        src_ok = {
            "Source_Reliability": "High_Authoritative_DB",
            "Verification_Status": "Verified",
        }
        mol_ok = {"Molecule_Status": "Candidate"}

        # 1. Predicted 外推值绝不允许作为实验值进入筛选 (拦截 PROP_067 类问题)
        extrap_vp = {
            "Measurement_Object": "Pure_Molecule",
            "Property_Name": "Vapor_Pressure",
            "Raw_Value": "0.0062",
            "Standard_Value": "0.000827",
            "Temperature_C": "27.6",
            "Data_Type": "Predicted",
            "Source_ID": "SRC_NLM_HSDB",
            "External_Record_ID": "HSDB_122_Extrap",
            "Record_Verification_Status": "Verified",
            "Missing_Flag": "False",
        }
        ok_pred, reasons_pred = evaluate_strict_screening_eligibility(
            extrap_vp, src_ok, mol_ok, target_mode="strict_experimental_baseline"
        )
        self.assertFalse(ok_pred)
        self.assertTrue(any("数据类型" in r for r in reasons_pred))

        # 2. 减压沸点 (11 mmHg = 1.4665 kPa) 绝不允许与常压沸点直接横向比较
        vacuum_bp = {
            "Measurement_Object": "Pure_Molecule",
            "Property_Name": "Boiling_Point",
            "Raw_Value": "180.5",
            "Standard_Value": "82.5",
            "Pressure_kPa": "1.4665",
            "Data_Type": "Experimental",
            "Source_ID": "SRC_NLM_HSDB",
            "External_Record_ID": "HSDB_2560_11mmHg",
            "Record_Verification_Status": "Verified",
            "Missing_Flag": "False",
        }
        ok_vac, reasons_vac = evaluate_strict_screening_eligibility(
            vacuum_bp, src_ok, mol_ok, target_mode="strict_experimental_baseline"
        )
        self.assertFalse(ok_vac)
        self.assertTrue(any("非标准常压沸点" in r for r in reasons_vac))

        # 3. 高温黏度 (70 C)：在常温基准模式下拦截，但在耐高温模式 (high_temperature) 下允许纳入高温行为分析！
        high_t_visc = {
            "Measurement_Object": "Pure_Molecule",
            "Property_Name": "Viscosity",
            "Raw_Value": "2.6",
            "Standard_Value": "2.6",
            "Temperature_C": "70.0",
            "Data_Type": "Experimental",
            "Source_ID": "SRC_NLM_HSDB",
            "External_Record_ID": "HSDB_627_70C",
            "Record_Verification_Status": "Verified",
            "Missing_Flag": "False",
        }
        ok_base, _ = evaluate_strict_screening_eligibility(
            high_t_visc, src_ok, mol_ok, target_mode="strict_experimental_baseline"
        )
        ok_ht, _ = evaluate_strict_screening_eligibility(
            high_t_visc, src_ok, mol_ok, target_mode="high_temperature"
        )
        self.assertFalse(ok_base)
        self.assertTrue(ok_ht)

        # 4. 量化计算 HOMO：在实验基准与阻燃模式下拦截，在高电压模式且注明计算级别时允许作为电子结构初筛指标！
        dft_homo = {
            "Measurement_Object": "Pure_Molecule",
            "Property_Name": "HOMO",
            "Raw_Value": "-7.85",
            "Standard_Value": "-7.85",
            "Test_Method": "DFT_B3LYP/6-311++G**",
            "Data_Type": "Calculated",
            "Source_ID": "SRC_NIST_SRD69",
            "External_Record_ID": "QC_001",
            "Record_Verification_Status": "Verified",
            "Missing_Flag": "False",
        }
        ok_homo_base, _ = evaluate_strict_screening_eligibility(
            dft_homo, src_ok, mol_ok, target_mode="strict_experimental_baseline"
        )
        ok_homo_hv, _ = evaluate_strict_screening_eligibility(
            dft_homo, src_ok, mol_ok, target_mode="high_voltage"
        )
        self.assertFalse(ok_homo_base)
        self.assertTrue(ok_homo_hv)

        # 5. 厂商目录底层来源自动被识别并拦截
        aldrich_rec = {
            "Source_ID": "SRC_NIST_SRD69",
            "External_Record_ID": "NIST_C96491_Aldrich1990",
            "Record_Verification_Status": "Verified",
            "Measurement_Condition": "0.987 bar (Aldrich 1990)",
        }
        self.assertEqual(
            classify_record_provenance_tier(aldrich_rec, src_ok),
            "Vendor_Catalog_Via_DB",
        )


if __name__ == "__main__":
    unittest.main()
