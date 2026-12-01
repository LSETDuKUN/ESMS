"""测试 Stage 3.2：多物理量单位转换、来源核验准入门禁、幂等防重与多源数据不覆盖/不求平均。"""

from __future__ import annotations

import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from modules import (  # noqa: E402
    PILOT_MOLECULE_IDS,
    PropertyCollectionManager,
    SolventDatabaseManager,
    evaluate_screening_eligibility,
    read_csv_safe,
    standardize_property_unit,
    write_csv_safe,
)


class TestStage32PropertyCollection(unittest.TestCase):
    def test_comprehensive_unit_conversions(self) -> None:
        """覆盖温度(K/F->C)、压力(mmHg/Pa/atm/bar/hPa->kPa)、黏度(cP/Pa*s/P->mPa*s)与燃烧热(kcal/mol, MJ/kg->kJ/mol)。"""
        # 温度
        v_k, u_k, _ = standardize_property_unit("Boiling_Point", "363.5", "K")
        self.assertAlmostEqual(v_k, 90.35, places=2)  # type: ignore[arg-type]
        self.assertEqual(u_k, "C")

        v_f, u_f, _ = standardize_property_unit("Flash_Point", "221.0", "F")
        self.assertAlmostEqual(v_f, 105.0, places=2)  # type: ignore[arg-type]
        self.assertEqual(u_f, "C")

        # 压力
        vp_mmhg, u_p1, _ = standardize_property_unit("Vapor_Pressure", "55.364", "mmHg")
        self.assertAlmostEqual(vp_mmhg, 7.3813, places=3)  # type: ignore[arg-type]
        self.assertEqual(u_p1, "kPa")

        vp_pa, _, _ = standardize_property_unit("Vapor_Pressure", "20.0", "Pa")
        self.assertAlmostEqual(vp_pa, 0.02, places=4)  # type: ignore[arg-type]

        vp_hpa, _, _ = standardize_property_unit("Vapor_Pressure", "10.0", "hPa")
        self.assertAlmostEqual(vp_hpa, 1.0, places=4)  # type: ignore[arg-type]

        # 动力黏度（且拒绝运动黏度 cSt 直接混入）
        vis_cp, u_vis, _ = standardize_property_unit("Viscosity", "10.34", "cP")
        self.assertAlmostEqual(vis_cp, 10.34, places=2)  # type: ignore[arg-type]
        self.assertEqual(u_vis, "mPa*s")

        vis_pas, _, _ = standardize_property_unit("Viscosity", "0.0019", "Pa*s")
        self.assertAlmostEqual(vis_pas, 1.9, places=3)  # type: ignore[arg-type]

        with self.assertRaises(ValueError):
            standardize_property_unit("Viscosity", "1.46", "cSt")

        # 燃烧热（支持别名 Heat_of_Combustion，支持负号幅值统一与结合分子量的 MJ/kg -> kJ/mol）
        hc_kj, u_hc, _ = standardize_property_unit("Heat_Of_Combustion", "-2623.6", "kJ/mol")
        self.assertAlmostEqual(hc_kj, 2623.6, places=2)  # type: ignore[arg-type]
        self.assertEqual(u_hc, "kJ/mol")

        hc_mj, _, _ = standardize_property_unit(
            "Heat_of_Combustion", "-27.97", "MJ/kg", molecular_weight=90.122
        )
        self.assertAlmostEqual(hc_mj, 2520.71, places=1)  # type: ignore[arg-type]

    def test_screening_eligibility_gates_block_unverified_mock_and_excluded(self) -> None:
        """验收标准 4, 5, 6：未核验、Mock 来源、缺失值与 Excluded 分子一律禁止进入正式筛选。"""
        self.assertTrue(
            evaluate_screening_eligibility(
                is_missing=False,
                record_verification_status="Verified",
                source_reliability="High_Authoritative_DB",
                source_verification_status="Verified",
                molecule_status="Candidate",
            )
        )
        # Pending_Verification 被拦截
        self.assertFalse(
            evaluate_screening_eligibility(
                is_missing=False,
                record_verification_status="Pending_Verification",
                source_reliability="High_Authoritative_DB",
                source_verification_status="Verified",
                molecule_status="Candidate",
            )
        )
        # Mock 来源被拦截
        self.assertFalse(
            evaluate_screening_eligibility(
                is_missing=False,
                record_verification_status="Verified",
                source_reliability="Mock_Test_Only",
                source_verification_status="Mock_Demo_Exclude_From_Screening",
                molecule_status="Candidate",
            )
        )
        # Excluded 教学分子被拦截
        self.assertFalse(
            evaluate_screening_eligibility(
                is_missing=False,
                record_verification_status="Verified",
                source_reliability="High_Authoritative_DB",
                source_verification_status="Verified",
                molecule_status="Excluded",
            )
        )

    def test_live_pilot_properties_audit_and_multisource_preservation(self) -> None:
        """验证真实导入后的 9 个试点分子数据满足全部 8 项验收标准。"""
        mgr = SolventDatabaseManager(base_dir=PROJECT_ROOT)
        collector = PropertyCollectionManager(db_manager=mgr)
        audit = collector.generate_audit_and_coverage_reports()

        self.assertTrue(audit["all_gates_passed"])
        self.assertEqual(audit["mock_or_unverified_leaked"], 0)
        self.assertGreaterEqual(audit["eligible_pure_experimental_count"], 40)
        self.assertGreaterEqual(audit["p0_coverage_pct"], 90.0)

        # 检查正式准入纯物质实验表：零 Mock、零 Pending、零配方泄露、零缺失值
        elig_df = read_csv_safe(audit["output_files"]["eligible_pure_exp"])
        self.assertTrue((elig_df["Measurement_Object"] == "Pure_Molecule").all())
        self.assertTrue((elig_df["Data_Type"] == "Experimental").all())
        self.assertTrue(
            elig_df["Record_Verification_Status"]
            .isin(["Verified_Primary", "Verified_DB_Record", "Verified"])
            .all()
        )
        self.assertTrue((elig_df["Raw_Value"] != "").all())
        self.assertTrue((elig_df["Standard_Value"] != "").all())
        self.assertTrue((elig_df["Source_ID"] != "").all())

        # 检查同一分子同一性质的多条文献记录均被独立保留，未覆盖或求平均（如 MOL_0011 闪点 143 C 开杯 vs 160 C 闭杯；ADN 开闭杯在总表中完整保留）
        ec_fp = elig_df[
            (elig_df["Molecule_ID"] == "MOL_0011") & (elig_df["Property_Name"] == "Flash_Point")
        ]
        self.assertEqual(len(ec_fp), 2)

        # 检查覆盖率矩阵包含全部 9 个试点分子，且缺失项坦诚保留为 Missing（如 DEEP 熔点）
        cov_df = read_csv_safe(audit["output_files"]["coverage_matrix"])
        self.assertEqual(cov_df["Molecule_ID"].tolist(), PILOT_MOLECULE_IDS)
        deep_mp = cov_df[cov_df["Molecule_ID"] == "MOL_0006"].iloc[0]["Melting_Point"]
        self.assertEqual(deep_mp, "Missing")

    def test_idempotent_batch_reimport_does_not_duplicate(self) -> None:
        """在沙盒副本中重复运行同一批物性导入应 100% 幂等跳过，不会产生重复行。"""
        tmp_dir = Path(tempfile.mkdtemp())
        try:
            for sub in ("data", "config", "exports"):
                (tmp_dir / sub).mkdir()
            for fn in ("molecules.csv", "sources.csv", "formulations.csv", "properties.csv", "stage3_2_pilot_properties.csv"):
                shutil.copy(PROJECT_ROOT / "data" / fn, tmp_dir / "data" / fn)
            for cfg in ("functional_groups.yaml", "descriptors.yaml", "properties.yaml"):
                shutil.copy(PROJECT_ROOT / "config" / cfg, tmp_dir / "config" / cfg)

            mgr = SolventDatabaseManager(base_dir=tmp_dir)
            collector = PropertyCollectionManager(db_manager=mgr)
            re_res = collector.import_property_batch(
                tmp_dir / "data" / "stage3_2_pilot_properties.csv", commit_to_db=True
            )
            self.assertEqual(re_res["added_count"], 0)
            self.assertGreater(re_res["skipped_duplicate_count"], 40)
            write_csv_safe(pd.DataFrame(), tmp_dir / "exports" / "_touch.csv")
        finally:
            shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
