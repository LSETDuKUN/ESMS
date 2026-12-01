"""测试 Stage 3.2.2：受控有限修复、原始测量值零篡改、四维证据质量及三级动态准入边界测试。"""

from __future__ import annotations

import sys
import shutil
import tempfile
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from modules import (  # noqa: E402
    PILOT_MOLECULE_IDS,
    AdmissionTaskSpec,
    ScreeningAdmissionEngine,
    SolventDatabaseManager,
    read_csv_safe,
)
from modules.stage3_2_2_repair import Stage322ControlledRepairRunner


class TestStage322RepairAndThreeLevelAdmission(unittest.TestCase):
    def setUp(self) -> None:
        self.mgr = SolventDatabaseManager(base_dir=PROJECT_ROOT)
        self.mols_df = self.mgr.load_molecules_db()
        self.sources_df = self.mgr.load_sources()
        self.props_df, self.issues = self.mgr.validate_and_link_properties()
        self.backup_props_df = read_csv_safe(
            PROJECT_ROOT / "data" / "backups" / "pre_stage3_2_2" / "properties.csv"
        )
        self.engine = ScreeningAdmissionEngine()

    def test_backup_exists_and_raw_measurement_values_100pct_untouched(self) -> None:
        """验证修改前已备份，且全部 89 条记录的原始数值、单位、标准值、数据类型、来源零改动、零增删。"""
        self.assertEqual(self.issues, [])
        self.assertEqual(len(self.props_df), 89)
        self.assertEqual(len(self.backup_props_df), 89)

        for col in (
            "Property_ID",
            "Property_Name",
            "Raw_Value",
            "Raw_Unit",
            "Standard_Value",
            "Standard_Unit",
            "Data_Type",
            "Source_ID",
        ):
            self.assertEqual(
                self.props_df[col].astype(str).tolist(),
                self.backup_props_df[col].astype(str).tolist(),
                f"列 {col} 发生未经授权的改动！",
            )

        # 确保未将未经证实的杂质猜想作为事实写入数据库备注
        all_notes = " ".join(self.props_df["Validation_Note"].tolist())
        self.assertNotIn("光气", all_notes)
        self.assertNotIn("单腈杂质", all_notes)

    def test_invalid_numbers_and_units_cannot_pass_thresholds(self) -> None:
        row = self.props_df.set_index("Property_ID").loc["PROP_066"].to_dict()
        task = AdmissionTaskSpec("Vapor_Pressure", target_temperature_c=0,
                                 target_pressure_kpa=100, max_performance_value=1)
        row.update(Standard_Value=0, Temperature_C=0, Pressure_kPa=100)
        self.assertTrue(self.engine.evaluate_record(row, task)["performance_qualified"])
        for field, code in (
            ("Standard_Value", "L1_NON_NUMERIC_VALUE"),
            ("Temperature_C", "L3_TEMPERATURE_INVALID"),
            ("Pressure_kPa", "L3_PRESSURE_INVALID"),
            ("Standard_Unit", "L1_STANDARD_UNIT_MISMATCH"),
        ):
            values = ("Pa", "") if field == "Standard_Unit" else ("NaN", "inf", "-inf", "unknown")
            for value in values:
                with self.subTest(field=field, value=value):
                    result = self.engine.evaluate_record(row | {field: value}, task)
                    self.assertFalse(result["admitted"])
                    self.assertEqual(result["rejection_code"], code)

    def test_repair_rerun_preserves_later_edits_and_additions(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for folder in ("config", "data"):
                shutil.copytree(PROJECT_ROOT / folder, root / folder)
            runner = Stage322ControlledRepairRunner(SolventDatabaseManager(root))
            path = runner.live_prop_path
            shutil.copyfile(runner.backup_prop_path, path)
            runner.execute_repair()
            repaired = path.read_bytes()
            runner.execute_repair()
            self.assertEqual(path.read_bytes(), repaired)
            for changed in (repaired.replace(b"PROP_015", b"EDIT_015", 1),
                            repaired + repaired.splitlines(keepends=True)[1]):
                path.write_bytes(changed)
                with self.assertRaisesRegex(RuntimeError, "properties.csv"):
                    runner.execute_repair()
                self.assertEqual(path.read_bytes(), changed)

    def test_all_eleven_specific_data_repairs(self) -> None:
        """逐条验证第 1 节批准的全部具体修复项。"""
        by_id = {str(r["Property_ID"]): r.to_dict() for _, r in self.props_df.iterrows()}

        # 1. PROP_067: 排除出纯实验通道 (Screening_Eligible=False)，但允许独立展示预测数据
        p67 = by_id["PROP_067"]
        self.assertEqual(str(p67["Screening_Eligible"]).lower(), "false")
        self.assertEqual(p67["Quality_Flag"], "Extrapolated_Value")
        res_exp = self.engine.evaluate_record(
            p67, AdmissionTaskSpec("Vapor_Pressure", allowed_data_types={"Experimental"})
        )
        res_pred = self.engine.evaluate_record(
            p67,
            AdmissionTaskSpec(
                "Vapor_Pressure",
                allowed_data_types={"Predicted"},
                target_temperature_c=25.0,
                temperature_tolerance_c=5.0,
            ),
        )
        self.assertFalse(res_exp["admitted"])
        self.assertEqual(res_exp["rejection_code"], "L1_DATA_TYPE_NOT_ALLOWED")
        self.assertTrue(res_pred["admitted"])

        # 2. PROP_034: 减压沸点不参与常压沸点比较，但指定 1.47 kPa 减压任务时可动态匹配
        p34 = by_id["PROP_034"]
        self.assertEqual(p34["Quality_Flag"], "Reduced_Pressure_Measurement")
        res_atm = self.engine.evaluate_record(
            p34, AdmissionTaskSpec("Boiling_Point", target_pressure_kpa=101.325)
        )
        res_vac = self.engine.evaluate_record(
            p34, AdmissionTaskSpec("Boiling_Point", target_pressure_kpa=1.4665, pressure_tolerance_kpa=0.5)
        )
        self.assertFalse(res_atm["admitted"])
        self.assertEqual(res_atm["rejection_code"], "L3_PRESSURE_MISMATCH")
        self.assertTrue(res_vac["admitted"])

        # 3. PROP_053: 未注明杯型闪点不参与要求明确方法的严格闪点排序
        p53 = by_id["PROP_053"]
        self.assertEqual(p53["Quality_Flag"], "Unspecified_Cup_Method")
        res_strict_fp = self.engine.evaluate_record(
            p53, AdmissionTaskSpec("Flash_Point", require_explicit_method=True)
        )
        self.assertFalse(res_strict_fp["admitted"])
        self.assertEqual(res_strict_fp["rejection_code"], "L3_METHOD_UNSPECIFIED")

        # 4. PROP_066 (118 C VP) & PROP_087 (70 C Visc): 严格按具体目标温度动态判断，而非凭标签直接放行
        p66 = by_id["PROP_066"]
        p87 = by_id["PROP_087"]
        self.assertFalse(
            self.engine.evaluate_record(
                p66, AdmissionTaskSpec("Vapor_Pressure", target_temperature_c=25.0)
            )["admitted"]
        )
        self.assertTrue(
            self.engine.evaluate_record(
                p66, AdmissionTaskSpec("Vapor_Pressure", target_temperature_c=118.0, temperature_tolerance_c=5.0)
            )["admitted"]
        )
        self.assertFalse(
            self.engine.evaluate_record(
                p87, AdmissionTaskSpec("Viscosity", target_temperature_c=25.0)
            )["admitted"]
        )
        self.assertTrue(
            self.engine.evaluate_record(
                p87, AdmissionTaskSpec("Viscosity", target_temperature_c=70.0, temperature_tolerance_c=5.0)
            )["admitted"]
        )

        # 5. PROP_037: 调整溯源等级为 Vendor_Catalog，不直接否定其数值
        p37 = by_id["PROP_037"]
        self.assertEqual(p37["Provenance_Tier"], "Vendor_Catalog")
        self.assertEqual(str(p37["Standard_Value"]), "243.55")
        res_c = self.engine.evaluate_record(
            p37, AdmissionTaskSpec("Boiling_Point", min_evidence_grade="Grade_C_Verified_Secondary_DB")
        )
        res_d = self.engine.evaluate_record(
            p37, AdmissionTaskSpec("Boiling_Point", min_evidence_grade="Grade_D_Catalog_Or_Qualitative")
        )
        self.assertFalse(res_c["admitted"])
        self.assertEqual(res_c["rejection_code"], "L2_VENDOR_CATALOG_INSUFFICIENT")
        self.assertTrue(res_d["admitted"])

        # 6. PROP_044: 定性热分解区间不作为标准 DSC/TGA 起始分解温度
        p44 = by_id["PROP_044"]
        self.assertEqual(p44["Quality_Flag"], "Qualitative_Interval_Onset")
        res_td = self.engine.evaluate_record(p44, AdmissionTaskSpec("Decomposition_Temperature"))
        self.assertFalse(res_td["admitted"])
        self.assertEqual(res_td["rejection_code"], "L2_QUALITATIVE_THERMAL_INTERVAL")

        # 7. PROP_015 & PROP_016: 保留双记录并标记数据冲突
        self.assertEqual(by_id["PROP_015"]["Quality_Flag"], "Data_Conflict_Unresolved")
        self.assertEqual(by_id["PROP_016"]["Quality_Flag"], "Data_Conflict_Unresolved")

        # 8. PROP_088: 保持 Pending_Verification 且原始数值 -40.4 MJ/kg 未被推算值覆盖
        self.assertEqual(by_id["PROP_088"]["Record_Verification_Status"], "Pending_Verification")
        self.assertEqual(str(by_id["PROP_088"]["Raw_Value"]), "-40.4")

        # 9. PROP_084 & PROP_085 (ADN 开闭杯闪点): 标记科学冲突警告，严格排序下暂缓准入
        for pid in ("PROP_084", "PROP_085"):
            self.assertEqual(by_id[pid]["Quality_Flag"], "Method_Inversion_Conflict")
            res_adn = self.engine.evaluate_record(
                by_id[pid], AdmissionTaskSpec("Flash_Point", strict_ranking=True)
            )
            self.assertFalse(res_adn["admitted"])
            self.assertEqual(res_adn["rejection_code"], "L2_METHOD_INVERSION_CONFLICT_HOLD")

        # 10. PROP_012: 配方记录不再绑定单分子主键，防止按单分子误聚合，同时经配方表保留身份追溯
        p12 = by_id["PROP_012"]
        self.assertEqual(p12["Molecule_ID"], "")
        self.assertEqual(p12["InChIKey"], "")
        self.assertEqual(p12["Formulation_ID"], "FORM_TEST_01")
        self.assertEqual(p12["Molecule_Name_Input"], "2,2,2-Trifluoroethanol")
        # 经由 formulations.csv 依然能在分子详情查询中关联显示配方记录
        tfe_detail = self.mgr.get_molecule_properties_detail("RHQDFWAXVIIEBN-UHFFFAOYSA-N")
        self.assertIn("PROP_012", tfe_detail["Property_ID"].tolist())

    def test_five_outcome_categories_distinctly_separated(self) -> None:
        """验证分子级准入严格区分：ADMITTED、PERFORMANCE_DISQUALIFIED、CONDITION_MISMATCH、INSUFFICIENT_EVIDENCE、MISSING_DATA。"""
        pilot_mols = self.mols_df[self.mols_df["Molecule_ID"].isin(PILOT_MOLECULE_IDS)]

        # 设定任务：闭杯闪点 >= 60 C（严格排序）
        # - TMP (150 C CC), Diglyme (67.22 / 51 C -> 67.22 >= 60), EC (160 C CC) -> ADMITTED
        # - DMC (14 C CC), DME (-2 C CC) -> 证据有效且条件完全匹配，但低于 60 C -> PERFORMANCE_DISQUALIFIED
        # - DEEP (仅有 Open_Cup), TEP (仅有 Open_Cup), Sulfolane (仅有 Open_Cup) -> CONDITION_MISMATCH
        # - ADN (开闭杯倒挂冲突冻结) -> INSUFFICIENT_EVIDENCE
        task_fp = AdmissionTaskSpec(
            property_name="Flash_Point",
            required_test_methods={"Closed_Cup"},
            strict_ranking=True,
            min_performance_value=60.0,
        )
        eval_fp = self.engine.evaluate_molecules_for_task(
            pilot_mols, self.props_df, self.sources_df, task_fp
        )
        cat_by_id = dict(zip(eval_fp["Molecule_ID"], eval_fp["Outcome_Category"]))

        self.assertEqual(cat_by_id["MOL_0011"], "ADMITTED")                  # EC 160 C CC
        self.assertEqual(cat_by_id["MOL_0003"], "PERFORMANCE_DISQUALIFIED")  # DMC 14 C CC < 60 C
        self.assertEqual(cat_by_id["MOL_0004"], "PERFORMANCE_DISQUALIFIED")  # DME -2 C CC < 60 C
        self.assertEqual(cat_by_id["MOL_0006"], "CONDITION_MISMATCH")        # DEEP only has Open_Cup
        self.assertEqual(cat_by_id["MOL_0014"], "CONDITION_MISMATCH")        # TEP only has Open_Cup
        self.assertEqual(cat_by_id["MOL_0017"], "INSUFFICIENT_EVIDENCE")     # ADN Method_Inversion_Conflict

        # 验证 MISSING_DATA（如 DMC 无热分解温度记录 -> MISSING_DATA，而 EC 仅有定性分解区间 -> INSUFFICIENT_EVIDENCE）
        task_td = AdmissionTaskSpec(property_name="Decomposition_Temperature")
        eval_td = self.engine.evaluate_molecules_for_task(
            pilot_mols, self.props_df, self.sources_df, task_td
        )
        td_by_id = dict(zip(eval_td["Molecule_ID"], eval_td["Outcome_Category"]))
        self.assertEqual(td_by_id["MOL_0003"], "MISSING_DATA")
        self.assertEqual(td_by_id["MOL_0011"], "INSUFFICIENT_EVIDENCE")


if __name__ == "__main__":
    unittest.main()
