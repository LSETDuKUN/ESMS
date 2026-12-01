"""Stage 3.2.2：三级动态筛选准入引擎模块 (Three-Level Screening Admission Engine)。

设计边界与原则：
1. 本模块仅负责单性质在特定任务参数下的三级准入判定与分子状态分类，**不实现任何综合评分或候选分子排序算法**。
2. 三级准入架构：
   - Level 1（数据有效性）：检查非缺失、测量对象一致、非 Mock/Test、分子非 Excluded、数据类型匹配 `allowed_data_types`。
   - Level 2（证据质量）：综合 `Record_Verification_Status`（区分原始文献核对 vs 数据库核对）、`Provenance_Tier` 与 `Quality_Flag`，
     评定五档证据等级 (`Grade_A` ~ `Grade_E`)，拦截待核验、厂商目录、定性分解区间及开闭杯反常倒挂冲突。
   - Level 3（目标任务可比性）：严格根据具体任务传入的 `target_temperature_c`、`target_pressure_kpa`、`required_test_methods` 动态判断可比性，
     **绝不凭 `high_temperature` 等静态标签直接放行**！
3. 分子级结果严格区分五种状态（保留同一性质的多条独立可比记录，绝不求平均合并）：
   - `ADMITTED`                 : 准入通过
   - `PERFORMANCE_DISQUALIFIED` : 性能不合格（数据有效、证据达标、条件匹配，但实测值未过单指标硬阈值）
   - `CONDITION_MISMATCH`       : 条件不匹配（有合格证据记录，但温度/压力/测试方法与当前任务不一致）
   - `INSUFFICIENT_EVIDENCE`    : 证据不足（仅有待核验、预测值、厂商目录、定性区间或冲突冻结记录）
   - `MISSING_DATA`             : 缺失数据（无该性质记录或仅存缺失标记）
"""

from __future__ import annotations

from dataclasses import dataclass, field
from math import isfinite
from typing import Any

import pandas as pd

from .data_validator import load_property_dictionary, parse_quality_flags

EVIDENCE_GRADE_RANK: dict[str, int] = {
    "Grade_A_Primary_Literature": 5,
    "Grade_B_Evaluated_Or_Cited_DB": 4,
    "Grade_C_Verified_Secondary_DB": 3,
    "Grade_D_Catalog_Or_Qualitative": 2,
    "Grade_E_Unverified_Or_Invalid": 1,
}


@dataclass(frozen=True)
class AdmissionTaskSpec:
    """单性质筛选准入任务参数定义（所有物理可比条件显式参数化）。"""

    property_name: str
    measurement_object: str = "Pure_Molecule"
    allowed_data_types: set[str] = field(default_factory=lambda: {"Experimental"})
    min_evidence_grade: str = "Grade_C_Verified_Secondary_DB"
    target_temperature_c: float | None = None
    temperature_tolerance_c: float = 5.0
    target_pressure_kpa: float | None = None
    pressure_tolerance_kpa: float = 5.0
    required_test_methods: set[str] | None = None
    require_explicit_method: bool = False
    strict_ranking: bool = True
    block_unresolved_conflicts: bool = False
    min_performance_value: float | None = None
    max_performance_value: float | None = None


def assign_evidence_grade(record: dict[str, Any]) -> str:
    """根据四维证据质量字段独立评定单条记录的证据等级 (`Grade_A` ~ `Grade_E`)。"""
    rec_ver = str(record.get("Record_Verification_Status") or "").strip()
    prov = str(record.get("Provenance_Tier") or "").strip()
    q_flags = set(parse_quality_flags(record.get("Quality_Flag")))

    if rec_ver in {"Pending_Verification", "Test_Sample_Only", "Mock_Excluded", ""}:
        return "Grade_E_Unverified_Or_Invalid"

    if "Qualitative_Interval_Onset" in q_flags or prov == "Vendor_Catalog":
        return "Grade_D_Catalog_Or_Qualitative"

    if rec_ver == "Verified_Primary" and prov == "Primary_Literature":
        return "Grade_A_Primary_Literature"

    if rec_ver in {"Verified_Primary", "Verified_DB_Record", "Verified"}:
        if prov in {"Primary_Literature", "Primary_Cited_In_DB", "Evaluated_DB_Average"}:
            return "Grade_B_Evaluated_Or_Cited_DB"
        if prov in {"Review_Compilation", "Secondary_DB_Record", "Handbook_Via_DB"}:
            return "Grade_C_Verified_Secondary_DB"

    return "Grade_E_Unverified_Or_Invalid"


def _finite_number(value: str) -> float | None:
    try:
        number = float(value)
    except ValueError:
        return None
    return number if isfinite(number) else None


class ScreeningAdmissionEngine:
    """执行单条记录三级准入评估与分子级五态分类。"""

    def __init__(self) -> None:
        self.property_specs = load_property_dictionary()["properties"]

    def evaluate_record(
        self,
        record: dict[str, Any],
        task: AdmissionTaskSpec,
        molecule_status: str = "Candidate",
        source_reliability: str = "",
    ) -> dict[str, Any]:
        """对单条物性记录依次执行 Level 1 -> Level 2 -> Level 3 检查。"""
        prop_id = str(record.get("Property_ID") or "")
        q_flags = set(parse_quality_flags(record.get("Quality_Flag")))
        evidence_grade = assign_evidence_grade(record)

        # =====================================================================
        # Level 1：数据有效性 (Data Validity)
        # =====================================================================
        if molecule_status == "Excluded" and task.measurement_object == "Pure_Molecule":
            return self._reject(
                prop_id, 0, "LEVEL_1_VALIDITY", "L1_MOLECULE_EXCLUDED", evidence_grade,
                "关联分子状态为 Excluded，不进入候选筛选"
            )

        rec_obj = str(record.get("Measurement_Object") or "").strip()
        if rec_obj != task.measurement_object:
            return self._reject(
                prop_id, 0, "LEVEL_1_VALIDITY", "L1_MEASUREMENT_OBJECT_MISMATCH", evidence_grade,
                f"测量对象 ({rec_obj}) 与任务要求 ({task.measurement_object}) 不一致"
            )

        rec_prop = str(record.get("Property_Name") or "").strip()
        if rec_prop != task.property_name:
            return self._reject(
                prop_id, 0, "LEVEL_1_VALIDITY", "L1_PROPERTY_MISMATCH", evidence_grade,
                f"性质名称 ({rec_prop}) 与任务目标 ({task.property_name}) 不一致"
            )

        rec_ver = str(record.get("Record_Verification_Status") or "").strip()
        if rec_ver == "Mock_Excluded" or "mock" in source_reliability.lower():
            return self._reject(
                prop_id, 0, "LEVEL_1_VALIDITY", "L1_MOCK_EXCLUDED", evidence_grade,
                "模拟/演示数据严禁进入正式筛选"
            )
        if rec_ver == "Test_Sample_Only":
            return self._reject(
                prop_id, 0, "LEVEL_1_VALIDITY", "L1_TEST_SAMPLE_EXCLUDED", evidence_grade,
                "早期测试样本数据不进入正式筛选"
            )

        is_missing = str(record.get("Missing_Flag") or "").strip().lower() == "true"
        std_val_str = str(record.get("Standard_Value", "")).strip()
        if is_missing or not std_val_str:
            return self._reject(
                prop_id, 0, "LEVEL_1_VALIDITY", "L1_MISSING_VALUE", evidence_grade,
                "实验数值缺失"
            )

        std_val = _finite_number(std_val_str)
        if std_val is None:
            return self._reject(
                prop_id, 0, "LEVEL_1_VALIDITY", "L1_NON_NUMERIC_VALUE", evidence_grade,
                f"标准值必须为有限数值，收到 {std_val_str!r}"
            )

        expected_unit = self.property_specs.get(rec_prop, {}).get("standard_unit")
        if expected_unit is None or str(record.get("Standard_Unit", "")).strip() != expected_unit:
            return self._reject(
                prop_id, 0, "LEVEL_1_VALIDITY", "L1_STANDARD_UNIT_MISMATCH", evidence_grade,
                f"{rec_prop} 的标准单位应为 {expected_unit!r}，收到 {record.get('Standard_Unit')!r}"
            )

        dtype = str(record.get("Data_Type") or "").strip()
        if dtype not in task.allowed_data_types:
            return self._reject(
                prop_id, 0, "LEVEL_1_VALIDITY", "L1_DATA_TYPE_NOT_ALLOWED", evidence_grade,
                f"数据类型 {dtype!r} 不在任务允许集合 {sorted(task.allowed_data_types)} 内"
            )

        # =====================================================================
        # Level 2：证据质量 (Evidence Quality)
        # =====================================================================
        if rec_ver == "Pending_Verification":
            return self._reject(
                prop_id, 1, "LEVEL_2_EVIDENCE", "L2_PENDING_VERIFICATION", evidence_grade,
                "记录处于 Pending_Verification 待核验状态"
            )

        if "Qualitative_Interval_Onset" in q_flags and task.property_name == "Decomposition_Temperature":
            return self._reject(
                prop_id, 1, "LEVEL_2_EVIDENCE", "L2_QUALITATIVE_THERMAL_INTERVAL", evidence_grade,
                "定性热分解温度区间描述不可作为标准 DSC/TGA 起始分解温度比较"
            )

        if task.strict_ranking and "Method_Inversion_Conflict" in q_flags:
            return self._reject(
                prop_id, 1, "LEVEL_2_EVIDENCE", "L2_METHOD_INVERSION_CONFLICT_HOLD", evidence_grade,
                "存在开闭杯闪点反常倒挂科学冲突警告，暂缓参与严格排序"
            )

        if task.block_unresolved_conflicts and "Data_Conflict_Unresolved" in q_flags:
            return self._reject(
                prop_id, 1, "LEVEL_2_EVIDENCE", "L2_UNRESOLVED_DATA_CONFLICT", evidence_grade,
                "存在跨文献显著数值冲突待核实"
            )

        min_rank = EVIDENCE_GRADE_RANK.get(task.min_evidence_grade, 3)
        cur_rank = EVIDENCE_GRADE_RANK.get(evidence_grade, 1)
        if cur_rank < min_rank:
            code = (
                "L2_VENDOR_CATALOG_INSUFFICIENT"
                if str(record.get("Provenance_Tier")) == "Vendor_Catalog"
                else "L2_EVIDENCE_GRADE_BELOW_THRESHOLD"
            )
            return self._reject(
                prop_id, 1, "LEVEL_2_EVIDENCE", code, evidence_grade,
                f"证据等级 ({evidence_grade}) 低于任务要求门槛 ({task.min_evidence_grade})"
            )

        # =====================================================================
        # Level 3：目标任务可比性 (Task Comparability — 动态温压与方法窗口)
        # =====================================================================
        if task.target_pressure_kpa is not None:
            p_str = str(record.get("Pressure_kPa", "")).strip()
            if not p_str:
                return self._reject(
                    prop_id, 2, "LEVEL_3_COMPARABILITY", "L3_PRESSURE_UNSPECIFIED", evidence_grade,
                    f"任务要求目标压力 {task.target_pressure_kpa}±{task.pressure_tolerance_kpa} kPa，但记录未提供 Pressure_kPa"
                )
            p_val = _finite_number(p_str)
            if p_val is None:
                return self._reject(
                    prop_id, 2, "LEVEL_3_COMPARABILITY", "L3_PRESSURE_INVALID", evidence_grade,
                    f"测量压力必须为有限数值，收到 {p_str!r}"
                )
            if abs(p_val - task.target_pressure_kpa) > task.pressure_tolerance_kpa:
                return self._reject(
                    prop_id, 2, "LEVEL_3_COMPARABILITY", "L3_PRESSURE_MISMATCH", evidence_grade,
                    f"测量压力 {p_val} kPa 超出目标压力窗口 {task.target_pressure_kpa}±{task.pressure_tolerance_kpa} kPa"
                )
        elif "Reduced_Pressure_Measurement" in q_flags and task.property_name == "Boiling_Point":
            return self._reject(
                prop_id, 2, "LEVEL_3_COMPARABILITY", "L3_REDUCED_PRESSURE_BP", evidence_grade,
                "减压沸点不参与默认常压沸点比较"
            )

        if task.target_temperature_c is not None:
            t_str = str(record.get("Temperature_C", "")).strip()
            if not t_str:
                return self._reject(
                    prop_id, 2, "LEVEL_3_COMPARABILITY", "L3_TEMPERATURE_UNSPECIFIED", evidence_grade,
                    f"任务要求目标温度 {task.target_temperature_c}±{task.temperature_tolerance_c} C，但记录未提供 Temperature_C"
                )
            t_val = _finite_number(t_str)
            if t_val is None:
                return self._reject(
                    prop_id, 2, "LEVEL_3_COMPARABILITY", "L3_TEMPERATURE_INVALID", evidence_grade,
                    f"测量温度必须为有限数值，收到 {t_str!r}"
                )
            if abs(t_val - task.target_temperature_c) > task.temperature_tolerance_c:
                return self._reject(
                    prop_id, 2, "LEVEL_3_COMPARABILITY", "L3_TEMPERATURE_MISMATCH", evidence_grade,
                    f"测量温度 {t_val} C 超出目标温度窗口 {task.target_temperature_c}±{task.temperature_tolerance_c} C"
                )

        method_str = str(record.get("Test_Method") or "").strip()
        if task.required_test_methods is not None:
            if not method_str:
                return self._reject(
                    prop_id, 2, "LEVEL_3_COMPARABILITY", "L3_METHOD_UNSPECIFIED", evidence_grade,
                    f"任务要求测试方法 {sorted(task.required_test_methods)}，但记录未注明 Test_Method"
                )
            if method_str not in task.required_test_methods:
                return self._reject(
                    prop_id, 2, "LEVEL_3_COMPARABILITY", "L3_METHOD_MISMATCH", evidence_grade,
                    f"测试方法 ({method_str}) 与任务要求 ({sorted(task.required_test_methods)}) 不一致"
                )
        elif task.require_explicit_method and (not method_str or "Unspecified_Cup_Method" in q_flags):
            return self._reject(
                prop_id, 2, "LEVEL_3_COMPARABILITY", "L3_METHOD_UNSPECIFIED", evidence_grade,
                "严格排序任务要求明确测试方法，当前记录方法未注明"
            )

        # 可选单指标硬阈值判断（明确区分“准入通过但性能不合格” vs “条件不匹配/证据不足/缺失”）
        perf_ok = True
        perf_note = "通过全部三级准入"
        if task.min_performance_value is not None and std_val < task.min_performance_value:
            perf_ok = False
            perf_note = f"实测值 {std_val} 低于单指标最低门槛 {task.min_performance_value}"
        if task.max_performance_value is not None and std_val > task.max_performance_value:
            perf_ok = False
            perf_note = f"实测值 {std_val} 高于单指标最高上限 {task.max_performance_value}"

        return {
            "Property_ID": prop_id,
            "admitted": True,
            "performance_qualified": perf_ok,
            "passed_level": 3,
            "failed_stage": "" if perf_ok else "PERFORMANCE_THRESHOLD",
            "rejection_code": "ADMITTED_OK" if perf_ok else "PERF_OUT_OF_SPEC",
            "evidence_grade": evidence_grade,
            "standard_value": std_val,
            "standard_unit": str(record.get("Standard_Unit") or ""),
            "quality_flags": sorted(q_flags),
            "details": perf_note,
        }

    def evaluate_molecules_for_task(
        self,
        molecules_df: pd.DataFrame,
        properties_df: pd.DataFrame,
        sources_df: pd.DataFrame,
        task: AdmissionTaskSpec,
        include_excluded_molecules: bool = False,
    ) -> pd.DataFrame:
        """面向一批分子执行指定单性质任务准入评估，严格区分五类状态且不合并多条独立记录。"""
        src_rel_map = (
            dict(zip(sources_df["Source_ID"], sources_df["Source_Reliability"]))
            if not sources_df.empty
            else {}
        )
        rows_out: list[dict[str, Any]] = []

        for _, mol in molecules_df.iterrows():
            mol_id = str(mol["Molecule_ID"])
            mol_status = str(mol.get("Molecule_Status") or "Candidate")
            if not include_excluded_molecules and mol_status == "Excluded":
                continue

            cand_props = properties_df[
                (properties_df["Molecule_ID"] == mol_id)
                & (properties_df["Measurement_Object"] == task.measurement_object)
                & (properties_df["Property_Name"] == task.property_name)
            ]

            if cand_props.empty:
                rows_out.append(
                    {
                        "Molecule_ID": mol_id,
                        "Name": mol["Name"],
                        "Molecule_Status": mol_status,
                        "Outcome_Category": "MISSING_DATA",
                        "Admitted_Record_Count": 0,
                        "Admitted_Values_Preserved": "",
                        "Best_Evidence_Grade": "",
                        "Primary_Code": "L1_NO_RECORD",
                        "Explanation": f"库内无 {task.property_name} 记录",
                    }
                )
                continue

            eval_results = [
                self.evaluate_record(
                    r.to_dict(),
                    task=task,
                    molecule_status=mol_status,
                    source_reliability=src_rel_map.get(str(r["Source_ID"]), ""),
                )
                for _, r in cand_props.iterrows()
            ]

            admitted_list = [e for e in eval_results if e["admitted"]]
            if admitted_list:
                # 保留全部独立可比记录，绝不求均值！若存在冲突标记则透传提示
                qualified_list = [e for e in admitted_list if e["performance_qualified"]]
                vals_str = " | ".join(
                    f"{e['Property_ID']}:{e['standard_value']} {e['standard_unit']} [{e['evidence_grade']}]"
                    for e in admitted_list
                )
                best_grade = max(
                    (e["evidence_grade"] for e in admitted_list),
                    key=lambda g: EVIDENCE_GRADE_RANK.get(g, 0),
                )
                if qualified_list:
                    rows_out.append(
                        {
                            "Molecule_ID": mol_id,
                            "Name": mol["Name"],
                            "Molecule_Status": mol_status,
                            "Outcome_Category": "ADMITTED",
                            "Admitted_Record_Count": len(admitted_list),
                            "Admitted_Values_Preserved": vals_str,
                            "Best_Evidence_Grade": best_grade,
                            "Primary_Code": "ADMITTED_OK",
                            "Explanation": f"共 {len(admitted_list)} 条独立记录通过三级准入",
                        }
                    )
                else:
                    rows_out.append(
                        {
                            "Molecule_ID": mol_id,
                            "Name": mol["Name"],
                            "Molecule_Status": mol_status,
                            "Outcome_Category": "PERFORMANCE_DISQUALIFIED",
                            "Admitted_Record_Count": len(admitted_list),
                            "Admitted_Values_Preserved": vals_str,
                            "Best_Evidence_Grade": best_grade,
                            "Primary_Code": "PERF_OUT_OF_SPEC",
                            "Explanation": admitted_list[0]["details"],
                        }
                    )
                continue

            # 无任何记录通过准入时，按最高到达层级精确区分：条件不匹配 > 证据不足 > 缺失数据
            best_attempt = max(eval_results, key=lambda e: e["passed_level"])
            if best_attempt["passed_level"] == 2:
                category = "CONDITION_MISMATCH"
            elif best_attempt["passed_level"] == 1:
                category = "INSUFFICIENT_EVIDENCE"
            else:
                # Level 1 失败中：若因数据类型为 Predicted/Calculated 等非空记录被拒，属于实验证据不足；若因缺失或测试样本则归为缺失
                non_missing_unallowed = [
                    e for e in eval_results if e["rejection_code"] == "L1_DATA_TYPE_NOT_ALLOWED"
                ]
                if non_missing_unallowed:
                    category = "INSUFFICIENT_EVIDENCE"
                    best_attempt = non_missing_unallowed[0]
                else:
                    category = "MISSING_DATA"

            rows_out.append(
                {
                    "Molecule_ID": mol_id,
                    "Name": mol["Name"],
                    "Molecule_Status": mol_status,
                    "Outcome_Category": category,
                    "Admitted_Record_Count": 0,
                    "Admitted_Values_Preserved": "",
                    "Best_Evidence_Grade": best_attempt["evidence_grade"],
                    "Primary_Code": best_attempt["rejection_code"],
                    "Explanation": best_attempt["details"],
                }
            )

        return pd.DataFrame(rows_out)

    @staticmethod
    def _reject(
        prop_id: str,
        passed_level: int,
        failed_stage: str,
        code: str,
        evidence_grade: str,
        details: str,
    ) -> dict[str, Any]:
        return {
            "Property_ID": prop_id,
            "admitted": False,
            "performance_qualified": False,
            "passed_level": passed_level,
            "failed_stage": failed_stage,
            "rejection_code": code,
            "evidence_grade": evidence_grade,
            "standard_value": None,
            "standard_unit": "",
            "quality_flags": [],
            "details": details,
        }
