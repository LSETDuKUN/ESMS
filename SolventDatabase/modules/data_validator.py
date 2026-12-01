"""数据校验、统一物性字典、多物理量单位换算与筛选准入门禁模块 (Stage 3.2)。

核心科学原则：
1. 所有 Property_Name 必须在 config/properties.yaml 字典中注册（支持标准别名映射）。
2. 严格区分 Measurement_Object（Pure_Molecule vs Electrolyte_Formulation 等），纯溶剂记录严禁携带锂盐或配方条件。
3. 严格区分 Experimental / Predicted / Calculated，缺失实验数据保持为空，绝不以结构描述符或估算值填充。
4. 记录级核验门禁：仅当数据非空、非 Mock/Test 来源、关联分子非 Excluded 且 Record_Verification_Status == 'Verified' 时，
   才允许标记 Screening_Eligible = True 进入后续正式筛选分析。
"""

from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Any

import yaml

from .structure_parser import parse_molecule

DEFAULT_PROPERTIES_CONFIG = Path(__file__).resolve().parent.parent / "config" / "properties.yaml"

VALID_DATA_TYPES: set[str] = {"Experimental", "Predicted", "Calculated"}
VALID_MOLECULE_STATUSES: set[str] = {"Candidate", "Reference", "Excluded"}
VALID_MEASUREMENT_OBJECTS: set[str] = {
    "Pure_Molecule",
    "Mixture",
    "Electrolyte_Formulation",
    "Electrode_Interface",
}
VALID_RECORD_VERIFICATION_STATUSES: set[str] = {
    "Verified_Primary",
    "Verified_DB_Record",
    "Verified",  # 向后兼容旧版输入（规范化为 Verified_DB_Record）
    "Pending_Verification",
    "Test_Sample_Only",
    "Mock_Excluded",
}

VALID_PROVENANCE_TIERS: set[str] = {
    "Primary_Literature",
    "Primary_Cited_In_DB",
    "Evaluated_DB_Average",
    "Review_Compilation",
    "Handbook_Via_DB",
    "Secondary_DB_Record",
    "Vendor_Catalog",
    "Unverified_Secondary",
    "Mock_Or_Test",
}

VALID_QUALITY_FLAGS: set[str] = {
    "Clean",
    "Elevated_Temperature_Measurement",
    "Reduced_Pressure_Measurement",
    "Unspecified_Cup_Method",
    "Qualitative_Interval_Onset",
    "Extrapolated_Value",
    "Data_Conflict_Unresolved",
    "Method_Inversion_Conflict",
    "Thermodynamic_Consistency_Warning",
}

BASE_SCREENING_BLOCKING_FLAGS: set[str] = {
    "Reduced_Pressure_Measurement",
    "Qualitative_Interval_Onset",
    "Extrapolated_Value",
    "Method_Inversion_Conflict",
    "Thermodynamic_Consistency_Warning",
}

SALT_HINT_PATTERN = re.compile(
    r"\b(\d+(\.\d+)?\s*[mM]\s+(salt|Li)|LiPF6|LiFSI|LiTFSI|LiBF4|LiDFOB|LiClO4|1M\s+salt)\b",
    re.IGNORECASE,
)


def load_property_dictionary(config_path: str | Path | None = None) -> dict[str, Any]:
    """加载 config/properties.yaml 标准物性字典。"""
    path = Path(config_path) if config_path else DEFAULT_PROPERTIES_CONFIG
    if not path.exists():
        raise FileNotFoundError(f"未找到统一物性字典配置文件: {path}")
    with path.open("r", encoding="utf-8") as f:
        return yaml.safe_load(f) or {}


def normalize_property_name(
    raw_prop_name: str, prop_dict: dict[str, Any] | None = None
) -> str:
    """将输入性质名映射至字典标准名（如 Heat_of_Combustion -> Heat_Of_Combustion）。"""
    cleaned = _clean_optional_str(raw_prop_name)
    if not cleaned:
        return ""
    dictionary = prop_dict if prop_dict is not None else load_property_dictionary()
    aliases = dictionary.get("property_name_aliases", {}) or {}
    return str(aliases.get(cleaned, cleaned))


def _is_missing_value(val: Any) -> bool:
    if val is None:
        return True
    if isinstance(val, float) and math.isnan(val):
        return True
    text = str(val).strip()
    return text == "" or text.lower() in {"nan", "none", "null", "na", "n/a", "missing"}


def _clean_optional_str(val: Any) -> str:
    if val is None:
        return ""
    s = str(val).strip()
    return "" if s.lower() == "nan" else s


def standardize_property_unit(
    property_name: str,
    raw_value: Any,
    raw_unit: str | None,
    prop_dict: dict[str, Any] | None = None,
    molecular_weight: float | None = None,
) -> tuple[float | None, str, str]:
    """依据 properties.yaml 将物性原始值换算为数据库标准单位，同时完整保留原值。"""
    dictionary = prop_dict if prop_dict is not None else load_property_dictionary()
    canonical_prop = normalize_property_name(property_name, dictionary)
    props_spec = dictionary.get("properties", {})
    spec = props_spec.get(canonical_prop)
    if spec is None:
        raise ValueError(
            f"未注册的 Property_Name: {property_name!r}（请先在 config/properties.yaml 中定义标准名称）"
        )

    target_unit = str(spec.get("standard_unit", ""))
    unit_clean = _clean_optional_str(raw_unit)

    if _is_missing_value(raw_value):
        return None, target_unit, "缺失值保留为空（未自动填充）"

    try:
        numeric_val = float(raw_value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"性质 {canonical_prop} 的数值无法解析为浮点数: {raw_value!r}") from exc

    # 1. 温度类 -> C
    if target_unit == "C":
        u_norm = unit_clean.replace("°", "").upper()
        if u_norm in {"C", "CELSIUS"}:
            return round(numeric_val, 4), "C", "原始单位即为摄氏度(C)"
        if u_norm in {"K", "KELVIN"}:
            return round(numeric_val - 273.15, 4), "C", "由开尔文(K)换算为摄氏度(C)"
        if u_norm in {"F", "FAHRENHEIT"}:
            return round((numeric_val - 32.0) * 5.0 / 9.0, 4), "C", "由华氏度(F)换算为摄氏度(C)"
        raise ValueError(f"不支持的温度单位: {unit_clean!r} (性质: {canonical_prop})")

    # 2. 压力类 -> kPa
    if target_unit == "kPa":
        u_low = unit_clean.lower()
        if u_low == "kpa":
            return round(numeric_val, 6), "kPa", "原始单位即为 kPa"
        if u_low in {"mmhg", "torr"}:
            return round(numeric_val * 0.133322368, 6), "kPa", f"由 {unit_clean} 换算为 kPa"
        if u_low == "atm":
            return round(numeric_val * 101.325, 4), "kPa", "由 atm 换算为 kPa"
        if u_low == "bar":
            return round(numeric_val * 100.0, 4), "kPa", "由 bar 换算为 kPa"
        if u_low in {"hpa", "mbar"}:
            return round(numeric_val * 0.1, 6), "kPa", f"由 {unit_clean} 换算为 kPa"
        if u_low == "pa":
            return round(numeric_val / 1000.0, 6), "kPa", "由 Pa 换算为 kPa"
        if u_low == "psi":
            return round(numeric_val * 6.894757, 4), "kPa", "由 psi 换算为 kPa"
        raise ValueError(f"不支持的压力单位: {unit_clean!r} (性质: {canonical_prop})")

    # 3. 动力黏度 -> mPa*s
    if target_unit == "mPa*s":
        u_low = unit_clean.lower().replace("·", "*")
        if u_low in {"mpa*s", "mpas", "cp"}:
            return round(numeric_val, 4), "mPa*s", f"由 {unit_clean or 'mPa*s'} 统一为 mPa*s"
        if u_low in {"pa*s", "pas"}:
            return round(numeric_val * 1000.0, 4), "mPa*s", "由 Pa*s 换算为 mPa*s"
        if u_low == "p":
            return round(numeric_val * 100.0, 4), "mPa*s", "由 Poise(P) 换算为 mPa*s"
        raise ValueError(
            f"不支持的动力黏度单位: {unit_clean!r}（注意：运动黏度 cSt 需结合密度转换，不可直接等同于 mPa*s）"
        )

    # 4. 燃烧热 (Heat_Of_Combustion) -> kJ/mol（放热幅值 > 0，原符号保留在 Raw_Value）
    if canonical_prop == "Heat_Of_Combustion" and target_unit == "kJ/mol":
        u_low = unit_clean.lower()
        mag = abs(numeric_val)
        if u_low == "kj/mol":
            return round(mag, 4), "kJ/mol", "标准摩尔燃烧热幅值 (kJ/mol)"
        if u_low == "kcal/mol":
            return round(mag * 4.184, 4), "kJ/mol", "由 kcal/mol 换算为摩尔燃烧热幅值 (kJ/mol)"
        if u_low in {"mj/kg", "kj/g"}:
            if molecular_weight is None or molecular_weight <= 0:
                raise ValueError(
                    "将质量燃烧热 (MJ/kg 或 kJ/g) 换算为摩尔燃烧热 (kJ/mol) 时需提供有效分子量 Molecular_Weight"
                )
            # 1 MJ/kg = 1 kJ/g; 乘以分子量 (g/mol) 即得 kJ/mol
            return (
                round(mag * float(molecular_weight), 2),
                "kJ/mol",
                f"结合分子量 ({molecular_weight} g/mol) 由 {unit_clean} 换算为 kJ/mol",
            )
        raise ValueError(f"不支持的燃烧热单位: {unit_clean!r}")

    # 5. 离子电导率 -> mS/cm
    if target_unit == "mS/cm":
        u_low = unit_clean.lower()
        if u_low == "ms/cm":
            return round(numeric_val, 4), "mS/cm", "原始单位即为 mS/cm"
        if u_low == "s/cm":
            return round(numeric_val * 1000.0, 4), "mS/cm", "由 S/cm 换算为 mS/cm"
        if u_low == "s/m":
            return round(numeric_val * 10.0, 4), "mS/cm", "由 S/m 换算为 mS/cm"
        raise ValueError(f"不支持的电导率单位: {unit_clean!r} (性质: {canonical_prop})")

    # 6. 偶极矩 -> Debye
    if target_unit == "Debye":
        if unit_clean.lower() in {"debye", "d"}:
            return round(numeric_val, 4), "Debye", "统一标识为 Debye"
        raise ValueError(f"不支持的偶极矩单位: {unit_clean!r}")

    # 7. 电子伏特能量类 -> eV
    if target_unit == "eV":
        u_low = unit_clean.lower()
        if u_low == "ev":
            return round(numeric_val, 4), "eV", "原始单位即为 eV"
        if u_low == "hartree":
            return round(numeric_val * 27.211386, 4), "eV", "由 Hartree 换算为 eV"
        if u_low == "kcal/mol":
            return round(numeric_val / 23.060548, 4), "eV", "由 kcal/mol 换算为 eV"
        if u_low == "kj/mol":
            return round(numeric_val / 96.485332, 4), "eV", "由 kJ/mol 换算为 eV"
        raise ValueError(f"不支持的能量单位: {unit_clean!r} (性质: {canonical_prop})")

    # 8. kcal/mol 类
    if target_unit == "kcal/mol":
        u_low = unit_clean.lower()
        if u_low == "kcal/mol":
            return round(numeric_val, 4), "kcal/mol", "原始单位即为 kcal/mol"
        if u_low == "kj/mol":
            return round(numeric_val / 4.184, 4), "kcal/mol", "由 kJ/mol 换算为 kcal/mol"
        if u_low == "ev":
            return round(numeric_val * 23.060548, 4), "kcal/mol", "由 eV 换算为 kcal/mol"
        raise ValueError(f"不支持的能量单位: {unit_clean!r} (性质: {canonical_prop})")

    # 9. 无量纲或其他字典定义单位
    allowed_units = [str(u).lower() for u in spec.get("allowed_units", [])]
    if allowed_units and unit_clean.lower() not in allowed_units:
        raise ValueError(
            f"性质 {canonical_prop} 不支持单位 {unit_clean!r}，允许单位: {spec.get('allowed_units')}"
        )

    return round(numeric_val, 6), target_unit or unit_clean, "标准单位核验通过"


def infer_provenance_tier(record: dict[str, Any], source_type: str = "", source_rel: str = "") -> str:
    """为未显式提供 Provenance_Tier 的旧记录提供向后兼容的自动溯源等级推断。"""
    explicit = _clean_optional_str(record.get("Provenance_Tier"))
    if explicit:
        return explicit

    rec_ver = _clean_optional_str(record.get("Record_Verification_Status"))
    src_id = _clean_optional_str(record.get("Source_ID"))
    ext_id = _clean_optional_str(record.get("External_Record_ID"))
    cond = _clean_optional_str(record.get("Measurement_Condition"))

    if rec_ver in {"Mock_Excluded", "Test_Sample_Only"} or "mock" in source_rel.lower() or src_id in {
        "SRC_001", "SRC_002", "SRC_003", "SRC_004", "SRC_005"
    }:
        return "Mock_Or_Test"
    if src_id == "SRC_SEC_UNCHECKED" or rec_ver == "Pending_Verification":
        return "Unverified_Secondary"
    if src_id == "SRC_XU_2004" or "Review" in source_type:
        return "Review_Compilation"
    if src_id == "SRC_NIST_SRD69":
        if "Aldrich" in ext_id or "Aldrich" in cond:
            return "Vendor_Catalog"
        if "Weast" in ext_id or "CRC" in cond:
            return "Handbook_Via_DB"
        if "AVG" in ext_id:
            return "Evaluated_DB_Average"
        if re.search(r"[A-Za-z]+\d{4}", ext_id):
            return "Primary_Cited_In_DB"
        return "Secondary_DB_Record"
    if src_id in {"SRC_NLM_HSDB", "SRC_ILO_ICSC"}:
        return "Secondary_DB_Record"
    if source_type == "Literature":
        return "Primary_Literature"
    return "Secondary_DB_Record"


def parse_quality_flags(raw_flags: Any) -> list[str]:
    """解析分号分隔的科学质量标记列表，默认返回 ['Clean']。"""
    text = _clean_optional_str(raw_flags)
    if not text:
        return ["Clean"]
    parts = [p.strip() for p in text.split(";") if p.strip()]
    return parts or ["Clean"]


def evaluate_screening_eligibility(
    is_missing: bool,
    record_verification_status: str,
    data_type: str = "Experimental",
    provenance_tier: str = "Secondary_DB_Record",
    quality_flags: list[str] | str | None = None,
    source_reliability: str = "",
    source_verification_status: str = "",
    molecule_status: str = "Candidate",
) -> bool:
    """计算基础实验筛选准入标记 `Screening_Eligible`（静态基础门禁，具体目标条件由三级准入引擎动态判断）。

    基础准入条件：
    1. 数值非空 (`not is_missing`)；
    2. 数据类型严格为 `'Experimental'`（预测数据如 PROP_067 不进入纯实验基础筛选通道，仅独立展示）；
    3. 记录核验状态为 `'Verified_Primary'` 或 `'Verified_DB_Record'`（兼容 `'Verified'`）；
    4. 溯源等级非 `'Vendor_Catalog'` / `'Unverified_Secondary'` / `'Mock_Or_Test'`；
    5. 不含阻断基础可比性或可靠性的质量标记（如减压测量、定性区间、外推值、开闭杯反常倒挂冲突）；
    6. 来源无 Mock 标记，关联分子非 `'Excluded'`。
    """
    if is_missing:
        return False
    if data_type != "Experimental":
        return False
    if record_verification_status not in {"Verified_Primary", "Verified_DB_Record", "Verified"}:
        return False
    if provenance_tier in {"Vendor_Catalog", "Unverified_Secondary", "Mock_Or_Test"}:
        return False

    q_list = (
        parse_quality_flags("; ".join(quality_flags))
        if isinstance(quality_flags, list)
        else parse_quality_flags(quality_flags)
    )
    if any(flag in BASE_SCREENING_BLOCKING_FLAGS for flag in q_list):
        return False

    if source_verification_status in {"Pending_DOI_Check","DOI_Resolved","Relevance_Confirmed","Rejected"}:
        return False
    if "mock" in source_reliability.lower() or "mock" in source_verification_status.lower():
        return False
    if molecule_status == "Excluded":
        return False
    return True


def validate_record(
    record: dict[str, Any],
    existing_inchikeys: set[str] | None = None,
    valid_source_ids: set[str] | None = None,
    valid_formulation_ids: set[str] | None = None,
    prop_dict: dict[str, Any] | None = None,
    molecular_weight: float | None = None,
) -> dict[str, Any]:
    """校验分子记录或物性记录（含 Stage 3.1/3.2 全部科学门禁）。"""
    errors: list[str] = []
    warnings: list[str] = []

    if "Property_Name" in record:
        dictionary = prop_dict if prop_dict is not None else load_property_dictionary()
        props_spec = dictionary.get("properties", {})
        valid_unc_types = set(dictionary.get("valid_uncertainty_types", []))

        raw_prop_name = _clean_optional_str(record.get("Property_Name"))
        prop_name = normalize_property_name(raw_prop_name, dictionary)
        if not prop_name:
            errors.append("缺少必填字段 Property_Name")
        elif prop_name not in props_spec:
            errors.append(
                f"未注册的 Property_Name: {raw_prop_name!r}，请使用 config/properties.yaml 中的标准名称"
            )

        # 1. Measurement_Object 与纯溶剂/配方防混淆校验
        meas_obj = _clean_optional_str(record.get("Measurement_Object")) or "Pure_Molecule"
        formulation_id = _clean_optional_str(record.get("Formulation_ID"))
        mol_id_in = _clean_optional_str(record.get("Molecule_ID"))
        inchikey_in = _clean_optional_str(record.get("InChIKey"))
        salt_type = _clean_optional_str(record.get("Salt_Type"))
        salt_conc = _clean_optional_str(record.get("Salt_Concentration"))
        cond_text = _clean_optional_str(record.get("Measurement_Condition"))

        if meas_obj not in VALID_MEASUREMENT_OBJECTS:
            errors.append(
                f"非法的 Measurement_Object: {meas_obj!r}，允许取值: {sorted(VALID_MEASUREMENT_OBJECTS)}"
            )
        elif prop_name in props_spec:
            allowed_objs = props_spec[prop_name].get("allowed_measurement_objects", [])
            if allowed_objs and meas_obj not in allowed_objs:
                errors.append(
                    f"性质 {prop_name} 不允许将 Measurement_Object 设为 {meas_obj!r}（允许对象: {allowed_objs}）"
                )

        if meas_obj == "Pure_Molecule":
            if not mol_id_in and not inchikey_in:
                warnings.append("Pure_Molecule 记录建议提供 Molecule_ID 或 InChIKey")
            if formulation_id or salt_type or salt_conc:
                errors.append(
                    "科学归因冲突：Measurement_Object 设为 Pure_Molecule（纯物质），"
                    "但记录包含 Formulation_ID 或锂盐信息，请改为 Electrolyte_Formulation 并关联配方表"
                )
            elif SALT_HINT_PATTERN.search(cond_text):
                errors.append(
                    f"科学归因冲突：Measurement_Object 设为 Pure_Molecule，但测量条件 {cond_text!r} 含有锂盐体系描述，"
                    f"严禁将电解液配方性质直接归属于纯溶剂分子！"
                )
        elif meas_obj in {"Mixture", "Electrolyte_Formulation", "Electrode_Interface"}:
            if not formulation_id:
                errors.append(
                    f"Measurement_Object={meas_obj} 属于多组分/配方/界面性质，必须提供关联的 Formulation_ID"
                )
            elif valid_formulation_ids is not None and formulation_id not in valid_formulation_ids:
                errors.append(
                    f"Formulation_ID {formulation_id!r} 未在 data/formulations.csv 中注册"
                )

        # 2. Data_Type、Source_ID 与记录级核验状态校验
        data_type = _clean_optional_str(record.get("Data_Type"))
        if data_type not in VALID_DATA_TYPES:
            errors.append(
                f"非法的 Data_Type: {data_type!r}，必须严格为 {sorted(VALID_DATA_TYPES)} 之一"
            )

        source_id = _clean_optional_str(record.get("Source_ID"))
        if not source_id:
            errors.append("缺少数据来源标识 Source_ID")
        elif valid_source_ids is not None and source_id not in valid_source_ids:
            errors.append(f"Source_ID {source_id!r} 未在 sources.csv 中注册")

        rec_ver_raw = (
            _clean_optional_str(record.get("Record_Verification_Status"))
            or "Pending_Verification"
        )
        if rec_ver_raw not in VALID_RECORD_VERIFICATION_STATUSES:
            errors.append(
                f"非法的 Record_Verification_Status: {rec_ver_raw!r}，允许取值: {sorted(VALID_RECORD_VERIFICATION_STATUSES)}"
            )
        # 向后兼容：旧值 'Verified' 统一规范化为 'Verified_DB_Record'
        rec_ver = "Verified_DB_Record" if rec_ver_raw == "Verified" else rec_ver_raw

        prov_tier = infer_provenance_tier(record)
        if prov_tier not in VALID_PROVENANCE_TIERS:
            errors.append(
                f"非法的 Provenance_Tier: {prov_tier!r}，允许取值: {sorted(VALID_PROVENANCE_TIERS)}"
            )

        q_flags = parse_quality_flags(record.get("Quality_Flag"))
        invalid_q = [q for q in q_flags if q not in VALID_QUALITY_FLAGS]
        if invalid_q:
            errors.append(
                f"非法的 Quality_Flag: {invalid_q}，允许取值: {sorted(VALID_QUALITY_FLAGS)}"
            )
        quality_flag_str = "; ".join(q_flags)

        # 3. 不确定度校验
        unc_val_str = _clean_optional_str(record.get("Uncertainty"))
        unc_type_str = _clean_optional_str(record.get("Uncertainty_Type"))
        rep_str = _clean_optional_str(record.get("Replicate_Count"))
        if unc_val_str:
            try:
                if float(unc_val_str) < 0:
                    errors.append(f"不确定度 Uncertainty 不能为负数: {unc_val_str}")
            except ValueError:
                errors.append(f"不确定度 Uncertainty 无法解析为数字: {unc_val_str!r}")
            if unc_type_str and valid_unc_types and unc_type_str not in valid_unc_types:
                errors.append(f"非法的 Uncertainty_Type: {unc_type_str!r}")
        if rep_str:
            try:
                if int(rep_str) < 1:
                    errors.append(f"重复次数 Replicate_Count 必须 >= 1: {rep_str}")
            except ValueError:
                errors.append(f"Replicate_Count 必须为正整数: {rep_str!r}")

        # 4. 推荐测量条件完整性检查
        missing_rec_conds: list[str] = []
        if prop_name in props_spec:
            for rc in props_spec[prop_name].get("recommended_conditions", []) or []:
                if not _clean_optional_str(record.get(rc)):
                    missing_rec_conds.append(rc)
        if missing_rec_conds and not cond_text:
            warnings.append(f"缺少推荐结构化条件字段: {missing_rec_conds}")

        # 5. 单位转换与缺失值保护
        raw_val = record.get("Raw_Value")
        raw_unit = record.get("Raw_Unit")
        is_missing = _is_missing_value(raw_val)
        std_val: float | None = None
        std_unit = ""
        unit_note = ""

        if prop_name and prop_name in props_spec:
            try:
                std_val, std_unit, unit_note = standardize_property_unit(
                    prop_name,
                    None if is_missing else raw_val,
                    str(raw_unit or ""),
                    prop_dict=dictionary,
                    molecular_weight=molecular_weight,
                )
            except ValueError as exc:
                errors.append(str(exc))

        return {
            "record_kind": "property",
            "is_valid": len(errors) == 0,
            "canonical_property_name": prop_name,
            "is_missing_value": is_missing,
            "measurement_object": meas_obj,
            "formulation_id": formulation_id,
            "data_type": data_type,
            "provenance_tier": prov_tier,
            "record_verification_status": rec_ver,
            "quality_flag": quality_flag_str,
            "standard_value": std_val,
            "standard_unit": std_unit,
            "unit_note": unit_note,
            "missing_recommended_conditions": missing_rec_conds,
            "errors": errors,
            "warnings": warnings,
        }

    # 分支 B：分子主表记录校验
    parsed = parse_molecule(record)
    if not parsed["is_valid"]:
        errors.append(parsed["error"])

    mol_status = _clean_optional_str(record.get("Molecule_Status")) or "Candidate"
    if mol_status not in VALID_MOLECULE_STATUSES:
        errors.append(
            f"非法的 Molecule_Status: {mol_status!r}，必须为 {sorted(VALID_MOLECULE_STATUSES)} 之一"
        )

    if not _clean_optional_str(record.get("Name")):
        warnings.append("未提供分子通用名称 Name，将回退使用规范化 SMILES")

    if parsed.get("CAS") and not parsed.get("CAS_Valid", True):
        warnings.append(f"CAS 号 {parsed['CAS']} 格式或校验位异常，请人工复核")

    inchikey = parsed.get("InChIKey", "")
    is_duplicate = bool(
        inchikey and existing_inchikeys is not None and inchikey in existing_inchikeys
    )
    if is_duplicate:
        warnings.append(f"检测到重复结构 (InChIKey={inchikey})，应合并别名而非重复新增记录")

    expected_formula = _clean_optional_str(record.get("Expected_Formula"))
    if expected_formula and parsed["is_valid"] and parsed["Formula"] != expected_formula:
        errors.append(
            f"解析分子式 ({parsed['Formula']}) 与预期分子式 ({expected_formula}) 不一致"
        )

    return {
        "record_kind": "molecule",
        "is_valid": len(errors) == 0,
        "is_duplicate": is_duplicate,
        "molecule_status": mol_status,
        "parsed": parsed,
        "errors": errors,
        "warnings": warnings,
    }
