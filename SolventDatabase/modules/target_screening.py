"""Stage 3.3 read-only screening of registered properties."""
import json
import re
from math import isfinite

import pandas as pd
import yaml

from .csv_io import read_csv_safe, write_csv_safe
from .multiobjective_screening import pareto
from .screening_admission import AdmissionTaskSpec, ScreeningAdmissionEngine


def targets(manager):
    with (manager.config_dir / "screening_targets.yaml").open(encoding="utf-8-sig") as stream:
        return yaml.safe_load(stream)


def screen(manager, args):
    config = targets(manager)[args.screen]
    metrics = config["metrics"]
    selected = list(dict.fromkeys(args.metric or metrics))
    mode = args.pareto_mode or ("selected_metrics" if args.metric and len(selected) >= 2 else "strict_all_metrics")
    if not args.pareto_mode and args.metric and len(selected) == 1:
        mode = "single_metric"
    if mode == "selected_metrics" and (not args.metric or len(selected) < 2):
        raise ValueError("selected_metrics 需要至少两个不同的 --metric")
    if mode == "strict_all_metrics" and args.pareto_mode and args.metric and set(selected) != set(metrics):
        raise ValueError("严格模式使用完整指标，请移除 --metric 或选择 selected_metrics")
    if set(selected) - metrics.keys():
        raise ValueError("所选性质不属于本模式")
    if mode == "selected_metrics" and any(metrics[p]["direction"] not in {"min","max","min_abs"} for p in selected):
        raise ValueError("所选 Pareto 指标必须具有明确优化方向")
    if len(selected) != 1 and any(x is not None for x in (args.method, args.minimum, args.maximum)):
        raise ValueError("方法及性能阈值需配合单一 --metric")
    for x in (args.temperature, args.pressure, args.temperature_tolerance, args.pressure_tolerance,
              args.minimum, args.maximum):
        if x is not None and not isfinite(x):
            raise ValueError("筛选参数必须为有限数值")
    if min(args.temperature_tolerance, args.pressure_tolerance) < 0:
        raise ValueError("容差不能为负数")
    if args.minimum is not None and args.maximum is not None and args.minimum > args.maximum:
        raise ValueError("最低阈值超过最高阈值")
    props = read_csv_safe(manager.data_dir / "properties.csv")
    molecules = manager.load_molecules_db().set_index("Molecule_ID")
    sources = manager.load_sources().set_index("Source_ID").to_dict("index")
    forms = manager.load_formulations().set_index("Formulation_ID").to_dict("index")
    if args.entity and args.entity not in molecules.index and args.entity not in forms:
        raise ValueError("未注册的研究对象 ID")
    engine = ScreeningAdmissionEngine()
    details, rows, conditions = [], [], {}
    for prop in selected:
        spec = metrics[prop]
        obj = args.object or spec.get("object", "Pure_Molecule")
        method = args.method or spec.get("method")
        if method and spec.get("methods") and method not in spec["methods"]:
            raise ValueError(f"{prop} 可选方法 {spec['methods']}")
        temp = spec.get("temperature")
        if args.temperature is not None and (temp is not None or len(selected) == 1):
            temp = args.temperature
        pressure = spec.get("pressure")
        if args.pressure is not None and (pressure is not None or len(selected) == 1):
            pressure = args.pressure
        task = AdmissionTaskSpec(prop, measurement_object=obj, target_temperature_c=temp,
            temperature_tolerance_c=args.temperature_tolerance, target_pressure_kpa=pressure,
            pressure_tolerance_kpa=args.pressure_tolerance, required_test_methods={method} if method else None,
            require_explicit_method=bool(spec.get("method_required") or spec.get("electrochemical")),
            min_evidence_grade=args.evidence, allowed_data_types={spec.get("type", "Experimental")},
            block_unresolved_conflicts=True, min_performance_value=args.minimum, max_performance_value=args.maximum)
        conditions[prop] = (f"{obj}，{sorted(task.allowed_data_types)}，方法 {method or ('须注明' if task.require_explicit_method else '按记录分组')}，"
                            f"目标温度 {temp} ± {args.temperature_tolerance} °C，目标压力 {pressure} ± {args.pressure_tolerance} kPa，"
                            f"方向 {spec['direction']}，性能下限 {args.minimum}，上限 {args.maximum}")
        entities = (list(molecules.index[molecules.Molecule_Status != "Excluded"]) if obj == "Pure_Molecule"
                    else [k for k,v in forms.items() if obj == "Electrode_Interface" or v["System_Type"] == obj])
        if args.entity:
            entities = [e for e in entities if e == args.entity]
        seen = set()
        for r in props[props.Property_Name == prop].to_dict("records"):
            if args.entity and args.entity not in (r["Molecule_ID"], r["Formulation_ID"]):
                continue
            entity = r["Molecule_ID"] if obj == "Pure_Molecule" else r["Formulation_ID"]
            source = sources.get(r["Source_ID"], {})
            status = molecules.at[entity, "Molecule_Status"] if entity in molecules.index else ""
            result = engine.evaluate_record(r, task, status, source.get("Source_Reliability", ""))
            code, why = result["rejection_code"], result["details"]
            admitted = result["admitted"]
            form = forms.get(r["Formulation_ID"], {})
            criterion = r.get("Oxidation_Criterion", "")
            if spec.get("electrochemical") and not criterion:
                match = re.search(r"(?:criterion|判据)\s*[:=：]\s*([^;；\n]+)", r["Measurement_Condition"], re.I)
                criterion = match.group(1).strip() if match else ""
            if admitted:
                issue = None
                if entity not in entities or obj not in engine.property_specs[prop]["allowed_measurement_objects"]:
                    issue = ("INVALID_OBJECT_LINK", "研究对象或关联 ID 不匹配")
                elif (source.get("Verification_Status") not in {"Verified","Verified_Primary","Verified_Secondary"} or not r["External_Record_ID"] or
                      r["Record_Verification_Status"] not in {"Verified","Verified_Primary","Verified_DB_Record"}):
                    issue = ("SOURCE_NOT_VERIFIED", "缺少已核验来源或具体记录标识")
                elif r["Record_Verification_Status"] == "Verified_Primary" and r["Provenance_Tier"] != "Primary_Literature":
                    issue = ("SOURCE_TIER_MISMATCH", "原文核验状态与溯源等级不一致")
                elif obj != "Pure_Molecule" and any(tag in form.get("Data_Authenticity","").lower()
                                                      for tag in ("mock","test","pending")):
                    issue = ("UNVERIFIED_FORMULATION", "配方为模拟、测试或待核验记录")
                elif spec.get("mass_normalized") and r["Raw_Unit"] != "s/g":
                    issue = ("NORMALIZATION_UNKNOWN", "缺少按样品质量归一化的原始自熄时间")
                elif spec.get("electrochemical") and (obj == "Pure_Molecule" or
                      not criterion or not all(r.get(k) for k in ("Electrode","Reference_Electrode","Temperature_C","Scan_Rate_mV_s")) or
                      not all(form.get(k) for k in ("Solvent_Components","Solvent_Ratio","Salt_Type","Salt_Concentration","Concentration_Unit"))):
                    issue = ("ELECTROCHEMICAL_CONTEXT_INCOMPLETE", "需要配方、电极、参比、温度、扫描速率及明确判据")
                if issue:
                    admitted = False
                    code, why = issue
            cohort = [obj, r["Test_Method"], r["Test_Standard"]]
            for field in ("Temperature_C","Pressure_kPa"):
                raw = r[field].strip()
                try:
                    cohort.append(float(raw) if raw else None)
                except ValueError:
                    cohort.append(raw)
            if spec.get("electrochemical"):
                cohort.append(criterion)
                cohort.extend(r.get(k,"") for k in ("Electrode","Reference_Electrode","Scan_Rate_mV_s","Oxidation_Criterion","Measurement_Condition"))
                cohort.extend(form.get(k,"") for k in ("Solvent_Components","Solvent_Ratio","Ratio_Basis","Salt_Type","Salt_Concentration","Concentration_Unit","Additives"))
            if spec.get("type") == "Calculated":
                cohort.append(r["Measurement_Condition"])
            details.append(dict(r, Target_Mode=args.screen, Admitted=admitted, Evidence_Grade=result["evidence_grade"],
                                Rejection_Code=code, Explanation=why, Source_URL=source.get("DOI_or_URL",""),
                                Formulation_Context=json.dumps(form, ensure_ascii=False) if form else ""))
            if r["Measurement_Object"] == obj and entity in entities:
                seen.add(entity)
                rows.append((entity,prop,"ADMITTED" if admitted and result["performance_qualified"] else
                             "PERFORMANCE_DISQUALIFIED" if admitted else "REJECTED",code,
                             result["standard_value"] if admitted else None,r["Property_ID"],r["Source_ID"],
                             result["evidence_grade"],json.dumps(cohort,ensure_ascii=False),r["Temperature_C"],r["Pressure_kPa"],r["Standard_Unit"]))
        for entity in entities:
            if entity not in seen:
                rows.append((entity,prop,"MISSING_DATA","NO_RECORD",None,"","","","","","",""))
    matrix = pd.DataFrame(rows,columns="Entity_ID Property_Name Status Code Numeric_Value Property_ID Source_ID Evidence_Grade Cohort Temperature_C Pressure_kPa Standard_Unit".split())
    if not matrix.empty:
        direction = matrix.Property_Name.map({p: metrics[p]["direction"] for p in selected})
        values = pd.to_numeric(matrix.Numeric_Value)
        order = values.where(direction != "max", -values).where(direction != "min_abs", values.abs())
        matrix = (matrix.assign(_order=order.where(direction != "describe"))
                  .sort_values(["Property_Name","Status","Cohort","_order"],kind="stable")
                  .drop(columns="_order"))
    audit = pd.DataFrame(details,columns=[*props.columns,"Target_Mode","Admitted","Evidence_Grade","Rejection_Code","Explanation","Source_URL","Formulation_Context"])
    matrix["Outcome"] = matrix.Status
    rejected = matrix.Status == "REJECTED"
    matrix.loc[rejected, "Outcome"] = "INSUFFICIENT_EVIDENCE"
    matrix.loc[rejected & matrix.Code.astype(str).str.startswith("L3_", na=False), "Outcome"] = "CONDITION_MISMATCH"
    matrix.loc[matrix.Code == "L1_MISSING_VALUE", "Outcome"] = "MISSING_DATA"
    conflicts = set(audit.loc[audit.Quality_Flag.str.contains("Data_Conflict_Unresolved|Method_Inversion_Conflict",na=False),"Property_ID"])
    matrix["Unresolved_Conflict"] = matrix.Property_ID.isin(conflicts)
    frontier = pareto(matrix,{p: metrics[p]["direction"] for p in selected})
    frontier["Pareto_Mode"] = mode
    objectives = [p for p in selected if metrics[p]["direction"] != "describe"]
    frontier["Pareto_Metrics"] = ", ".join(objectives)
    accepted = matrix[matrix.Status == "ADMITTED"]
    missing = matrix[matrix.Outcome == "MISSING_DATA"]
    quality = matrix[["Entity_ID","Property_Name","Property_ID","Status","Outcome","Evidence_Grade","Code"]]
    summary = [f"# {args.screen}", "",config["scope"],"",f"最低证据等级 {args.evidence}。严格阻断未解决冲突，仅采用来源及记录均经核验的数据。",
               *[f"- {p}：{s}" for p,s in conditions.items()], "",
               f"满足条件的分子 {accepted[accepted.Entity_ID.isin(molecules.index)].Entity_ID.nunique()} 个，研究对象共 {accepted.Entity_ID.nunique()} 个。缺失的对象－指标组合 {len(missing.drop_duplicates(["Entity_ID","Property_Name"]))} 个。",
               "各对象的证据等级、来源、缺口及逐条原因见随附 CSV。"]
    actual = matrix[matrix.Property_ID != ""]
    stats = {
        "Total_Entities": matrix.Entity_ID.nunique(),
        "Entities_With_Any_Admitted_Data": matrix[matrix.Status.isin(["ADMITTED","PERFORMANCE_DISQUALIFIED"])].Entity_ID.nunique(),
        "Entities_With_Complete_Selected_Metrics": int(frontier.Complete_Selected_Metrics.sum()),
        "Entities_With_No_Records": matrix.Entity_ID.nunique() - actual.Entity_ID.nunique(),
        "Entities_With_Rejected_Records": matrix[rejected].Entity_ID.nunique(),
    }
    summary.extend(["", f"Pareto 模式 `{mode}`，参与优化的指标为 {', '.join(objectives)}。",
                    "仅比较各指标测量对象、记录温压与方法分组相同的完整对象。空字段表示条件未报告。局部前沿仅适用于上述指标与已报告条件。",
                    "完整对象须在每项优化指标上有唯一可用取值和条件且无未解决冲突；是否有同条件对照另行判断。",
                    "", "| 对象统计（类别可重叠） | 数量 |","|---|---:|"])
    summary.extend(f"| {key} | {value} |" for key,value in stats.items())
    summary.extend(["","| 结果类别 | 涉及对象 | 对象－指标组合 |","|---|---:|---:|"])
    for outcome in ("MISSING_DATA","INSUFFICIENT_EVIDENCE","CONDITION_MISMATCH","PERFORMANCE_DISQUALIFIED"):
        subset = matrix[matrix.Outcome == outcome]
        summary.append(f"| {outcome} | {subset.Entity_ID.nunique()} | {len(subset.drop_duplicates(['Entity_ID','Property_Name']))} |")
    summary.extend(["", "| 指标 | 满足条件的记录 | 涉及对象 | 缺失对象 |", "|---|---:|---:|---:|"])
    for prop in selected:
        subset = accepted[accepted.Property_Name == prop]
        summary.append(f"| {prop} | {len(subset)} | {subset.Entity_ID.nunique()} | {(missing.Property_Name == prop).sum()} |")
    if not (frontier.Pareto_Status == "NONDOMINATED").any():
        summary.append("当前无法进行可信 Pareto 分析。具体缺口见 pareto_results.csv。")
    if args.screen == "high_voltage" and not (accepted.Property_Name == "Oxidation_Stability").any():
        summary.append("实验氧化稳定性证据不足。")
    if args.export:
        out = manager.export_dir / "stage3_3_screening" / args.screen
        if mode in {"selected_metrics","single_metric"}:
            out = out / mode / "__".join(selected)
        for name,table in [("screening_results",matrix),("admission_details",audit),("missing_data_report",missing),
                           ("evidence_quality_report",quality),("pareto_results",frontier)]:
            write_csv_safe(table,out / f"{name}.csv")
        (out/"screening_summary.md").write_text("\n".join(summary)+"\n",encoding="utf-8")
    return "\n".join(summary), matrix, audit, frontier
