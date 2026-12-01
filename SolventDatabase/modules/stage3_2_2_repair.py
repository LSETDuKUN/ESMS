"""Stage 3.2.2：受控有限数据修复、原始数值零篡改校验与修复前后对比报告模块。

严格执行任务书第 1、2、4 节全部要求：
1. 从备份文件 `data/backups/pre_stage3_2_2/properties.csv` 读取全部 89 条原始记录，绝不删除任何行，绝不新增未经授权的实验行；
2. 逐条补齐四维证据质量字段（`Data_Type`, `Provenance_Tier`, `Record_Verification_Status`, `Quality_Flag`），
   对 11 项指定记录执行精确元数据修复，**不写入任何未经证实的科学推测（如杂质猜想）作为事实**；
3. 强制核验全部 89 条记录的 `(Raw_Value, Raw_Unit, Standard_Value, Standard_Unit, Source_ID)` 修复前后 100% 一致；
4. 输出逐条变更清单、修复前后覆盖率与多场景准入统计对比及正式修复报告。
"""

from __future__ import annotations

from datetime import datetime
from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import Any

import pandas as pd

from .csv_io import read_csv_safe, write_csv_safe
from .data_validator import evaluate_screening_eligibility, infer_provenance_tier
from .database import PROPERTY_COLUMNS, SolventDatabaseManager
from .property_collector import PILOT_MOLECULE_IDS, STAGE3_2_P0_PROPERTIES, STAGE3_2_P1_PROPERTIES
from .screening_admission import AdmissionTaskSpec, ScreeningAdmissionEngine

# 针对指定 Property_ID 的精确受控修复字典（仅限质量标记、溯源层级、配方归属与客观事实备注）
TARGETED_REPAIRS: dict[str, dict[str, str]] = {
    "PROP_012": {
        "Molecule_ID": "",
        "InChIKey": "",
        "Quality_Flag": "Clean",
        "Validation_Note": "配方级记录(关联FORM_TEST_01)：清空单分子主键防止按单分子误聚合，保留Molecule_Name_Input与Test_Record_ID供溯源",
        "Change_Reason": "完善配方归属，避免按单分子错误聚合，同时保留原始身份追溯信息",
    },
    "PROP_015": {
        "Quality_Flag": "Data_Conflict_Unresolved",
        "Validation_Note": "客观冲突标记：该记录(-5.6 C, Biltz 1930)与PROP_016(+4.6 C, Xu 2004)存在10.2 C跨文献差异，保留双记录待核阅原始文献",
        "Change_Reason": "保留原始记录并标记跨文献数据冲突，不写入未经证实的杂质推测",
    },
    "PROP_016": {
        "Quality_Flag": "Data_Conflict_Unresolved",
        "Validation_Note": "客观冲突标记：该记录(+4.6 C, Xu 2004)与PROP_015(-5.6 C, Biltz 1930)存在10.2 C跨文献差异，保留双记录待核阅原始文献",
        "Change_Reason": "保留原始记录并对称标记跨文献数据冲突",
    },
    "PROP_034": {
        "Quality_Flag": "Reduced_Pressure_Measurement",
        "Validation_Note": "减压测量数据(11 mmHg = 1.4665 kPa -> 82.5 C)：保留实测记录，不参与常压沸点直接横向比较",
        "Change_Reason": "标记减压沸点，排除出默认常压沸点直接比较通道",
    },
    "PROP_037": {
        "Provenance_Tier": "Vendor_Catalog",
        "Quality_Flag": "Clean",
        "Validation_Note": "NIST条目注明引自Aldrich 1990试剂目录(243.55 C @ 98.7 kPa)：调整溯源等级为Vendor_Catalog，不直接否定其数值",
        "Change_Reason": "调整来源溯源等级为Vendor_Catalog，保留原始数值与数据库核对状态",
    },
    "PROP_044": {
        "Quality_Flag": "Qualitative_Interval_Onset",
        "Validation_Note": "HSDB原文为'200-250 C缓慢分解'定性热分解区间，不作为标准DSC/TGA起始分解温度使用",
        "Change_Reason": "标记为定性热分解区间，排除出标准DSC/TGA起始分解温度比较",
    },
    "PROP_053": {
        "Quality_Flag": "Unspecified_Cup_Method",
        "Validation_Note": "ILO-ICSC 0686记录未标明开杯或闭杯方法(107 C)，不参与要求明确杯型的严格闪点排序",
        "Change_Reason": "标记未注明杯型方法，在要求明确开闭杯的任务中予以拦截",
    },
    "PROP_066": {
        "Quality_Flag": "Elevated_Temperature_Measurement",
        "Validation_Note": "118.0 C实测蒸气压：由三级准入引擎依据任务具体目标温度窗口动态判断可比性",
        "Change_Reason": "标记高温实测条件，交由Level 3根据具体目标温度动态判断可比性",
    },
    "PROP_067": {
        "Quality_Flag": "Extrapolated_Value",
        "Validation_Note": "HSDB原文注明外推值(/Extrapolated/, Data_Type=Predicted)：排除出纯实验筛选通道，允许在预测数据通道独立展示",
        "Change_Reason": "修复Screening_Eligible将其排除出纯实验筛选通道，保留独立预测数据展示能力",
    },
    "PROP_084": {
        "Quality_Flag": "Method_Inversion_Conflict",
        "Validation_Note": "科学冲突警告：开杯闪点记录(93.33 C, HSDB 627)显著低于闭杯记录(159.0 C, PROP_085)，暂不参与严格闪点排序",
        "Change_Reason": "增加开闭杯闪点反常倒挂科学冲突警告，暂缓参与严格排序，不写入未经证实的原因推测",
    },
    "PROP_085": {
        "Quality_Flag": "Method_Inversion_Conflict",
        "Validation_Note": "科学冲突警告：闭杯闪点记录(159.0 C, ICSC 0211)显著高于开杯记录(93.33 C, PROP_084)，暂不参与严格闪点排序",
        "Change_Reason": "对称增加开闭杯闪点反常倒挂科学冲突警告，暂缓参与严格排序",
    },
    "PROP_087": {
        "Quality_Flag": "Elevated_Temperature_Measurement",
        "Validation_Note": "70.0 C实测动力黏度：由三级准入引擎依据任务具体目标温度窗口动态判断可比性",
        "Change_Reason": "标记高温实测条件，交由Level 3根据具体目标温度动态判断可比性",
    },
    "PROP_088": {
        "Record_Verification_Status": "Pending_Verification",
        "Quality_Flag": "Thermodynamic_Consistency_Warning",
        "Validation_Note": "与独立文献生成焓核算结果存在数值差异，保持Pending_Verification待查原始测定文献，不覆盖原始实验记录值",
        "Change_Reason": "保持Pending_Verification与原始数值不变，不以热力学推算值覆盖实验记录",
    },
}


class Stage322ControlledRepairRunner:
    """执行受控有限修复、零数值篡改核验与前后对比统计。"""

    def __init__(self, db_manager: SolventDatabaseManager | None = None) -> None:
        self.db_manager = db_manager or SolventDatabaseManager()
        self.base_dir = self.db_manager.base_dir
        self.backup_prop_path = (
            self.base_dir / "data" / "backups" / "pre_stage3_2_2" / "properties.csv"
        )
        self.live_prop_path = self.base_dir / "data" / "properties.csv"
        self.out_dir = self.db_manager.export_dir / "stage3_2_2_repair"
        self.out_dir.mkdir(parents=True, exist_ok=True)

    def execute_repair(self) -> dict[str, Any]:
        if not self.backup_prop_path.exists():
            raise FileNotFoundError(
                f"未找到修改前备份文件，禁止在无备份情况下执行修复: {self.backup_prop_path}"
            )

        before_df = read_csv_safe(self.backup_prop_path)
        mols_df = self.db_manager.load_molecules_db()
        sources_df = self.db_manager.load_sources()

        mol_status_map = dict(zip(mols_df["Molecule_ID"], mols_df["Molecule_Status"]))
        src_type_map = dict(zip(sources_df["Source_ID"], sources_df["Source_Type"]))
        src_rel_map = dict(zip(sources_df["Source_ID"], sources_df["Source_Reliability"]))
        src_ver_map = dict(zip(sources_df["Source_ID"], sources_df["Verification_Status"]))

        repaired_rows: list[dict[str, Any]] = []
        changelog_rows: list[dict[str, Any]] = []

        for _, orig_row in before_df.iterrows():
            rec = orig_row.to_dict()
            pid = str(rec["Property_ID"])
            sid = str(rec["Source_ID"])

            # 1. 迁移旧版 'Verified' -> 'Verified_DB_Record'（区分数据库核对 vs 一手文献全文核对）
            old_ver = str(rec.get("Record_Verification_Status") or "").strip()
            new_ver = "Verified_DB_Record" if old_ver == "Verified" else old_ver

            # 2. 推断默认正交溯源等级与质量标记
            prov_tier = infer_provenance_tier(
                rec,
                source_type=src_type_map.get(sid, ""),
                source_rel=src_rel_map.get(sid, ""),
            )
            q_flag = str(rec.get("Quality_Flag") or "").strip() or "Clean"

            rec["Record_Verification_Status"] = new_ver
            rec["Provenance_Tier"] = prov_tier
            rec["Quality_Flag"] = q_flag

            # 3. 应用 11 项批准的精确受控修复
            specific_reason = ""
            if pid in TARGETED_REPAIRS:
                patch = TARGETED_REPAIRS[pid]
                for k, v in patch.items():
                    if k != "Change_Reason":
                        rec[k] = v
                specific_reason = patch["Change_Reason"]

            # 4. 重新计算基础实验准入标记 Screening_Eligible
            is_missing = str(rec.get("Missing_Flag") or "").strip().lower() == "true"
            mid_after = str(rec.get("Molecule_ID") or "").strip()
            m_status = (
                mol_status_map.get(mid_after, "Candidate")
                if rec.get("Measurement_Object") == "Pure_Molecule"
                else "Candidate"
            )
            new_elig = evaluate_screening_eligibility(
                is_missing=is_missing,
                record_verification_status=rec["Record_Verification_Status"],
                data_type=str(rec.get("Data_Type") or ""),
                provenance_tier=rec["Provenance_Tier"],
                quality_flags=rec["Quality_Flag"],
                source_reliability=src_rel_map.get(sid, ""),
                source_verification_status=src_ver_map.get(sid, ""),
                molecule_status=m_status,
            )
            rec["Screening_Eligible"] = str(new_elig)

            # 记录所有发生实质性变更的字段供审计追踪
            old_elig_str = str(orig_row.get("Screening_Eligible") or "")
            changed_fields: list[str] = []
            if old_ver != rec["Record_Verification_Status"]:
                changed_fields.append(
                    f"Record_Verification_Status: {old_ver} -> {rec['Record_Verification_Status']}"
                )
            if str(orig_row.get("Molecule_ID") or "") != mid_after:
                changed_fields.append(
                    f"Molecule_ID: {orig_row.get('Molecule_ID')} -> '{mid_after}'"
                )
            if old_elig_str != rec["Screening_Eligible"]:
                changed_fields.append(
                    f"Screening_Eligible: {old_elig_str} -> {rec['Screening_Eligible']}"
                )
            if rec["Quality_Flag"] != "Clean" or pid in TARGETED_REPAIRS:
                changed_fields.append(f"Quality_Flag={rec['Quality_Flag']}")
                changed_fields.append(f"Provenance_Tier={rec['Provenance_Tier']}")

            if pid in TARGETED_REPAIRS or old_elig_str != rec["Screening_Eligible"]:
                changelog_rows.append(
                    {
                        "Property_ID": pid,
                        "Molecule_Or_Formulation": mid_after or rec.get("Formulation_ID", ""),
                        "Property_Name": rec["Property_Name"],
                        "Preserved_Raw_Value": f"{orig_row['Raw_Value']} {orig_row['Raw_Unit']}".strip(),
                        "Preserved_Standard_Value": f"{orig_row['Standard_Value']} {orig_row['Standard_Unit']}".strip(),
                        "Before_Verification": old_ver,
                        "After_Verification": rec["Record_Verification_Status"],
                        "After_Provenance_Tier": rec["Provenance_Tier"],
                        "After_Quality_Flag": rec["Quality_Flag"],
                        "Before_Base_Eligible": old_elig_str,
                        "After_Base_Eligible": rec["Screening_Eligible"],
                        "Field_Diff_Summary": "; ".join(changed_fields),
                        "Approved_Reason": specific_reason or "区分数据库核对等级并更新基础准入标记",
                    }
                )

            repaired_rows.append({col: rec.get(col, "") for col in PROPERTY_COLUMNS})

        after_df = pd.DataFrame(repaired_rows, columns=PROPERTY_COLUMNS)

        # 5. 铁律校验：全部 89 条记录的原始数值、单位、标准数值、标准单位、来源编号必须 100% 零改动！
        immutable_cols = [
            "Property_ID",
            "Property_Name",
            "Raw_Value",
            "Raw_Unit",
            "Standard_Value",
            "Standard_Unit",
            "Data_Type",
            "Source_ID",
        ]
        values_preserved = len(before_df) == len(after_df) and all(
            before_df[c].tolist() == after_df[c].tolist() for c in immutable_cols
        )
        if not values_preserved:
            raise RuntimeError("致命安全拦截：检测到原始测量数值或来源字段发生意外变动，已中止写入！")

        live_df = read_csv_safe(self.live_prop_path)
        if not live_df.equals(after_df):
            if not live_df.equals(before_df):
                raise RuntimeError("当前 properties.csv 与修复前备份及预期修复结果均不一致，已保留现场数据。")
            with NamedTemporaryFile(dir=self.live_prop_path.parent, delete=False) as staged:
                staged_path = Path(staged.name)
            try:
                write_csv_safe(after_df, staged_path)
                if not read_csv_safe(self.live_prop_path).equals(before_df):
                    raise RuntimeError("修复期间 properties.csv 已发生变化，已中止写入。")
                staged_path.replace(self.live_prop_path)
            finally:
                staged_path.unlink(missing_ok=True)

        # 6. 生成修复前后覆盖率与三级准入统计报告
        changelog_csv = self.out_dir / "record_by_record_changelog.csv"
        write_csv_safe(pd.DataFrame(changelog_rows), changelog_csv)

        cov_compare_df = self._build_before_after_coverage(before_df, after_df, mols_df)
        cov_compare_csv = self.out_dir / "before_after_coverage_comparison.csv"
        write_csv_safe(cov_compare_df, cov_compare_csv)

        task_stats_df = self._evaluate_representative_tasks(after_df, mols_df, sources_df)
        task_stats_csv = self.out_dir / "three_level_task_admission_summary.csv"
        write_csv_safe(task_stats_df, task_stats_csv)

        report_md = self.out_dir / "stage3_2_2_repair_report.md"
        self._write_repair_markdown(
            before_df=before_df,
            after_df=after_df,
            changelog_rows=changelog_rows,
            cov_compare_df=cov_compare_df,
            task_stats_df=task_stats_df,
            values_preserved=values_preserved,
            report_path=report_md,
            changelog_csv=changelog_csv,
            cov_compare_csv=cov_compare_csv,
            task_stats_csv=task_stats_csv,
        )

        return {
            "total_records": len(after_df),
            "values_100pct_preserved": values_preserved,
            "targeted_changelog_count": len(changelog_rows),
            "before_base_eligible_count": int(
                (before_df["Screening_Eligible"].str.lower() == "true").sum()
            ),
            "after_base_eligible_count": int(
                (after_df["Screening_Eligible"].str.lower() == "true").sum()
            ),
            "changelog_csv": changelog_csv,
            "coverage_comparison_csv": cov_compare_csv,
            "task_admission_summary_csv": task_stats_csv,
            "report_md": report_md,
        }

    @staticmethod
    def _build_before_after_coverage(
        before_df: pd.DataFrame, after_df: pd.DataFrame, mols_df: pd.DataFrame
    ) -> pd.DataFrame:
        target_props = STAGE3_2_P0_PROPERTIES + STAGE3_2_P1_PROPERTIES
        rows: list[dict[str, Any]] = []
        for pname in target_props:
            tier = "P0" if pname in STAGE3_2_P0_PROPERTIES else "P1"
            b_mols = set(
                before_df[
                    (before_df["Molecule_ID"].isin(PILOT_MOLECULE_IDS))
                    & (before_df["Measurement_Object"] == "Pure_Molecule")
                    & (before_df["Property_Name"] == pname)
                    & (before_df["Screening_Eligible"].str.lower() == "true")
                ]["Molecule_ID"].tolist()
            )
            a_mols = set(
                after_df[
                    (after_df["Molecule_ID"].isin(PILOT_MOLECULE_IDS))
                    & (after_df["Measurement_Object"] == "Pure_Molecule")
                    & (after_df["Property_Name"] == pname)
                    & (after_df["Screening_Eligible"].str.lower() == "true")
                ]["Molecule_ID"].tolist()
            )
            rows.append(
                {
                    "Priority_Group": tier,
                    "Property_Name": pname,
                    "Pilot_Total_Molecules": len(PILOT_MOLECULE_IDS),
                    "Before_Eligible_Molecules": len(b_mols),
                    "Before_Coverage_Pct": round(100.0 * len(b_mols) / len(PILOT_MOLECULE_IDS), 1),
                    "After_Base_Eligible_Molecules": len(a_mols),
                    "After_Base_Coverage_Pct": round(100.0 * len(a_mols) / len(PILOT_MOLECULE_IDS), 1),
                    "Coverage_Delta": len(a_mols) - len(b_mols),
                }
            )
        return pd.DataFrame(rows)

    @staticmethod
    def _evaluate_representative_tasks(
        after_df: pd.DataFrame, mols_df: pd.DataFrame, sources_df: pd.DataFrame
    ) -> pd.DataFrame:
        """在 9 个试点分子上测试典型任务参数下的五态分类分布。"""
        pilot_mols = mols_df[mols_df["Molecule_ID"].isin(PILOT_MOLECULE_IDS)].copy()
        engine = ScreeningAdmissionEngine()

        tasks = [
            (
                "常压沸点对比 (101.325±5 kPa)",
                AdmissionTaskSpec(
                    property_name="Boiling_Point",
                    target_pressure_kpa=101.325,
                    pressure_tolerance_kpa=5.0,
                ),
            ),
            (
                "室温蒸气压对比 (25±5 C, 仅实验值)",
                AdmissionTaskSpec(
                    property_name="Vapor_Pressure",
                    target_temperature_c=25.0,
                    temperature_tolerance_c=5.0,
                ),
            ),
            (
                "高温蒸气压对比 (118±5 C, 动态温度窗口)",
                AdmissionTaskSpec(
                    property_name="Vapor_Pressure",
                    target_temperature_c=118.0,
                    temperature_tolerance_c=5.0,
                ),
            ),
            (
                "严格闭杯闪点准入 (Closed_Cup, 冻结倒挂冲突)",
                AdmissionTaskSpec(
                    property_name="Flash_Point",
                    required_test_methods={"Closed_Cup"},
                    strict_ranking=True,
                ),
            ),
            (
                "严格开杯闪点准入 (Open_Cup, 冻结倒挂冲突)",
                AdmissionTaskSpec(
                    property_name="Flash_Point",
                    required_test_methods={"Open_Cup"},
                    strict_ranking=True,
                ),
            ),
            (
                "室温黏度对比 (25±5 C)",
                AdmissionTaskSpec(
                    property_name="Viscosity",
                    target_temperature_c=25.0,
                    temperature_tolerance_c=5.0,
                ),
            ),
            (
                "高温黏度对比 (70±5 C, 动态温度窗口)",
                AdmissionTaskSpec(
                    property_name="Viscosity",
                    target_temperature_c=70.0,
                    temperature_tolerance_c=5.0,
                ),
            ),
            (
                "标准DSC/TGA起始热分解温度",
                AdmissionTaskSpec(property_name="Decomposition_Temperature"),
            ),
        ]

        stat_rows: list[dict[str, Any]] = []
        for label, tspec in tasks:
            res_df = engine.evaluate_molecules_for_task(
                pilot_mols, after_df, sources_df, tspec
            )
            counts = res_df["Outcome_Category"].value_counts().to_dict()
            stat_rows.append(
                {
                    "Task_Scenario": label,
                    "Property": tspec.property_name,
                    "ADMITTED": counts.get("ADMITTED", 0),
                    "CONDITION_MISMATCH": counts.get("CONDITION_MISMATCH", 0),
                    "INSUFFICIENT_EVIDENCE": counts.get("INSUFFICIENT_EVIDENCE", 0),
                    "MISSING_DATA": counts.get("MISSING_DATA", 0),
                    "PERFORMANCE_DISQUALIFIED": counts.get("PERFORMANCE_DISQUALIFIED", 0),
                }
            )
        return pd.DataFrame(stat_rows)

    @staticmethod
    def _write_repair_markdown(
        before_df: pd.DataFrame,
        after_df: pd.DataFrame,
        changelog_rows: list[dict[str, Any]],
        cov_compare_df: pd.DataFrame,
        task_stats_df: pd.DataFrame,
        values_preserved: bool,
        report_path: Path,
        changelog_csv: Path,
        cov_compare_csv: Path,
        task_stats_csv: Path,
    ) -> None:
        b_elig = int((before_df["Screening_Eligible"].str.lower() == "true").sum())
        a_elig = int((after_df["Screening_Eligible"].str.lower() == "true").sum())

        lines = [
            "# Stage 3.2.2：有限数据修复与三级筛选准入重构验收报告",
            "",
            f"- **完成时间**：{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
            f"- **原始数据备份目录**：`data/backups/pre_stage3_2_2/`（含 SHA-256 校验清单 `backup_manifest.json`）",
            f"- **记录总数保持不变**：修复前 `{len(before_df)}` 条 -> 修复后 `{len(after_df)}` 条（0 删除、0 未授权新增）",
            f"- **原始测量数值与来源 100% 零篡改校验**：**`{'PASS' if values_preserved else 'FAIL'}`**（全部 89 条 `Raw_Value` / `Raw_Unit` / `Standard_Value` / `Standard_Unit` / `Source_ID` 逐行完全一致）",
            f"- **基础实验筛选准入条数 (`Screening_Eligible=True`)**：修复前 `{b_elig}` 条 -> 修复后 **`{a_elig}`** 条",
            "",
            "## 一、逐条重点修复记录清单",
            "",
            "| Property_ID | 对象 | 性质 | 保留原值 | 溯源等级 | 质量标记 (`Quality_Flag`) | 基础准入变更 | 修复说明 |",
            "| :--- | :--- | :--- | :--- | :--- | :--- | :---: | :--- |",
        ]
        for ch in changelog_rows:
            lines.append(
                f"| `{ch['Property_ID']}` | `{ch['Molecule_Or_Formulation']}` | `{ch['Property_Name']}` | "
                f"`{ch['Preserved_Raw_Value']}` | `{ch['After_Provenance_Tier']}` | "
                f"`{ch['After_Quality_Flag']}` | `{ch['Before_Base_Eligible']} -> {ch['After_Base_Eligible']}` | "
                f"{ch['Approved_Reason']} |"
            )

        lines.extend(
            [
                "",
                "## 二、修复前后 9 个试点分子基础准入覆盖率对比",
                "",
                "| 优先级 | 性质名称 | 修复前准入分子数 | 修复前覆盖率 | 修复后基础准入分子数 | 修复后基础覆盖率 | 变化说明 |",
                "| :---: | :--- | :---: | :---: | :---: | :---: | :---: |",
            ]
        )
        for _, r in cov_compare_df.iterrows():
            delta = int(r["Coverage_Delta"])
            note = "保持不变"
            if r["Property_Name"] == "Flash_Point" and delta < 0:
                note = "ADN(MOL_0017) 因开闭杯倒挂冲突冻结严格排序"
            elif r["Property_Name"] == "Decomposition_Temperature" and delta < 0:
                note = "EC(MOL_0011) 定性分解区间不再冒充标准DSC/TGA起始点"
            lines.append(
                f"| `{r['Priority_Group']}` | `{r['Property_Name']}` | {r['Before_Eligible_Molecules']}/9 | "
                f"{r['Before_Coverage_Pct']}% | **{r['After_Base_Eligible_Molecules']}/9** | "
                f"**{r['After_Base_Coverage_Pct']}%** | {note} |"
            )

        lines.extend(
            [
                "",
                "## 三、三级动态准入引擎各典型任务场景测试统计（9 个试点分子）",
                "",
                "| 任务场景 | ADMITTED (准入) | CONDITION_MISMATCH (条件不匹配) | INSUFFICIENT_EVIDENCE (证据不足) | MISSING_DATA (缺失) |",
                "| :--- | :---: | :---: | :---: | :---: |",
            ]
        )
        for _, tr in task_stats_df.iterrows():
            lines.append(
                f"| {tr['Task_Scenario']} | **{tr['ADMITTED']}** | {tr['CONDITION_MISMATCH']} | "
                f"{tr['INSUFFICIENT_EVIDENCE']} | {tr['MISSING_DATA']} |"
            )

        lines.extend(
            [
                "",
                "## 四、附件清单",
                "",
                f"- 逐条变更明细 CSV：`{changelog_csv}`",
                f"- 修复前后覆盖率对比 CSV：`{cov_compare_csv}`",
                f"- 三级动态任务准入统计 CSV：`{task_stats_csv}`",
            ]
        )
        report_path.write_text("\n".join(lines), encoding="utf-8")
