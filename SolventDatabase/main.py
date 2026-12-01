"""面向锂金属电池电解液的分子数据库——命令行工具 (Stage 1 & Stage 1.5 PubChem Collector)。

支持常用操作模式：
1. 查询已入库分子（按名称/别名/CAS/编号/官能团/多目标标签）:
   python main.py --name "Diethyl ethylphosphonate"
   python main.py -q "DEEP"
   python main.py --group "Ether"
   python main.py --target "Flame_Retardant"
2. 查看当前分子库全表概览:
   python main.py --list
3. 本地单分子 SMILES 试算或新增入库:
   python main.py --smiles "COP(=O)(OC)OC" --name "Trimethyl phosphate"
   python main.py --add --smiles "COP(=O)(OC)OC" --name "Trimethyl phosphate" --aliases "TMP" --cas "512-56-1" --targets "Flame_Retardant; High_Temperature"
4. PubChem 在线单分子检索（仅预览或确认入库）:
   python main.py --pubchem-search "Trimethyl phosphate" --cas "512-56-1"
   python main.py --pubchem-search "Trimethyl phosphate" --cas "512-56-1" --targets "Flame_Retardant" --update-db
5. PubChem 候选清单批量检索与五类核验报告生成:
   python main.py --pubchem-batch --input data/candidate_list.csv
   python main.py --pubchem-batch --input data/candidate_list.csv --update-db
6. 本地 CSV 批量解析去重与报表导出:
   python main.py --batch --input data/test_records.csv --update-db
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd

from modules import (
    PropertyCollectionManager,
    PubChemImportPipeline,
    PubChemMoleculeSearcher,
    SolventDatabaseManager,
    Stage2DescriptorPipeline,
    Stage321ReadOnlyAuditor,
    Stage322ControlledRepairRunner,
    calculate_descriptors,
    identify_functional_groups,
    parse_molecule,
    search_similar_molecules,
    validate_record,
    verify_rule_examples,
    write_csv_safe,
)


def _print_molecule_card(manager: SolventDatabaseManager, mol: pd.Series | dict[str, Any]) -> None:
    """以清晰卡片格式打印单个已入库分子的完整档案，严格区分纯溶剂性质与电解液配方性质。"""
    print("=" * 76)
    cid_badge = f" (PubChem CID: {mol['PubChem_CID']})" if mol.get("PubChem_CID") else ""
    status_badge = mol.get("Molecule_Status") or "Candidate"
    print(f"[{mol['Molecule_ID']}] {mol['Name']}{cid_badge}  |  筛选角色: [{status_badge}]")
    print("-" * 76)
    print(f"  别名 (Aliases)   : {mol['Aliases'] or '（无）'}")
    print(f"  CAS 号           : {mol['CAS'] or '（未录入）'}")
    print(f"  多目标标签       : {mol.get('Target_Tags') or '（未标注）'}")
    print(f"  分子式           : {mol['Formula']}")
    print(f"  原始输入 SMILES  : {mol.get('Raw_SMILES') or mol['SMILES']}")
    print(f"  规范化 SMILES    : {mol['SMILES']}")
    print(f"  InChIKey         : {mol['InChIKey']}")
    print(f"  结构特征检查     : {mol.get('Structure_Flags') or 'Neutral_Single_Component'}")
    print(
        f"  来源追溯         : Source={mol.get('Source_ID') or 'SRC_LOCAL'} | "
        f"Origin={mol['Record_Origin']} | 状态={mol['Validation_Status']}"
    )
    if mol.get("Notes"):
        print(f"  备注             : {mol['Notes']}")

    print("\n  [基础结构描述符 (本地 RDKit 统一计算)]")
    exact_m = f"  |  Exact_Mass = {mol['Exact_Mass']}" if mol.get("Exact_Mass") else ""
    print(
        f"    分子量 (MW) = {mol['Molecular_Weight']}{exact_m}\n"
        f"    TPSA = {mol['TPSA']} Å²  |  RDKit_Crippen_LogP = {mol['RDKit_Crippen_LogP']}"
    )
    print(
        f"    HBD = {mol['HBD']}  |  HBA = {mol['HBA']}  |  可旋转键 = {mol['Rotatable_Bonds']}  |  "
        f"重原子数 = {mol['Heavy_Atom_Count']}"
    )
    print(
        f"    总环数 = {mol['Ring_Count']}  |  芳香环数 = {mol['Aromatic_Ring_Count']}  |  "
        f"Fraction Csp3 = {mol['Fraction_Csp3']}  |  复杂度 BertzCT = {mol['Bertz_CT']}"
    )

    print("\n  [官能团分类与规则追溯]")
    print(f"    类别标签 : {mol['Functional_Groups']}")
    print(f"    命中规则 : {mol['Matched_Rule_IDs']}")

    props = manager.get_molecule_properties_detail(str(mol["InChIKey"]))
    if props.empty:
        print("\n  [关联物性与电化学记录 (properties.csv)]")
        print("    （暂无已录入的实验/预测/计算物性记录）")
    else:
        pure_props = props[props["Measurement_Object"] == "Pure_Molecule"]
        form_props = props[props["Measurement_Object"] != "Pure_Molecule"]

        def _render_prop_line(p: pd.Series) -> None:
            is_missing = str(p["Missing_Flag"]).lower() == "true"
            ver_flag = str(p.get("Source_Verification", ""))
            mock_warn = " [MOCK/DEMO测试数据]" if "Mock" in ver_flag else ""
            unc_info = (
                f" ± {p['Uncertainty']} ({p['Uncertainty_Type'] or '未注明误差类型'})"
                if p.get("Uncertainty")
                else ""
            )
            form_tag = (
                f" [配方: {p['Formulation_ID']} - {p.get('Formulation_Name', '')}]"
                if p.get("Formulation_ID")
                else ""
            )
            if is_missing:
                val_str = "<缺失/证据不足（未填充）>"
            else:
                raw_info = (
                    f" (原值: {p['Raw_Value']} {p['Raw_Unit']})"
                    if str(p["Raw_Unit"]) != str(p["Standard_Unit"])
                    else ""
                )
                val_str = f"{p['Standard_Value']} {p['Standard_Unit']}{unc_info}{raw_info}"

            rec_ver = str(p.get("Record_Verification_Status", ""))
            prov_tier = str(p.get("Provenance_Tier", ""))
            q_flag = str(p.get("Quality_Flag", ""))
            dtype = str(p.get("Data_Type", ""))
            elig = str(p.get("Screening_Eligible", "")).lower() == "true"
            if elig:
                gate_tag = "[基础实验准入]"
            elif rec_ver == "Mock_Excluded":
                gate_tag = "[MOCK隔离]"
            elif rec_ver == "Pending_Verification":
                gate_tag = "[待核验暂缓]"
            elif dtype == "Predicted":
                gate_tag = "[预测数据独立展示]"
            elif q_flag and q_flag != "Clean":
                gate_tag = "[证据冻结/条件受限]"
            else:
                gate_tag = "[非实验准入]"

            flag_str = f" | 质量标记: {q_flag}" if q_flag and q_flag != "Clean" else ""
            prov_str = f" [{prov_tier}]" if prov_tier else ""

            print(
                f"    - [{dtype}]{gate_tag}{form_tag} {p['Property_Name']}: {val_str} "
                f"| 方法/条件: {p.get('Test_Method') or p['Measurement_Condition'] or '未注明'}"
                f"{flag_str} "
                f"| 来源: {p['Source_ID']}{prov_str} ({p.get('External_Record_ID') or p['Source_Name']})"
            )

        print("\n  [1. 纯物质单分子物性记录 (Measurement_Object = Pure_Molecule)]")
        if pure_props.empty:
            print("    （无纯物质物性记录）")
        else:
            for _, p in pure_props.iterrows():
                _render_prop_line(p)

        if not form_props.empty:
            print("\n  [2. 参与的电解液配方/界面体系记录 (非单分子固有性质！)]")
            for _, p in form_props.iterrows():
                _render_prop_line(p)
    print("=" * 76)


def query_database_cli(
    manager: SolventDatabaseManager,
    keyword: str = "",
    cas: str = "",
    group_or_rule: str = "",
    target_tag: str = "",
    molecule_status: str = "",
    list_all: bool = False,
) -> int:
    """执行本地数据库查询或全库列表展示。"""
    db_df = manager.load_molecules_db()
    if db_df.empty:
        print(
            "[提示] 当前主表 data/molecules.csv 为空！\n"
            "请先运行以下命令初始化入库测试集：\n"
            "  .\\.venv\\Scripts\\python.exe main.py --batch --update-db"
        )
        return 1

    if list_all and not (keyword or cas or group_or_rule or target_tag or molecule_status):
        print(f"当前分子库共收录 {len(db_df)} 个唯一分子：")
        cols = [
            "Molecule_ID",
            "Name",
            "Molecule_Status",
            "CAS",
            "Formula",
            "Molecular_Weight",
            "TPSA",
            "Matched_Rule_IDs",
            "Target_Tags",
        ]
        print(db_df[cols].to_string(index=False))
        return 0

    matched = manager.search_molecules(
        keyword=keyword,
        cas=cas,
        group_or_rule=group_or_rule,
        target_tag=target_tag,
        molecule_status=molecule_status,
    )
    if matched.empty:
        conds = [
            f"关键词='{keyword}'" if keyword else "",
            f"CAS='{cas}'" if cas else "",
            f"类别/规则='{group_or_rule}'" if group_or_rule else "",
            f"目标标签='{target_tag}'" if target_tag else "",
            f"筛选角色='{molecule_status}'" if molecule_status else "",
        ]
        cond_str = ", ".join(c for c in conds if c)
        print(f"[本地库未找到匹配分子] 查询条件: {cond_str}")
        print(
            "提示：可使用 `--list` 查看本地全库，或使用 `--pubchem-search \"名称\"` 在线检索 PubChem。"
        )
        return 0

    print(f"共找到 {len(matched)} 条匹配分子记录：")
    for _, row in matched.iterrows():
        _print_molecule_card(manager, row)
    return 0


def inspect_single_smiles(smiles: str, name: str = "") -> int:
    """命令行单分子快速试算（不写入数据库）。"""
    record = {"Name": name, "Raw_SMILES": smiles, "SMILES": smiles}
    validation = validate_record(record)
    if not validation["is_valid"]:
        print(f"[错误] 分子校验未通过: {validation['errors']}")
        return 1

    parsed = parse_molecule(record)
    descriptors = calculate_descriptors(parsed["Canonical_SMILES"])
    fg_result = identify_functional_groups(parsed["Canonical_SMILES"])

    output = {
        "Mode": "单分子本地即时试算（未写入数据库；如需入库请加 --add 参数）",
        "Identity": {
            "Name": parsed["Name"],
            "Raw_SMILES": parsed["Raw_SMILES"],
            "Canonical_SMILES": parsed["Canonical_SMILES"],
            "Formula": parsed["Formula"],
            "InChIKey": parsed["InChIKey"],
            "Structure_Flags": parsed["Structure_Flags"],
        },
        "Descriptors_RDKit": {
            k: v for k, v in descriptors.items() if k not in {"is_valid", "error"}
        },
        "Functional_Groups": {
            "Categories": fg_result["matched_categories"],
            "Labels_ZH": fg_result["matched_labels_zh"],
            "Matched_Rule_IDs": fg_result["matched_rule_ids"],
            "Trace_Summary": fg_result["trace_summary"],
        },
    }
    print(json.dumps(output, ensure_ascii=False, indent=2))
    return 0


def add_molecule_cli(
    manager: SolventDatabaseManager,
    smiles: str,
    name: str,
    aliases: str = "",
    cas: str = "",
    target_tags: str = "",
    notes: str = "",
) -> int:
    """通过命令行单条新增或归并分子至 data/molecules.csv。"""
    if not smiles.strip():
        print("[错误] 使用 --add 新增分子时必须提供 --smiles 参数！")
        return 1
    if not name.strip():
        print("[错误] 使用 --add 新增分子时请提供 --name 分子名称！")
        return 1

    res = manager.add_single_molecule_to_db(
        smiles=smiles,
        name=name,
        aliases=aliases,
        cas=cas,
        target_tags=target_tags,
        notes=notes,
    )
    if not res["success"]:
        print(f"[入库失败] 校验错误: {res['errors']}")
        return 1

    if res["is_new"]:
        print(f"[新增成功] 已写入 data/molecules.csv ({res['record']['Molecule_ID']})：")
    else:
        print(
            f"[查重归并] 库中已存在相同完整 InChIKey ({res['record']['InChIKey']})，"
            f"未重复建行，已将别名与目标标签合并至 {res['record']['Molecule_ID']}："
        )
    for ve in res.get("variant_events", []):
        print(
            f"  [结构变体提醒] 该分子与 {ve['Related_Molecule_IDs']} 共享相同二维连接骨架，"
            f"但属于 {ve['Variant_Kind']}，已作为独立记录保留！"
        )
    for w in res["warnings"]:
        print(f"  [提示] {w}")
    _print_molecule_card(manager, res["record"])
    return 0


def pubchem_single_cli(
    manager: SolventDatabaseManager,
    query_name: str,
    cas: str = "",
    preferred_cid: str = "",
    target_tags: str = "",
    notes: str = "",
    commit_to_db: bool = False,
) -> int:
    """在线检索单个 PubChem 分子，由 RDKit 重算描述符，可选写入本地分子库。"""
    searcher = PubChemMoleculeSearcher()
    candidate = {
        "Candidate_ID": "CLI_PUBCHEM",
        "Name": query_name,
        "CAS": cas,
        "Preferred_CID": preferred_cid,
        "Target_Tags": target_tags,
        "Notes": notes,
    }
    res = searcher.search_candidate(candidate)
    status = res["status"]

    if status == "not_found":
        print(f"[PubChem 未找到] 检索词: Name={query_name!r}, CAS={cas!r}")
        return 1
    if status == "failed":
        print(f"[PubChem 检索失败] {res['Error']}")
        return 1
    if status == "ambiguous":
        print(f"[待人工确认] {res['Reason']}")
        print("前序候选 CID 预览：")
        for p in res["Candidates_Preview"]:
            print(
                f"  - CID {p['CID']}: {p['Title'] or p['IUPACName']} | "
                f"Formula={p['MolecularFormula']} | SMILES={p['PubChem_SMILES']}"
            )
        print("提示：确认目标后，可附加 `--cid <唯一CID>` 重新执行。")
        return 0

    pub_rec = res["PubChem_Record"]
    parsed = res["Parsed"]
    desc = calculate_descriptors(parsed["Canonical_SMILES"])
    fg = identify_functional_groups(parsed["Canonical_SMILES"])

    if not commit_to_db:
        preview = {
            "Mode": "PubChem 在线检索预览（未写入数据库；确认入库请附加 --update-db）",
            "PubChem_Identity": {
                "CID": pub_rec["CID"],
                "Title": pub_rec["Title"],
                "IUPACName": pub_rec["IUPACName"],
                "PubChem_SMILES": pub_rec["PubChem_SMILES"],
                "PubChem_URL": pub_rec["PubChem_URL"],
                "Retrieved_At_UTC": pub_rec["Retrieved_At_UTC"],
                "Matched_By": res["Matched_By"],
            },
            "Local_Parsed_Identity": {
                "Name": parsed["Name"],
                "Aliases": parsed["Aliases"],
                "CAS": parsed["CAS"],
                "Canonical_SMILES": parsed["Canonical_SMILES"],
                "Formula": parsed["Formula"],
                "InChIKey": parsed["InChIKey"],
                "Structure_Flags": parsed["Structure_Flags"],
            },
            "RDKit_Recalculated_Descriptors": {
                k: v for k, v in desc.items() if k not in {"is_valid", "error"}
            },
            "Functional_Groups": fg["trace_summary"],
        }
        print(json.dumps(preview, ensure_ascii=False, indent=2))
        return 0

    src_id = manager.register_source(
        source_name="PubChem Compound Database (PUG REST API)",
        source_type="Database_API",
        doi_or_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug",
        raw_location=f"PubChem CID {pub_rec['CID']}",
        notes="外部数据库获取分子身份，本地RDKit重算描述符",
    )
    add_res = manager.add_single_molecule_to_db(
        smiles=parsed["Raw_SMILES"],
        name=parsed["Name"],
        aliases=parsed["Aliases_Str"],
        cas=parsed["CAS"],
        pubchem_cid=str(pub_rec["CID"]),
        target_tags=target_tags,
        source_id=src_id,
        origin_id=f"PubChem_CID:{pub_rec['CID']}",
        notes=notes,
    )
    if not add_res["success"]:
        print(f"[入库失败] {add_res['errors']}")
        return 1
    action_label = "新增入库" if add_res["is_new"] else "与已有分子去重合并"
    print(f"[PubChem {action_label}成功] 来源编号={src_id}，检索时间={pub_rec['Retrieved_At_UTC']}")
    _print_molecule_card(manager, add_res["record"])
    return 0


def run_pubchem_batch_cli(
    manager: SolventDatabaseManager,
    candidate_csv: Path,
    commit_to_db: bool = False,
) -> int:
    """执行候选名单 PubChem 批量检索流水线并输出五张核验报告。"""
    pipeline = PubChemImportPipeline(db_manager=manager)
    summary = pipeline.run_from_candidates_csv(
        candidate_csv=candidate_csv,
        commit_to_db=commit_to_db,
    )
    print("=" * 76)
    print("PubChem Collector 批量检索与质量核验摘要")
    print("=" * 76)
    print(f"候选清单文件         : {candidate_csv}")
    print(f"数据来源注册编号     : {summary['source_id']}")
    print(f"是否写入主库         : {'是 (已更新 data/molecules.csv)' if commit_to_db else '否 (仅预演生成核验报告，加 --update-db 可正式入库)'}")
    print("-" * 76)
    print(f"处理候选记录总数     : {summary['total_candidates']}")
    print(f"  1. 新增唯一分子    : {summary['added_count']}")
    print(f"  2. 重复或变体记录  : {summary['duplicate_count']}")
    print(f"  3. 多候选待人工确认: {summary['ambiguous_count']}")
    print(f"  4. 未找到记录      : {summary['not_found_count']}")
    print(f"  5. 获取或校验失败  : {summary['failed_count']}")
    print(f"当前唯一分子库总规模 : {summary['total_db_molecules']}")
    print("\n[五类导出报告路径]")
    for k, p in summary["report_files"].items():
        print(f"  - {k:<12}: {p}")
    print("=" * 76)
    return 0


def run_batch_pipeline(
    input_csv: Path,
    update_main_db: bool = False,
) -> int:
    """运行本地 CSV 批量读取 -> 结构解析 -> 描述符计算 -> 去重 -> 性质关联 -> 导出流水线。"""
    base_dir = Path(__file__).resolve().parent
    manager = SolventDatabaseManager(base_dir=base_dir)

    rule_issues = verify_rule_examples(base_dir / "config" / "functional_groups.yaml")
    if rule_issues:
        print(f"[告警] 官能团规则自检发现异常: {rule_issues}")
        return 1

    molecules_df, merge_events, rejected = manager.ingest_molecule_records(input_csv)
    properties_df, prop_issues = manager.validate_and_link_properties()
    overview_df = manager.build_property_overview(molecules_df, properties_df)

    export_mol_path = manager.export_dir / "parsed_molecules_export.csv"
    export_prop_path = manager.export_dir / "validated_properties_export.csv"
    export_overview_path = manager.export_dir / "molecule_property_overview.csv"

    write_csv_safe(molecules_df, export_mol_path)
    write_csv_safe(properties_df, export_prop_path)
    write_csv_safe(overview_df, export_overview_path)

    if update_main_db:
        main_mol_path = manager.data_dir / "molecules.csv"
        write_csv_safe(molecules_df, main_mol_path)
        print(f"[更新] 已同步写入主表: {main_mol_path}")

    print("=" * 76)
    print("SolventDatabase 本地批量流水线运行摘要")
    print("=" * 76)
    print(f"输入文件           : {input_csv}")
    print(f"官能团规则自检     : 通过 (12 条规则正反例 0 冲突)")
    print(f"输入分子记录总数   : {len(molecules_df) + len(merge_events) + len(rejected)}")
    print(f"唯一分子入库数量   : {len(molecules_df)} (基于 27 位 InChIKey 去重)")
    print(f"同构异名合并次数   : {len(merge_events)}")
    print(f"同骨架立体/电荷变体: {len(manager.registry.variant_events)}")
    print(f"结构非法拒绝记录   : {len(rejected)}")
    print(f"有效性质记录条数   : {len(properties_df)} (异常拒绝: {len(prop_issues)})")

    if merge_events:
        print("\n[去重与别名合并记录]")
        for ev in merge_events:
            print(
                f"  - {ev['Incoming_Origin']} ({ev['Merged_Name']}, Raw_SMILES={ev['Incoming_Raw_SMILES']}) "
                f"-> 合并至 {ev['Target_Molecule_ID']} ({ev['Primary_Name']}) | "
                f"当前别名: {ev['Merged_Aliases']}"
            )

    print("\n[唯一分子与描述符/规则追溯一览]")
    display_cols = [
        "Molecule_ID",
        "Name",
        "Formula",
        "Molecular_Weight",
        "TPSA",
        "RDKit_Crippen_LogP",
        "Matched_Rule_IDs",
        "Target_Tags",
    ]
    print(molecules_df[display_cols].to_string(index=False))

    print("\n[导出文件]")
    print(f"  1. 唯一分子与描述符表 : {export_mol_path}")
    print(f"  2. 标准化性质记录表   : {export_prop_path}")
    print(f"  3. 多源性质与缺失审计 : {export_overview_path}")
    print("=" * 76)
    return 0


def run_stage2_cli(
    manager: SolventDatabaseManager,
    scaler_method: str = "StandardScaler",
    compute_3d_volume: bool = True,
    dry_run: bool = False,
) -> int:
    """运行阶段二：全库描述符批量计算、官能团核验、Morgan 指纹生成、标准化及质量验收。"""
    pipeline = Stage2DescriptorPipeline(db_manager=manager)
    qa = pipeline.run(
        scaler_method=scaler_method,
        compute_3d_volume=compute_3d_volume,
        write_back_db=not dry_run,
    )
    print("=" * 76)
    print("阶段二 (Stage 2)：分子描述符、官能团、分子指纹与标准化验收摘要")
    print("=" * 76)
    print(f"总体质量验收结论   : {'PASS (全部五项检查通过)' if qa['all_passed'] else 'FAIL (请查看报告详情)'}")
    print(f"处理唯一分子总数   : {qa['total_molecules']}")
    print(f"计算失败分子数     : {len(qa['failed_molecules'])}")
    print(f"核心2D描述符覆盖率 : {qa['core_2d_coverage_pct']}% (共 12 项核心指标)")
    if compute_3d_volume:
        print(f"扩展3D体积覆盖率   : {qa['vol_3d_coverage_pct']}% (RDKit_VdW_Volume_3D, Å³)")
    print(f"标准化方法         : {scaler_method}")
    print(f"零方差常数特征     : {qa['zero_variance_features'] or '无'}")
    print(f"|Z|>3.0 统计极端项 : {qa['zscore_outliers'] or '无'}")
    print(f"跨五表追溯一致性   : {'100% 对齐通过' if qa['traceability_passed'] else '异常'}")
    print("\n[阶段二分层数据集与报告路径]")
    for k, p in qa["output_paths"].items():
        print(f"  - {k:<24}: {p}")
    print("=" * 76)
    return 0 if qa["all_passed"] else 1


def run_similarity_cli(
    manager: SolventDatabaseManager,
    query_target: str,
    top_k: int = 5,
) -> int:
    """基于 Morgan Fingerprint (ECFP4, 2048 bits) 检索分子库中最相似的候选分子。"""
    db_df = manager.load_molecules_db()
    if db_df.empty:
        print("[提示] 当前分子库为空，无法执行相似性检索。")
        return 1

    # 先尝试在库内按名称/别名/编号匹配，若未命中则当作原始 SMILES 解析
    matched = manager.search_molecules(keyword=query_target)
    if not matched.empty:
        ref = matched.iloc[0]
        query_smiles = str(ref["SMILES"])
        title = f"{ref['Molecule_ID']} ({ref['Name']}, SMILES={query_smiles})"
    else:
        parsed = parse_molecule(query_target)
        if not parsed["is_valid"]:
            print(f"[错误] 既未在本地库找到 '{query_target}'，也无法将其解析为合法 SMILES。")
            return 1
        query_smiles = parsed["Canonical_SMILES"]
        title = f"外部输入分子 (SMILES={query_smiles})"

    sim_df = search_similar_molecules(
        query_smiles=query_smiles,
        molecules_df=db_df,
        top_k=top_k,
        exclude_exact_self=False,
    )
    print("=" * 76)
    print(f"Morgan 指纹 (ECFP4) 结构相似分子检索 | 基准: {title}")
    print("-" * 76)
    print(sim_df.to_string(index=False))
    print("=" * 76)
    return 0


def run_stage3_2_1_audit_cli(base_dir: Path) -> int:
    """只读执行 Stage 3.2.1 数据完整性与科学有效性复核，输出五份审计报告，绝不改动原始 CSV。"""
    auditor = Stage321ReadOnlyAuditor(base_dir=base_dir)
    res = auditor.run_full_audit()
    print("=" * 76)
    print("Stage 3.2.1：数据完整性与科学有效性二次只读复核摘要")
    print("=" * 76)
    print(f"原始数据零篡改校验 (SHA-256) : {'PASS (4 张主表字节 100% 未变)' if res['zero_mutation_verified'] else 'FAIL'}")
    print(f"CSV 列对齐错位行数           : {res['csv_structure']['row_length_mismatches']}")
    print(f"主外键与 InChIKey 错误数     : {len(res['entity_linkage']['hard_constraint_errors'])}")
    print(f"建议降级/撤权溯源记录数      : {len(res['provenance']['downgrade_recommendations'])}")
    print(f"严格准入待修正记录数         : {res['screening_logic']['proposed_change_count']}")
    print("\n[各目标模式严格准入统计]")
    for m_name, cnt in res["screening_logic"]["mode_counts"].items():
        print(f"  - {m_name:<30}: {cnt} 条")
    print("\n[五份专项审计报告路径]")
    print(f"  1. CSV 结构审计报告     : {res['csv_structure']['report_path']}")
    print(f"  2. 关联完整性审计报告   : {res['entity_linkage']['report_path']}")
    print(f"  3. 来源与记录核验报告   : {res['provenance']['report_path']}")
    print(f"  4. 重点科学异常复核报告 : {res['scientific_report_path']}")
    print(f"  5. 筛选准入逻辑测试报告 : {res['screening_logic']['report_path']}")
    print(f"  6. 待确认修复对照清单   : {res['screening_logic']['repair_plan_csv']}")
    print("=" * 76)
    return 0 if res["zero_mutation_verified"] else 1


def run_stage3_2_2_repair_cli(manager: SolventDatabaseManager) -> int:
    """执行 Stage 3.2.2 批准的受控有限数据修复、原始数值零篡改校验及三级准入报告导出。"""
    runner = Stage322ControlledRepairRunner(db_manager=manager)
    res = runner.execute_repair()
    print("=" * 76)
    print("Stage 3.2.2：受控有限数据修复与三级动态准入重构摘要")
    print("=" * 76)
    print(f"记录总数保持不变         : {res['total_records']} 条 (0 删除, 0 未授权新增)")
    print(f"原始测量值 100% 零改动   : {'PASS' if res['values_100pct_preserved'] else 'FAIL'}")
    print(f"重点修复记录变更数       : {res['targeted_changelog_count']} 条")
    print(
        f"基础实验准入条数变化     : {res['before_base_eligible_count']} 条 -> "
        f"{res['after_base_eligible_count']} 条"
    )
    print("\n[Stage 3.2.2 导出文件]")
    print(f"  1. 逐条修复变更明细 : {res['changelog_csv']}")
    print(f"  2. 覆盖率前后对比表 : {res['coverage_comparison_csv']}")
    print(f"  3. 三级动态准入统计 : {res['task_admission_summary_csv']}")
    print(f"  4. 正式验收报告     : {res['report_md']}")
    print("=" * 76)
    return 0 if res["values_100pct_preserved"] else 1


def run_stage3_2_props_cli(
    manager: SolventDatabaseManager,
    import_csv: str = "",
    commit_to_db: bool = False,
) -> int:
    """运行 Stage 3.2 物性批次导入与全库数据质量/覆盖率核验。"""
    collector = PropertyCollectionManager(db_manager=manager)
    if import_csv:
        imp_res = collector.import_property_batch(
            batch_csv=Path(import_csv),
            commit_to_db=commit_to_db,
        )
        print("=" * 76)
        print("Stage 3.2 物性数据批次录入与单位转换结果")
        print("=" * 76)
        print(f"输入采集表         : {import_csv}")
        print(f"是否写入主表       : {'是 (已更新 data/properties.csv)' if commit_to_db else '否 (仅预演校验；加 --update-db 正式入库)'}")
        print(f"输入记录条数       : {imp_res['incoming_count']}")
        print(f"新增有效记录       : {imp_res['added_count']}")
        print(f"幂等跳过重复记录   : {imp_res['skipped_duplicate_count']}")
        print(f"校验拒绝记录       : {imp_res['rejected_count']}")
        if imp_res["rejected_rows"]:
            for rej in imp_res["rejected_rows"]:
                print(f"  [拒绝] 行 {rej['row_index']} ({rej['Molecule_ID']} {rej['Property_Name']}): {rej['errors']}")
            return 1

    audit = collector.generate_audit_and_coverage_reports()
    print("=" * 76)
    print("Stage 3.2 代表性分子实验性质质量核验与覆盖率摘要")
    print("=" * 76)
    print(f"八项科学门禁结论       : {'PASS (0 未核验/Mock 泄露)' if audit['all_gates_passed'] else 'FAIL'}")
    print(f"properties.csv 总条数  : {audit['total_properties']}")
    print(f"正式准入纯物质实验条数 : {audit['eligible_pure_experimental_count']}")
    print(f"试点分子 P0 核验覆盖率 : {audit['p0_coverage_pct']}% (沸点/熔点/蒸气压/闪点)")
    print(f"试点分子 P1 核验覆盖率 : {audit['p1_coverage_pct']}% (分解温度/燃烧热/介电常数/黏度)")
    print("\n[Stage 3.2 导出报告路径]")
    for k, p in audit["output_files"].items():
        print(f"  - {k:<22}: {p}")
    print("=" * 76)
    return 0 if audit["all_gates_passed"] else 1


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="面向锂金属电池电解液的分子数据库命令行工具 (Stage 1, 1.5 & Stage 2)",
        formatter_class=argparse.RawTextHelpFormatter,
        epilog=(
            "常用命令示例:\n"
            "  1) 按名称或别名查库   : python main.py --name \"Trimethyl phosphate\"\n"
            "  2) 运行阶段二全套计算 : python main.py --stage2\n"
            "  3) 结构相似分子检索   : python main.py --similar \"TMP\" --top-k 5\n"
            "  4) 按多目标标签筛选   : python main.py --target \"Flame_Retardant\"\n"
            "  5) 查看全库列表       : python main.py --list\n"
            "  6) PubChem批量正式入库: python main.py --pubchem-batch --input data/candidate_list.csv --update-db\n"
        ),
    )

    # 本地查询与浏览参数
    parser.add_argument("-q", "--query", type=str, default="", help="在本地库按名称、别名、CAS、CID、分子式或 SMILES 检索")
    parser.add_argument("--name", type=str, default="", help="单独使用时按分子名查库；配合 --smiles/--add 时指定分子名称")
    parser.add_argument("--cas", type=str, default="", help="单独使用时按 CAS 查库；配合 --add/--pubchem-search 时指定 CAS 号")
    parser.add_argument("--group", type=str, default="", help="按官能团类别或规则号筛选（如 Phosphonate_Ester 或 FG_005）")
    parser.add_argument("--target", type=str, default="", help="按研究目标标签筛选本地分子（如 Flame_Retardant / High_Voltage）")
    parser.add_argument("--status", type=str, default="", choices=["", "Candidate", "Reference", "Excluded"], help="按候选状态角色筛选（Candidate 候选 / Reference 基准 / Excluded 排除）")
    parser.add_argument("--list", action="store_true", help="列出当前 data/molecules.csv 中的全部已入库分子")

    # 本地单分子试算与新增入库参数
    parser.add_argument("--smiles", type=str, default="", help="输入单个分子的 SMILES（默认仅试算；加 --add 写入数据库）")
    parser.add_argument("--add", action="store_true", help="将 --smiles 与 --name 指定的分子新增写入本地库")
    parser.add_argument("--aliases", type=str, default="", help="分子的多个别名，分号分隔")
    parser.add_argument("--targets", type=str, default="", help="新增分子的多目标标签，分号分隔（如 \"Flame_Retardant; High_Temperature\"）")
    parser.add_argument("--notes", type=str, default="", help="备注说明")

    # Stage 1.5 PubChem 外部检索参数
    parser.add_argument("--pubchem-search", type=str, default="", help="按英文名称或 CAS 在线查询 PubChem 获取结构并用 RDKit 重算描述符")
    parser.add_argument("--cid", type=str, default="", help="配合 --pubchem-search 指定人工确认的唯一 PubChem CID")
    parser.add_argument("--pubchem-batch", action="store_true", help="读取候选分子名单批量检索 PubChem 并生成五类核验报告")

    # Stage 2 描述符、指纹、标准化与相似性检索参数
    parser.add_argument("--stage2", action="store_true", help="运行阶段二流水线：批量计算描述符/3D体积/官能团/Morgan指纹/标准化及五项质量验收")
    parser.add_argument("--scaler", type=str, default="StandardScaler", choices=["StandardScaler", "RobustScaler"], help="阶段二描述符标准化方法（默认 StandardScaler）")
    parser.add_argument("--no-3d-volume", action="store_true", help="阶段二跳过扩展三维范德华体积计算")
    parser.add_argument("--dry-run", action="store_true", help="阶段二仅输出 processed/ 与验收报告，不回写更新 data/molecules.csv")
    parser.add_argument("--similar", type=str, default="", help="输入库内分子名称/别名或任意 SMILES，基于 Morgan 指纹检索最相似候选分子")
    parser.add_argument("--top-k", type=int, default=5, help="配合 --similar 返回的前 K 个相似分子数量（默认 5）")

    # Stage 3.2 / 3.2.1 / 3.2.2 实验物性导入、质量核验与受控修复参数
    parser.add_argument("--import-props", type=str, default="", help="导入实验物性采集 CSV（如 data/stage3_2_pilot_properties.csv），配合 --update-db 写入 properties.csv")
    parser.add_argument("--audit-props", action="store_true", help="运行 Stage 3.2 实验性质覆盖率统计、来源核验与冲突检测报告")
    parser.add_argument("--audit-3-2-1", action="store_true", help="运行 Stage 3.2.1 二次只读审计（输出五份专项复核报告，绝不修改原始 CSV）")
    parser.add_argument("--repair-3-2-2", action="store_true", help="执行 Stage 3.2.2 受控有限修复、零数值篡改校验及三级准入报告生成")

    # 批量流水线参数
    parser.add_argument("--batch", action="store_true", help="执行本地 CSV 批量解析、描述符计算、去重与报表导出")
    parser.add_argument("--input", type=str, default="", help="指定输入 CSV 路径")
    parser.add_argument("--update-db", action="store_true", help="将结果正式写入/更新至主表 data/molecules.csv")
    from modules.screening_admission import EVIDENCE_GRADE_RANK
    parser.add_argument("--screening-targets", action="store_true")
    parser.add_argument("--screen", choices=["flame_retardant", "high_temperature", "high_voltage"])
    parser.add_argument("--pareto-mode", choices=["strict_all_metrics", "selected_metrics"])
    parser.add_argument("--metric", action="append", help="性质名，可重复指定")
    parser.add_argument("--entity", help="仅分析指定 Molecule_ID 或 Formulation_ID")
    parser.add_argument("--object", choices=["Pure_Molecule","Mixture","Electrolyte_Formulation","Electrode_Interface"])
    parser.add_argument("--temperature", type=float)
    parser.add_argument("--temperature-tolerance", type=float, default=5)
    parser.add_argument("--pressure", type=float)
    parser.add_argument("--pressure-tolerance", type=float, default=5)
    parser.add_argument("--method")
    parser.add_argument("--minimum", type=float)
    parser.add_argument("--maximum", type=float)
    parser.add_argument("--evidence", choices=EVIDENCE_GRADE_RANK, default="Grade_C_Verified_Secondary_DB")
    parser.add_argument("--export", action="store_true")
    parser.add_argument("--stage4", action="store_true")
    parser.add_argument("--analyze-descriptors", action="store_true")
    parser.add_argument("--pca", action="store_true")
    parser.add_argument("--property-coverage", action="store_true")
    parser.add_argument("--pca-color", choices=["Functional_Groups","Target_Tags","Molecule_Status"], default="Functional_Groups")
    parser.add_argument("--visualize-screening", choices=["flame_retardant","high_temperature","high_voltage"])
    parser.add_argument("--screening-dir", type=Path, help="已导出的 Stage 3.3 快照目录")
    return parser


def main() -> int:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")

    parser = build_arg_parser()
    args = parser.parse_args()
    base_dir = Path(__file__).resolve().parent
    manager = SolventDatabaseManager(base_dir=base_dir)
    if any((args.stage4,args.analyze_descriptors,args.pca,args.property_coverage,args.visualize_screening)):
        from modules.stage4_analysis import run_analysis
        print(run_analysis(manager,args))
        return 0
    if args.screening_targets or args.screen:
        from modules.target_screening import screen, targets
        if args.screening_targets:
            for mode, spec in targets(manager).items():
                print(mode, ", ".join(spec["metrics"]))
            return 0
        try:
            summary, matrix, _, frontier = screen(manager, args)
        except ValueError as exc:
            parser.error(str(exc))
        print(summary)
        print(matrix.to_string(index=False))
        print(frontier.to_string(index=False))
        return 0

    # -3. Stage 3.2.2 受控有限修复与三级动态准入报告
    if args.repair_3_2_2:
        return run_stage3_2_2_repair_cli(manager)

    # -2. Stage 3.2.1 只读二次复核审计
    if args.audit_3_2_1:
        return run_stage3_2_1_audit_cli(base_dir)

    # -1. Stage 3.2 实验物性导入与覆盖率审计
    if args.import_props or args.audit_props:
        return run_stage3_2_props_cli(
            manager,
            import_csv=args.import_props,
            commit_to_db=args.update_db,
        )

    # 0. 阶段二：结构特征批量计算、标准化与质量验收
    if args.stage2:
        return run_stage2_cli(
            manager,
            scaler_method=args.scaler,
            compute_3d_volume=not args.no_3d_volume,
            dry_run=args.dry_run,
        )

    # 0.5 阶段二：Morgan 指纹相似分子检索
    if args.similar:
        return run_similarity_cli(manager, query_target=args.similar, top_k=args.top_k)

    # 1. PubChem 候选清单批量检索导入
    if args.pubchem_batch:
        default_cand = base_dir / "data" / "candidate_list.csv"
        cand_path = Path(args.input) if args.input else default_cand
        return run_pubchem_batch_cli(
            manager, candidate_csv=cand_path, commit_to_db=args.update_db
        )

    # 2. PubChem 在线单分子检索
    if args.pubchem_search:
        return pubchem_single_cli(
            manager,
            query_name=args.pubchem_search,
            cas=args.cas,
            preferred_cid=args.cid,
            target_tags=args.targets,
            notes=args.notes,
            commit_to_db=args.update_db,
        )

    # 3. 本地单分子新增入库
    if args.add:
        return add_molecule_cli(
            manager,
            smiles=args.smiles,
            name=args.name,
            aliases=args.aliases,
            cas=args.cas,
            target_tags=args.targets,
            notes=args.notes,
        )

    # 4. 本地单分子 SMILES 即时试算
    if args.smiles:
        return inspect_single_smiles(args.smiles, name=args.name)

    # 5. 本地数据库查询与列表
    if args.query or args.name or args.cas or args.group or args.target or args.status or args.list:
        search_kw = args.query or args.name
        return query_database_cli(
            manager,
            keyword=search_kw,
            cas=args.cas,
            group_or_rule=args.group,
            target_tag=args.target,
            molecule_status=args.status,
            list_all=args.list,
        )

    # 6. 默认或显式 --batch：运行本地 CSV 批量流水线
    default_csv = base_dir / "data" / "test_records.csv"
    input_path = Path(args.input) if args.input else default_csv
    return run_batch_pipeline(input_path, update_main_db=args.update_db)


if __name__ == "__main__":
    raise SystemExit(main())
