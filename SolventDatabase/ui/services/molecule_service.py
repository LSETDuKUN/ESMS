"""Stage 5.1 & 5.2 分子浏览、多源候选导入、歧义隔离、人工确认与安全入库服务层。

严格遵守核心开发原则：
1. 零算法重写：100% 调用 `modules/` 已有的 `parse_molecule`、`calculate_descriptors`、
   `identify_functional_groups`、`DuplicateRegistry`、`PubChemMoleculeSearcher`、`validate_record`
   与 `SolventDatabaseManager`。
2. 严格只读隔离：所有浏览、统计、详情查询及候选预演操作绝不修改四张正式 CSV 主表。
3. 暂存审核门禁：外部检索与文件上传结果一律先写入 `data/staging/molecule_import_queue.csv`；
   仅 `Import_Status == "Identity_Confirmed"` 的记录允许经备份 + 排他锁 + 临时文件原子替换写入 `molecules.csv`。
"""

from __future__ import annotations

import hashlib
import json
import re
from datetime import date, datetime, timezone
from pathlib import Path
from typing import Any, Callable

import pandas as pd
from rdkit import Chem

from modules.csv_io import read_csv_safe
from modules.data_validator import validate_record
from modules.database import MOLECULE_COLUMNS, SOURCE_COLUMNS, SolventDatabaseManager
from modules.descriptor_calculator import calculate_descriptors
from modules.duplicate_checker import DuplicateRegistry, merge_semicolon_tags
from modules.fingerprint_calculator import search_similar_molecules
from modules.functional_group import identify_functional_groups
from modules.molecule_search import PubChemMoleculeSearcher
from modules.pubchem_client import PubChemClient
from modules.safe_storage import (
    AuditTrailLogger,
    acquire_db_write_lock, commit_tables, serialized_writer,
    create_db_backup,
    write_csv_atomic,
)
from modules.structure_parser import (
    normalize_aliases,
    parse_molecule,
    validate_cas_checksum,
)

# 导入审核状态（严格独立于研究角色 Molecule_Status = Candidate / Reference / Excluded）
IMPORT_STATUS_VALUES: tuple[str, ...] = (
    "Pending_Identity_Check",
    "Ambiguous_Identity",
    "Needs_Structure_Fix",
    "Identity_Confirmed",
    "Rejected",
)

MOLECULE_IMPORT_TEMPLATE_COLUMNS: list[str] = [
    "Name",
    "CAS",
    "PubChem_CID",
    "SMILES",
    "Aliases",
    "Target_Tags",
    "Molecule_Status",
    "Source_DOI",
    "Notes",
]

MOLECULE_IMPORT_QUEUE_COLUMNS: list[str] = [
    "Queue_ID",
    "Batch_ID",
    "Input_Channel",
    "Input_Name",
    "Input_Aliases",
    "Input_CAS",
    "Input_CID",
    "Input_SMILES",
    "Uploaded_Mol_Path",
    "Candidate_CID",
    "Candidates_Preview_JSON",
    "Matched_By",
    "Resolved_Name",
    "Resolved_Aliases",
    "Resolved_CAS",
    "Canonical_SMILES",
    "Molecular_Formula",
    "Parsed_InChIKey",
    "Structure_Flags",
    "Functional_Groups",
    "Matched_Rule_IDs",
    "Molecular_Weight",
    "Exact_Mass",
    "TPSA",
    "HBD",
    "HBA",
    "RDKit_Crippen_LogP",
    "Duplicate_Type",
    "Existing_Molecule_ID",
    "Verification_Warnings",
    "Molecule_Status",
    "Target_Tags",
    "Source_DOI",
    "Notes",
    "Import_Status",
    "Error_Or_Conflict_Detail",
    "Created_At",
    "Reviewed_By",
    "Reviewed_At",
    "Review_Note",
    "Committed_Molecule_ID",
    "Committed_Source_ID",
    "Committed_At",
]

_SDF_TAG_HEADER_RE = re.compile(r"^>\s*<([^>]+)>", re.MULTILINE)


def _clean_cell(val: Any) -> str:
    if val is None:
        return ""
    s = str(val).strip()
    if s.lower() in {"nan", "none", "null", "待填写"}:
        return ""
    return s


def parse_mol_or_sdf_content(
    content: str | bytes,
    source_filename: str = "uploaded.sdf",
    default_target_tags: str = "",
    default_molecule_status: str = "Candidate",
    default_source_doi: str = "",
    default_notes: str = "",
) -> list[dict[str, Any]]:
    """解析 ChemDraw 等导出的单分子 `.mol` 或多分子 `.sdf` 内容。

    即使多记录 SDF 中某一条分子结构语法错误，也独立记录该条错误而不中断其余合法分子提取。
    同时完整保留原始 `Uploaded_MolBlock` 供网页对比展示“上传原始二维坐标图 vs RDKit 规范化重绘图”。
    """
    if isinstance(content, bytes):
        try:
            text = content.decode("utf-8-sig")
        except UnicodeDecodeError:
            text = content.decode("gb18030", errors="replace")
    else:
        text = str(content)

    text_norm = text.replace("\r\n", "\n").replace("\r", "\n")
    if not text_norm.strip():
        return [
            {
                "Input_Channel": "MOL_SDF",
                "Name": source_filename,
                "_parse_error": "上传的 MOL/SDF 文件内容为空",
                "Uploaded_MolBlock": "",
                "Target_Tags": default_target_tags,
                "Molecule_Status": default_molecule_status,
                "Source_DOI": default_source_doi,
                "Notes": default_notes,
            }
        ]

    raw_chunks = (
        [c for c in re.split(r"\$\$\$\$(?:\n|$)", text_norm) if c.strip()]
        if "$$$$" in text_norm
        else [text_norm]
    )

    results: list[dict[str, Any]] = []
    for idx, chunk in enumerate(raw_chunks, start=1):
        # 注意：V2000/V3000 MolBlock 前 3 行为固定位置头信息（第 1 行分子标题允许为空行）！
        # 绝不能使用 lstrip("\n") 吞掉空标题行，否则第 4 行原子/键计数行会错位至第 3 行导致解析失败。
        chunk_clean = chunk
        m_end_pos = chunk_clean.find("M  END")
        if m_end_pos != -1:
            end_line_pos = chunk_clean.find("\n", m_end_pos)
            if end_line_pos == -1:
                mol_block = chunk_clean
                props_section = ""
            else:
                mol_block = chunk_clean[: end_line_pos + 1]
                props_section = chunk_clean[end_line_pos + 1 :]
        else:
            mol_block = chunk_clean
            props_section = ""

        # 容错补齐：若计数行 (含 V2000/V3000) 因复制粘贴丢失前导空行而提前出现，自动补足至第 4 行（索引 3）
        mb_lines = mol_block.split("\n")
        for line_i in range(min(4, len(mb_lines))):
            if ("V2000" in mb_lines[line_i] or "V3000" in mb_lines[line_i]) and line_i < 3:
                mb_lines = ([""] * (3 - line_i)) + mb_lines
                mol_block = "\n".join(mb_lines)
                break

        # 提取 SDF 属性键值对
        sdf_props: dict[str, str] = {}
        if props_section.strip():
            matches = list(_SDF_TAG_HEADER_RE.finditer(props_section))
            for m_i, match in enumerate(matches):
                tag_name = match.group(1).strip().lower()
                val_start = props_section.find("\n", match.end())
                if val_start == -1:
                    continue
                val_end = (
                    matches[m_i + 1].start()
                    if m_i + 1 < len(matches)
                    else len(props_section)
                )
                tag_val = props_section[val_start + 1 : val_end].strip()
                sdf_props[tag_name] = tag_val

        first_line = mol_block.split("\n", 1)[0].strip() if mol_block else ""
        # 过滤 ChemDraw 默认生成的非化学标题（如 ChemDraw01012026 或空白）
        fallback_title = (
            first_line
            if first_line and not first_line.lower().startswith(("chemdraw", "untitled", "-isis-"))
            else ""
        )
        mol_name = (
            sdf_props.get("name")
            or sdf_props.get("title")
            or sdf_props.get("iupac_name")
            or fallback_title
            or f"{Path(source_filename).stem}_#{idx}"
        )
        cas_val = sdf_props.get("cas") or sdf_props.get("cas_rn") or ""
        cid_val = sdf_props.get("pubchem_cid") or sdf_props.get("cid") or ""
        aliases_val = sdf_props.get("aliases") or sdf_props.get("synonyms") or ""
        tags_val = merge_semicolon_tags(
            default_target_tags, sdf_props.get("target_tags") or ""
        )
        status_val = (
            sdf_props.get("molecule_status") or default_molecule_status or "Candidate"
        )
        doi_val = sdf_props.get("source_doi") or sdf_props.get("doi") or default_source_doi
        notes_val = sdf_props.get("notes") or default_notes

        mol = Chem.MolFromMolBlock(mol_block, sanitize=True, removeHs=False)
        if mol is None or mol.GetNumAtoms() == 0:
            results.append(
                {
                    "Input_Channel": "MOL_SDF",
                    "Name": mol_name,
                    "CAS": cas_val,
                    "PubChem_CID": cid_val,
                    "Aliases": aliases_val,
                    "SMILES": "",
                    "Uploaded_MolBlock": mol_block,
                    "Target_Tags": tags_val,
                    "Molecule_Status": status_val,
                    "Source_DOI": doi_val,
                    "Notes": notes_val,
                    "_parse_error": (
                        f"RDKit 无法从 {source_filename} 第 {idx} 条记录解析合法化学结构"
                        "（请检查化合价、连接表或 M END 格式）"
                    ),
                }
            )
            continue

        extracted_smiles = Chem.MolToSmiles(
            Chem.RemoveHs(mol), canonical=True, isomericSmiles=True
        )
        results.append(
            {
                "Input_Channel": "MOL_SDF",
                "Name": mol_name,
                "CAS": cas_val,
                "PubChem_CID": cid_val,
                "Aliases": aliases_val,
                "SMILES": extracted_smiles,
                "Uploaded_MolBlock": mol_block,
                "Target_Tags": tags_val,
                "Molecule_Status": status_val,
                "Source_DOI": doi_val,
                "Notes": notes_val,
            }
        )

    return results


class CachedPubChemIdentityResolver:
    """带本地持久化 JSON 缓存的 PubChem 身份解析器（不缓存网络异常，支持手动强制刷新）。"""

    def __init__(
        self,
        cache_path: Path,
        searcher: PubChemMoleculeSearcher | None = None,
    ) -> None:
        self.cache_path = cache_path
        self.searcher = searcher or PubChemMoleculeSearcher(client=PubChemClient())

    def _load_cache(self) -> dict[str, Any]:
        if not self.cache_path.exists():
            return {}
        try:
            return json.loads(self.cache_path.read_text(encoding="utf-8"))
        except Exception:
            return {}

    def _save_cache(self, data: dict[str, Any]) -> None:
        self.cache_path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.cache_path.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
        tmp.replace(self.cache_path)

    @staticmethod
    def make_cache_key(candidate: dict[str, Any]) -> str:
        raw_key = json.dumps(
            {
                "name": _clean_cell(candidate.get("Name")).lower(),
                "cas": _clean_cell(candidate.get("CAS")).lower(),
                "cid": _clean_cell(candidate.get("Preferred_CID") or candidate.get("PubChem_CID")),
                "smiles": _clean_cell(candidate.get("SMILES") or candidate.get("Input_SMILES")),
            },
            sort_keys=True,
            ensure_ascii=False,
        )
        return hashlib.sha256(raw_key.encode("utf-8")).hexdigest()[:24]

    def resolve(
        self, candidate: dict[str, Any], force_refresh: bool = False
    ) -> dict[str, Any]:
        key = self.make_cache_key(candidate)
        cache = self._load_cache()
        if not force_refresh and key in cache:
            cached_res = dict(cache[key])
            cached_res["from_cache"] = True
            return cached_res

        res = self.searcher.search_candidate(candidate)
        res["from_cache"] = False
        # 仅缓存确定性结果（matched_unique / ambiguous / not_found），绝不缓存网络超时或连接失败！
        if res.get("status") in {"matched_unique", "ambiguous", "not_found"}:
            cache[key] = {
                **res,
                "Cached_At_UTC": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            }
            self._save_cache(cache)
        return res


class MoleculeWorkbenchService:
    """面向 Streamlit UI 与自动化测试的分子库只读查询 + 候选导入暂存 + 人工审核入库服务。"""

    def __init__(
        self,
        base_dir: str | Path | None = None,
        searcher: PubChemMoleculeSearcher | None = None,
    ) -> None:
        self.db_manager = SolventDatabaseManager(base_dir=base_dir)
        self.base_dir = self.db_manager.base_dir
        self.data_dir = self.db_manager.data_dir
        self.staging_dir = self.data_dir / "staging"
        self.molblocks_dir = self.staging_dir / "molblocks"
        self.queue_path = self.staging_dir / "molecule_import_queue.csv"
        self.prop_review_queue_path = self.staging_dir / "property_review_queue.csv"
        self.cache_path = self.staging_dir / "pubchem_identity_cache.json"
        self.audit_logger = AuditTrailLogger(self.data_dir)
        self.resolver = CachedPubChemIdentityResolver(
            cache_path=self.cache_path, searcher=searcher
        )

    # =========================================================================
    # 一、严格只读查询接口（打开页面或检索时 0 文件写入）
    # =========================================================================
    def get_dashboard_summary(self) -> dict[str, Any]:
        """汇总数据库规模、角色分布、P0/P1 实验性质覆盖率、待审核任务数及最近审计记录。"""
        mols_df = self.db_manager.load_molecules_db()
        forms_df = self.db_manager.load_formulations()
        sources_df = self.db_manager.load_sources()
        props_df, prop_issues = self.db_manager.validate_and_link_properties()

        mol_queue_df = self.load_import_queue()
        prop_queue_count = 0
        if self.prop_review_queue_path.exists():
            pq = read_csv_safe(self.prop_review_queue_path)
            if "Review_Status" in pq.columns:
                prop_queue_count = int(
                    pq["Review_Status"].isin(["Pending_Review", "Hold_Insufficient"]).sum()
                )
            else:
                prop_queue_count = len(pq)

        history_df = self.audit_logger.load_history()

        status_counts = (
            mols_df["Molecule_Status"].value_counts().to_dict() if not mols_df.empty else {}
        )
        active_mols = (
            mols_df[mols_df["Molecule_Status"] != "Excluded"]
            if not mols_df.empty
            else pd.DataFrame()
        )
        n_active = len(active_mols)

        # 统计核心实验物性在非 Excluded 分子上的基础实验准入覆盖情况
        key_props = [
            "Flash_Point",
            "Boiling_Point",
            "Melting_Point",
            "Vapor_Pressure",
            "Viscosity",
            "Dielectric_Constant",
            "Decomposition_Temperature",
            "Heat_Of_Combustion",
        ]
        coverage_rows: list[dict[str, Any]] = []
        active_ids = set(active_mols["Molecule_ID"].tolist()) if n_active else set()
        for pname in key_props:
            if not props_df.empty and n_active > 0:
                sub = props_df[
                    (props_df["Measurement_Object"] == "Pure_Molecule")
                    & (props_df["Property_Name"] == pname)
                    & (props_df["Molecule_ID"].isin(active_ids))
                ]
                any_rec_mols = sub[sub["Missing_Flag"] == False]["Molecule_ID"].nunique()  # noqa: E712
                elig_mols = sub[
                    sub["Screening_Eligible"].astype(str).str.lower() == "true"
                ]["Molecule_ID"].nunique()
            else:
                any_rec_mols = 0
                elig_mols = 0
            coverage_rows.append(
                {
                    "Property_Name": pname,
                    "Active_Molecules": n_active,
                    "Molecules_With_Any_Record": any_rec_mols,
                    "Molecules_Base_Eligible": elig_mols,
                    "Base_Eligible_Coverage_Pct": (
                        round(100.0 * elig_mols / n_active, 1) if n_active else 0.0
                    ),
                }
            )

        pending_mol_review = (
            int(
                mol_queue_df["Import_Status"]
                .isin(["Pending_Identity_Check", "Ambiguous_Identity", "Needs_Structure_Fix"])
                .sum()
            )
            if not mol_queue_df.empty
            else 0
        )
        confirmed_uncommitted = (
            int(
                (
                    (mol_queue_df["Import_Status"] == "Identity_Confirmed")
                    & (mol_queue_df["Committed_Molecule_ID"] == "")
                ).sum()
            )
            if not mol_queue_df.empty
            else 0
        )

        return {
            "total_molecules": len(mols_df),
            "candidate_count": int(status_counts.get("Candidate", 0)),
            "reference_count": int(status_counts.get("Reference", 0)),
            "excluded_count": int(status_counts.get("Excluded", 0)),
            "total_formulations": len(forms_df),
            "total_properties": len(props_df),
            "eligible_pure_exp_properties": int(
                (
                    (props_df["Measurement_Object"] == "Pure_Molecule")
                    & (props_df["Data_Type"] == "Experimental")
                    & (props_df["Screening_Eligible"].astype(str).str.lower() == "true")
                ).sum()
            )
            if not props_df.empty
            else 0,
            "total_sources": len(sources_df),
            "property_validation_issues": prop_issues,
            "pending_molecule_imports": pending_mol_review,
            "confirmed_uncommitted_molecules": confirmed_uncommitted,
            "pending_property_reviews": prop_queue_count,
            "coverage_df": pd.DataFrame(coverage_rows),
            "recent_history_df": (
                history_df.iloc[::-1].head(15).reset_index(drop=True)
                if not history_df.empty
                else history_df
            ),
        }

    def search_molecules_df(
        self,
        keyword: str = "",
        cas: str = "",
        group_or_rule: str = "",
        target_tag: str = "",
        molecule_status: str = "",
    ) -> pd.DataFrame:
        return self.db_manager.search_molecules(
            keyword=keyword,
            cas=cas,
            group_or_rule=group_or_rule,
            target_tag=target_tag,
            molecule_status=molecule_status,
        )

    def get_molecule_detail_bundle(self, molecule_id_or_inchikey: str) -> dict[str, Any] | None:
        """获取单个已入库分子的完整身份、RDKit 描述符，以及严格分离的纯溶剂性质 vs 配方/界面性质。"""
        mols_df = self.db_manager.load_molecules_db()
        if mols_df.empty:
            return None
        q = (molecule_id_or_inchikey or "").strip()
        hit = mols_df[(mols_df["Molecule_ID"] == q) | (mols_df["InChIKey"] == q)]
        if hit.empty:
            return None

        mol_rec = hit.iloc[0].to_dict()
        props_df = self.db_manager.get_molecule_properties_detail(str(mol_rec["InChIKey"]))
        if props_df.empty:
            pure_exp = pd.DataFrame()
            pure_pred_calc = pd.DataFrame()
            formulation_or_interface = pd.DataFrame()
        else:
            pure_all = props_df[props_df["Measurement_Object"] == "Pure_Molecule"].copy()
            pure_exp = pure_all[pure_all["Data_Type"] == "Experimental"].copy()
            pure_pred_calc = pure_all[pure_all["Data_Type"] != "Experimental"].copy()
            formulation_or_interface = props_df[
                props_df["Measurement_Object"] != "Pure_Molecule"
            ].copy()

        return {
            "molecule": mol_rec,
            "pure_experimental_df": pure_exp,
            "pure_predicted_or_calculated_df": pure_pred_calc,
            "formulation_or_interface_df": formulation_or_interface,
        }

    def find_similar_molecules_df(self, query_smiles: str, top_k: int = 5) -> pd.DataFrame:
        mols_df = self.db_manager.load_molecules_db()
        if mols_df.empty:
            return pd.DataFrame()
        return search_similar_molecules(
            query_smiles=query_smiles,
            molecules_df=mols_df,
            top_k=top_k,
            exclude_exact_self=False,
        )

    def load_import_queue(self) -> pd.DataFrame:
        """只读读取候选分子暂存队列（文件不存在时返回标准空 DataFrame，不创建空文件）。"""
        if not self.queue_path.exists():
            return pd.DataFrame(columns=MOLECULE_IMPORT_QUEUE_COLUMNS)
        df = read_csv_safe(self.queue_path)
        for col in MOLECULE_IMPORT_QUEUE_COLUMNS:
            if col not in df.columns:
                df[col] = ""
        return df[MOLECULE_IMPORT_QUEUE_COLUMNS]

    def get_uploaded_molblock(self, queue_row: dict[str, Any] | pd.Series) -> str:
        """读取某条队列记录保存的原始上传 MOL 结构文本（用于对比 ChemDraw 上传结构与 RDKit 重绘结构）。"""
        rel_p = _clean_cell(queue_row.get("Uploaded_Mol_Path"))
        if not rel_p:
            return ""
        full_p = self.base_dir / rel_p
        if not full_p.exists():
            return ""
        return full_p.read_text(encoding="utf-8", errors="replace")

    # =========================================================================
    # 二、Stage 5.2 多源候选分子预演与暂存队列（仅写 staging/，绝不改主库）
    # =========================================================================
    def _build_local_db_registry(self) -> DuplicateRegistry:
        existing_df = self.db_manager.load_molecules_db()
        reg = DuplicateRegistry()
        for _, r in existing_df.iterrows():
            reg.register_or_merge(r.to_dict())
        return reg

    def _evaluate_parsed_structure(
        self,
        parsed: dict[str, Any],
        db_registry: DuplicateRegistry,
        queue_inchikey_map: dict[str, str],
        matched_by: str,
        candidate_cid: str = "",
        molecule_status: str = "Candidate",
        target_tags: str = "",
    ) -> dict[str, Any]:
        """复用 RDKit 描述符、官能团及 DuplicateRegistry 规则评估单条已解析分子。"""
        canon_smi = parsed["Canonical_SMILES"]
        inchikey = parsed["InChIKey"]
        desc = calculate_descriptors(canon_smi)
        fg = identify_functional_groups(canon_smi, rules=self.db_manager.rules)

        warnings: list[str] = []
        flags_str = parsed["Structure_Flags"]
        if "MultiComponent_Or_Salt" in flags_str:
            warnings.append("检测到多组分/盐类结构，请确认是否为纯溶剂单分子而非锂盐/混合物")
        if "NetCharge" in flags_str or "Zwitterion" in flags_str:
            warnings.append(f"检测到非中性或两性离子电荷态 ({flags_str})")
        if "Stereo_Unspecified" in flags_str:
            warnings.append("存在未指定构型的手性立体中心")
        if "Tautomer_Variant" in flags_str:
            warnings.append("输入结构为非常规互变异构体，请对照文献确认")
        if parsed["CAS"] and not parsed["CAS_Valid"]:
            warnings.append(f"CAS 号 ({parsed['CAS']}) 校验位不合法，确认前需修正或清空")

        # 检查与正式主库 molecules.csv 的重复或近亲变体关系
        existing_exact = db_registry.get_by_inchikey(inchikey)
        relatives = db_registry.find_connectivity_relatives(inchikey)
        if existing_exact is not None:
            dup_type = "Exact_InChIKey_Duplicate"
            existing_id = str(existing_exact["Molecule_ID"])
            warnings.append(
                f"与已入库分子 {existing_id} ({existing_exact['Name']}) 完整 27 位 InChIKey 完全一致；"
                "确认入库时将自动合并别名与目标标签，不会新增重复主键"
            )
            if (
                parsed["CAS"]
                and existing_exact.get("CAS")
                and parsed["CAS"] != existing_exact.get("CAS")
            ):
                warnings.append(
                    f"输入 CAS ({parsed['CAS']}) 与主库已有 CAS ({existing_exact.get('CAS')}) 不一致"
                )
        elif relatives:
            dup_type = "Connectivity_Variant"
            existing_id = "; ".join(str(r["Molecule_ID"]) for r in relatives)
            warnings.append(
                f"与已入库分子 {existing_id} 共享 14 位二维连接骨架但立体/电荷状态不同，确认后将作为独立变体保留"
            )
        elif inchikey in queue_inchikey_map:
            dup_type = "Queue_Duplicate"
            existing_id = queue_inchikey_map[inchikey]
            warnings.append(f"与当前导入队列中的 {existing_id} 具有相同 InChIKey")
        else:
            dup_type = "New_Unique"
            existing_id = ""

        clean_status = _clean_cell(molecule_status) or "Candidate"
        if clean_status not in {"Candidate", "Reference", "Excluded"}:
            clean_status = "Candidate"

        # 若 CAS 校验位明显错误，归入 Needs_Structure_Fix 要求人工先修正再确认
        imp_status = (
            "Needs_Structure_Fix"
            if (parsed["CAS"] and not parsed["CAS_Valid"])
            else "Pending_Identity_Check"
        )
        err_detail = (
            f"CAS 校验位错误: {parsed['CAS']}" if imp_status == "Needs_Structure_Fix" else ""
        )

        return {
            "Candidate_CID": candidate_cid,
            "Candidates_Preview_JSON": "",
            "Matched_By": matched_by,
            "Resolved_Name": parsed["Name"],
            "Resolved_Aliases": parsed["Aliases_Str"],
            "Resolved_CAS": parsed["CAS"],
            "Canonical_SMILES": canon_smi,
            "Molecular_Formula": parsed["Formula"],
            "Parsed_InChIKey": inchikey,
            "Structure_Flags": flags_str,
            "Functional_Groups": "; ".join(fg["matched_categories"]) or "Unclassified",
            "Matched_Rule_IDs": fg["trace_summary"],
            "Molecular_Weight": str(desc["Molecular_Weight"]),
            "Exact_Mass": str(desc["Exact_Mass"]),
            "TPSA": str(desc["TPSA"]),
            "HBD": str(desc["HBD"]),
            "HBA": str(desc["HBA"]),
            "RDKit_Crippen_LogP": str(desc["RDKit_Crippen_LogP"]),
            "Duplicate_Type": dup_type,
            "Existing_Molecule_ID": existing_id,
            "Verification_Warnings": " | ".join(warnings),
            "Molecule_Status": clean_status,
            "Target_Tags": merge_semicolon_tags(target_tags),
            "Import_Status": imp_status,
            "Error_Or_Conflict_Detail": err_detail,
        }

    def _resolve_single_candidate_to_queue_dict(
        self,
        cand: dict[str, Any],
        queue_id: str,
        batch_id: str,
        db_registry: DuplicateRegistry,
        queue_inchikey_map: dict[str, str],
        use_pubchem: bool = True,
        force_refresh_cache: bool = False,
    ) -> dict[str, Any]:
        """将单条候选输入（Name/CAS/CID/SMILES/MOL）解析为标准队列记录字典。"""
        now_str = datetime.now().isoformat(timespec="seconds")
        in_name = _clean_cell(cand.get("Name") or cand.get("Input_Name"))
        in_aliases = _clean_cell(cand.get("Aliases") or cand.get("Input_Aliases"))
        in_cas = _clean_cell(cand.get("CAS") or cand.get("Input_CAS"))
        in_cid = _clean_cell(
            cand.get("PubChem_CID") or cand.get("Preferred_CID") or cand.get("Input_CID")
        )
        in_smiles = _clean_cell(
            cand.get("SMILES") or cand.get("Raw_SMILES") or cand.get("Input_SMILES")
        )
        mol_block = cand.get("Uploaded_MolBlock") or ""
        in_channel = _clean_cell(cand.get("Input_Channel")) or (
            "MOL_SDF"
            if mol_block
            else "SMILES"
            if in_smiles
            else "PubChem_CID"
            if in_cid
            else "Name_CAS"
        )
        mol_status = _clean_cell(cand.get("Molecule_Status")) or "Candidate"
        if mol_status not in {"Candidate", "Reference", "Excluded"}:
            mol_status = "Candidate"
        target_tags = merge_semicolon_tags(_clean_cell(cand.get("Target_Tags")))
        source_doi = _clean_cell(cand.get("Source_DOI") or cand.get("DOI"))
        notes = _clean_cell(cand.get("Notes"))

        # 若包含上传的原始 MolBlock，保存至 staging/molblocks/<Queue_ID>.mol 以供二维原图与重绘图对比
        uploaded_mol_rel = _clean_cell(cand.get("Uploaded_Mol_Path"))
        if mol_block:
            self.molblocks_dir.mkdir(parents=True, exist_ok=True)
            mol_file = self.molblocks_dir / f"{queue_id}.mol"
            mol_file.write_text(mol_block, encoding="utf-8")
            uploaded_mol_rel = str(mol_file.relative_to(self.base_dir)).replace("\\", "/")

        base_row: dict[str, Any] = {col: "" for col in MOLECULE_IMPORT_QUEUE_COLUMNS}
        base_row.update(
            {
                "Queue_ID": queue_id,
                "Batch_ID": batch_id,
                "Input_Channel": in_channel,
                "Input_Name": in_name,
                "Input_Aliases": in_aliases,
                "Input_CAS": in_cas,
                "Input_CID": in_cid,
                "Input_SMILES": in_smiles,
                "Uploaded_Mol_Path": uploaded_mol_rel,
                "Molecule_Status": mol_status,
                "Target_Tags": target_tags,
                "Source_DOI": source_doi,
                "Notes": notes,
                "Duplicate_Type": "Unknown",
                "Created_At": now_str,
            }
        )

        # 0. MOL/SDF 预解析阶段已捕获结构错误 -> 保留原始输入并标记 Needs_Structure_Fix
        if cand.get("_parse_error"):
            base_row["Import_Status"] = "Needs_Structure_Fix"
            base_row["Matched_By"] = "MOL_SDF_Parse_Error"
            base_row["Error_Or_Conflict_Detail"] = str(cand["_parse_error"])
            return base_row

        # 1. 输入包含明确结构（SMILES / InChI / MOL 提取出的 SMILES）-> 本地 RDKit 优先权威解析
        if in_smiles:
            if in_cas and not validate_cas_checksum(in_cas):
                # 仍先解析结构以便预览二维图，但标记 CAS 校验位异常要求人工修正
                pass
            parsed = parse_molecule(
                {
                    "Name": in_name,
                    "Aliases": in_aliases,
                    "CAS": in_cas,
                    "Raw_SMILES": in_smiles,
                }
            )
            if not parsed["is_valid"]:
                base_row["Import_Status"] = "Needs_Structure_Fix"
                base_row["Matched_By"] = "Local_RDKit_Parse_Error"
                base_row["Error_Or_Conflict_Detail"] = parsed["error"]
                return base_row

            # 若同时提供了 PubChem_CID 或允许联网交叉核对，可辅助核查 CID/CAS 冲突；但新合成文献分子未收录于 PubChem 时绝不报错！
            resolved_cid = in_cid
            matched_mode = "MOL_SDF_RDKit" if in_channel == "MOL_SDF" else "Local_SMILES_RDKit"
            if use_pubchem and (in_cid or in_cas or in_name):
                pub_check = self.resolver.resolve(
                    {
                        "Candidate_ID": queue_id,
                        "Name": in_name,
                        "CAS": in_cas,
                        "Preferred_CID": in_cid,
                        "SMILES": "" if (in_cas or in_cid) else in_smiles,
                        "Aliases": in_aliases,
                    },
                    force_refresh=force_refresh_cache,
                )
                if pub_check["status"] == "ambiguous":
                    # Name 与 CAS 自身冲突 -> 必须拦截进入 Ambiguous_Identity！
                    eval_info = self._evaluate_parsed_structure(
                        parsed=parsed,
                        db_registry=db_registry,
                        queue_inchikey_map=queue_inchikey_map,
                        matched_by=pub_check.get("Matched_By", "Ambiguous"),
                        candidate_cid=resolved_cid,
                        molecule_status=mol_status,
                        target_tags=target_tags,
                    )
                    base_row.update(eval_info)
                    base_row["Import_Status"] = "Ambiguous_Identity"
                    base_row["Candidates_Preview_JSON"] = json.dumps(
                        pub_check.get("Candidates_Preview", []), ensure_ascii=False
                    )
                    base_row["Error_Or_Conflict_Detail"] = pub_check.get("Reason", "")
                    return base_row
                if pub_check["status"] == "matched_unique":
                    pub_rec = pub_check["PubChem_Record"]
                    pub_parsed = pub_check["Parsed"]
                    if pub_parsed["InChIKey"] != parsed["InChIKey"]:
                        # 输入 SMILES 与输入的名称/CAS/CID 在 PubChem 指向不同结构 -> 拦截进入歧义队列！
                        eval_info = self._evaluate_parsed_structure(
                            parsed=parsed,
                            db_registry=db_registry,
                            queue_inchikey_map=queue_inchikey_map,
                            matched_by="SMILES_vs_Identifier_Conflict",
                            candidate_cid=str(pub_rec["CID"]),
                            molecule_status=mol_status,
                            target_tags=target_tags,
                        )
                        base_row.update(eval_info)
                        base_row["Import_Status"] = "Ambiguous_Identity"
                        base_row["Candidates_Preview_JSON"] = json.dumps(
                            [pub_rec], ensure_ascii=False
                        )
                        base_row["Error_Or_Conflict_Detail"] = (
                            f"输入 SMILES 解析的 InChIKey ({parsed['InChIKey']}) 与名称/CAS/CID "
                            f"匹配的 PubChem CID {pub_rec['CID']} ({pub_parsed['InChIKey']}) 不一致，请人工确认"
                        )
                        return base_row
                    resolved_cid = str(pub_rec["CID"])
                    matched_mode = f"{matched_mode}+PubChem_Verified"
                    if not parsed["Name"] or parsed["Name"] == parsed["Canonical_SMILES"]:
                        parsed["Name"] = pub_parsed["Name"]
                    if not parsed["CAS"] and pub_parsed["CAS"]:
                        parsed["CAS"] = pub_parsed["CAS"]
                        parsed["CAS_Valid"] = validate_cas_checksum(parsed["CAS"])
                    merged_al = normalize_aliases(
                        parsed["Name"], parsed["Aliases"] + pub_parsed["Aliases"]
                    )
                    parsed["Aliases"] = merged_al
                    parsed["Aliases_Str"] = "; ".join(merged_al)

            eval_info = self._evaluate_parsed_structure(
                parsed=parsed,
                db_registry=db_registry,
                queue_inchikey_map=queue_inchikey_map,
                matched_by=matched_mode,
                candidate_cid=resolved_cid,
                molecule_status=mol_status,
                target_tags=target_tags,
            )
            base_row.update(eval_info)
            return base_row

        # 2. 未提供 SMILES：需按 PubChem_CID / CAS / Name 检索外部结构身份
        if not (in_cid or in_cas or in_name):
            base_row["Import_Status"] = "Needs_Structure_Fix"
            base_row["Matched_By"] = "Empty_Input"
            base_row["Error_Or_Conflict_Detail"] = (
                "名称、CAS、PubChem CID 与 SMILES 均为空，无法解析分子身份"
            )
            return base_row

        if in_cas and not validate_cas_checksum(in_cas):
            base_row["Import_Status"] = "Needs_Structure_Fix"
            base_row["Matched_By"] = "Invalid_CAS_Checksum"
            base_row["Error_Or_Conflict_Detail"] = (
                f"输入 CAS 号 ({in_cas}) 校验位不合法，请核对原文 CAS 或直接补充 SMILES"
            )
            return base_row

        if not use_pubchem:
            base_row["Import_Status"] = "Needs_Structure_Fix"
            base_row["Matched_By"] = "Offline_No_SMILES"
            base_row["Error_Or_Conflict_Detail"] = (
                "当前处于离线本地解析模式且未提供 SMILES/MOL 结构，请启用 PubChem 检索或补充 SMILES"
            )
            return base_row

        search_res = self.resolver.resolve(
            {
                "Candidate_ID": queue_id,
                "Name": in_name,
                "Aliases": in_aliases,
                "CAS": in_cas,
                "Preferred_CID": in_cid,
                "Target_Tags": target_tags,
                "Notes": notes,
            },
            force_refresh=force_refresh_cache,
        )
        st = search_res["status"]

        if st == "matched_unique":
            pub_rec = search_res["PubChem_Record"]
            parsed = search_res["Parsed"]
            eval_info = self._evaluate_parsed_structure(
                parsed=parsed,
                db_registry=db_registry,
                queue_inchikey_map=queue_inchikey_map,
                matched_by=search_res["Matched_By"],
                candidate_cid=str(pub_rec["CID"]),
                molecule_status=mol_status,
                target_tags=target_tags,
            )
            base_row.update(eval_info)
            return base_row

        if st == "ambiguous":
            cids_list = search_res.get("Candidate_CIDs", [])
            base_row["Import_Status"] = "Ambiguous_Identity"
            base_row["Matched_By"] = search_res.get("Matched_By", "Ambiguous")
            base_row["Candidate_CID"] = "; ".join(str(c) for c in cids_list[:5])
            base_row["Candidates_Preview_JSON"] = json.dumps(
                search_res.get("Candidates_Preview", []), ensure_ascii=False
            )
            base_row["Error_Or_Conflict_Detail"] = search_res.get(
                "Reason", "存在多个候选 CID 或名称/CAS 冲突，需人工选择确认"
            )
            return base_row

        if st == "not_found":
            base_row["Import_Status"] = "Needs_Structure_Fix"
            base_row["Matched_By"] = f"PubChem_NotFound({search_res.get('Query_Mode', '')})"
            base_row["Error_Or_Conflict_Detail"] = (
                "PubChem 未检索到匹配结构；请人工补充文献 SMILES 或上传 ChemDraw MOL/SDF 文件（系统绝不自动编造结构）"
            )
            return base_row

        # st == "failed"（例如网络中断/超时，保留记录支持断点续传重试）
        base_row["Import_Status"] = "Needs_Structure_Fix"
        base_row["Matched_By"] = "PubChem_Network_Or_Validation_Failed"
        base_row["Error_Or_Conflict_Detail"] = search_res.get("Error", "外部检索失败，可稍后重试")
        return base_row

    @serialized_writer
    def stage_candidates(
        self,
        candidates: list[dict[str, Any]],
        use_pubchem: bool = True,
        force_refresh_cache: bool = False,
        batch_label: str = "BATCH",
        progress_callback: Callable[[int, int, str], None] | None = None,
    ) -> dict[str, Any]:
        """批量预演解析候选分子并写入 `data/staging/molecule_import_queue.csv`。

        支持单批 50+ 分子，逐条增量落盘（网络中断不丢失已完成记录），绝不修改四张正式数据库 CSV。
        """
        if not candidates:
            return {
                "page_status": "Failed",
                "batch_id": "",
                "total_submitted": 0,
                "queued_ids": [],
                "counts_by_status": {},
                "message": "提交的候选分子列表为空",
            }

        batch_id = f"{batch_label}_{datetime.now().strftime('%Y%m%d_%H%M%S')}"
        queue_df = self.load_import_queue()
        used_qids = set(queue_df["Queue_ID"].tolist())
        next_num = len(queue_df) + 1

        db_registry = self._build_local_db_registry()
        queue_inchikey_map = {
            str(r["Parsed_InChIKey"]): str(r["Queue_ID"])
            for _, r in queue_df.iterrows()
            if _clean_cell(r.get("Parsed_InChIKey"))
            and r.get("Import_Status") != "Rejected"
        }

        staged_ids: list[str] = []
        counts: dict[str, int] = {}
        total = len(candidates)

        for idx, cand in enumerate(candidates, start=1):
            label = (
                _clean_cell(cand.get("Name"))
                or _clean_cell(cand.get("CAS"))
                or _clean_cell(cand.get("SMILES"))[:24]
                or f"候选 #{idx}"
            )
            if progress_callback is not None:
                progress_callback(idx - 1, total, f"正在解析 ({idx}/{total}): {label}")

            while f"MQ_{next_num:04d}" in used_qids:
                next_num += 1
            qid = f"MQ_{next_num:04d}"
            used_qids.add(qid)

            row_dict = self._resolve_single_candidate_to_queue_dict(
                cand=cand,
                queue_id=qid,
                batch_id=batch_id,
                db_registry=db_registry,
                queue_inchikey_map=queue_inchikey_map,
                use_pubchem=use_pubchem,
                force_refresh_cache=force_refresh_cache,
            )
            if row_dict["Parsed_InChIKey"] and row_dict["Parsed_InChIKey"] not in queue_inchikey_map:
                queue_inchikey_map[row_dict["Parsed_InChIKey"]] = qid

            queue_df = pd.concat(
                [queue_df, pd.DataFrame([row_dict], columns=MOLECULE_IMPORT_QUEUE_COLUMNS)],
                ignore_index=True,
            )
            # 每条记录增量安全保存至暂存表，确保中途断网不丢失前序成果
            write_csv_atomic(queue_df, self.queue_path)

            st_val = row_dict["Import_Status"]
            counts[st_val] = counts.get(st_val, 0) + 1
            staged_ids.append(qid)

        if progress_callback is not None:
            progress_callback(total, total, f"已完成全部 {total} 条候选分子预演解析")

        ok_cnt = counts.get("Pending_Identity_Check", 0)
        prob_cnt = counts.get("Ambiguous_Identity", 0) + counts.get("Needs_Structure_Fix", 0)
        if ok_cnt == total:
            page_status = "Completed"
        elif ok_cnt > 0 and prob_cnt > 0:
            page_status = "Partial_Success"
        elif counts.get("Ambiguous_Identity", 0) > 0:
            page_status = "Partial_Success"
        else:
            page_status = "Failed"

        return {
            "page_status": page_status,
            "batch_id": batch_id,
            "total_submitted": total,
            "queued_ids": staged_ids,
            "counts_by_status": counts,
            "queue_path": self.queue_path,
            "message": (
                f"批次 {batch_id} 共处理 {total} 条：待核对确认 {ok_cnt} 条，"
                f"多候选/冲突歧义 {counts.get('Ambiguous_Identity', 0)} 条，"
                f"待补结构/需修正 {counts.get('Needs_Structure_Fix', 0)} 条。"
            ),
        }

    @serialized_writer
    def retry_unfinished_queue_items(
        self, queue_ids: list[str] | None = None, force_refresh_cache: bool = False
    ) -> dict[str, Any]:
        """断点恢复：仅对队列中因网络异常未完成的记录重新执行检索，不重复插入行。"""
        queue_df = self.load_import_queue()
        if queue_df.empty:
            return {"retried_count": 0, "resolved_count": 0}

        db_registry = self._build_local_db_registry()
        queue_inchikey_map = {
            str(r["Parsed_InChIKey"]): str(r["Queue_ID"])
            for _, r in queue_df.iterrows()
            if _clean_cell(r.get("Parsed_InChIKey"))
        }

        retried = 0
        resolved = 0
        for idx, row in queue_df.iterrows():
            qid = str(row["Queue_ID"])
            if queue_ids is not None and qid not in set(queue_ids):
                continue
            if row["Import_Status"] != "Needs_Structure_Fix":
                continue
            if "Network" not in str(row["Matched_By"]) and queue_ids is None:
                continue

            retried += 1
            cand = {
                "Input_Channel": row["Input_Channel"],
                "Name": row["Input_Name"],
                "Aliases": row["Input_Aliases"],
                "CAS": row["Input_CAS"],
                "PubChem_CID": row["Input_CID"],
                "SMILES": row["Input_SMILES"],
                "Uploaded_Mol_Path": row["Uploaded_Mol_Path"],
                "Molecule_Status": row["Molecule_Status"],
                "Target_Tags": row["Target_Tags"],
                "Source_DOI": row["Source_DOI"],
                "Notes": row["Notes"],
            }
            updated_dict = self._resolve_single_candidate_to_queue_dict(
                cand=cand,
                queue_id=qid,
                batch_id=str(row["Batch_ID"]),
                db_registry=db_registry,
                queue_inchikey_map=queue_inchikey_map,
                use_pubchem=True,
                force_refresh_cache=force_refresh_cache,
            )
            updated_dict["Created_At"] = row["Created_At"]
            for col in MOLECULE_IMPORT_QUEUE_COLUMNS:
                val_c = updated_dict.get(col, "")
                queue_df.at[idx, col] = "" if val_c is None else str(val_c)
            if updated_dict["Import_Status"] == "Pending_Identity_Check":
                resolved += 1
            write_csv_atomic(queue_df, self.queue_path)

        return {"retried_count": retried, "resolved_count": resolved}

    # =========================================================================
    # 三、人工消歧、字段修正、身份确认与拒绝（记录至 review_history.csv）
    # =========================================================================
    @serialized_writer
    def resolve_or_edit_queue_item(
        self,
        queue_id: str,
        selected_cid: str = "",
        edited_name: str | None = None,
        edited_aliases: str | None = None,
        edited_cas: str | None = None,
        edited_smiles: str | None = None,
        molecule_status: str | None = None,
        target_tags: str | None = None,
        source_doi: str | None = None,
        notes: str | None = None,
        review_note: str = "",
        reviewer: str = "Local_Researcher",
        confirm_after_resolve: bool = False,
        use_pubchem: bool = True,
    ) -> dict[str, Any]:
        """人工处理歧义记录、补充缺失 SMILES 或修正字段，并重新用 RDKit 计算结构与描述符。"""
        queue_df = self.load_import_queue()
        hits = queue_df.index[queue_df["Queue_ID"] == queue_id].tolist()
        if not hits:
            return {"success": False, "error": f"未找到队列记录: {queue_id}"}

        idx = hits[0]
        old_row = queue_df.loc[idx].to_dict()
        if _clean_cell(old_row.get("Committed_Molecule_ID")):
            return {
                "success": False,
                "error": f"记录 {queue_id} 已正式入库 ({old_row['Committed_Molecule_ID']})，禁止覆盖修改",
            }

        # 若用户在多候选预览中选定了特定 CID，优先从已缓存的 Candidates_Preview_JSON 提取 SMILES，避免重复联网
        chosen_cid = _clean_cell(selected_cid)
        preview_smiles = ""
        preview_title = ""
        if chosen_cid and _clean_cell(old_row.get("Candidates_Preview_JSON")):
            try:
                cands_preview = json.loads(old_row["Candidates_Preview_JSON"])
                for p in cands_preview:
                    if str(p.get("CID")) == chosen_cid:
                        preview_smiles = _clean_cell(p.get("PubChem_SMILES"))
                        preview_title = _clean_cell(p.get("Title") or p.get("IUPACName"))
                        break
            except Exception:
                pass

        eff_smiles = (
            _clean_cell(edited_smiles)
            if edited_smiles is not None
            else (preview_smiles or _clean_cell(old_row.get("Canonical_SMILES")) or _clean_cell(old_row.get("Input_SMILES")))
        )
        eff_name = (
            _clean_cell(edited_name)
            if edited_name is not None
            else (_clean_cell(old_row.get("Resolved_Name")) or _clean_cell(old_row.get("Input_Name")) or preview_title)
        )
        eff_aliases = (
            _clean_cell(edited_aliases)
            if edited_aliases is not None
            else (_clean_cell(old_row.get("Resolved_Aliases")) or _clean_cell(old_row.get("Input_Aliases")))
        )
        eff_cas = (
            _clean_cell(edited_cas)
            if edited_cas is not None
            else (_clean_cell(old_row.get("Resolved_CAS")) or _clean_cell(old_row.get("Input_CAS")))
        )
        eff_cid = chosen_cid or _clean_cell(old_row.get("Candidate_CID"))
        eff_status = (
            _clean_cell(molecule_status)
            if molecule_status is not None
            else (_clean_cell(old_row.get("Molecule_Status")) or "Candidate")
        )
        eff_tags = (
            merge_semicolon_tags(target_tags)
            if target_tags is not None
            else _clean_cell(old_row.get("Target_Tags"))
        )
        eff_doi = (
            _clean_cell(source_doi)
            if source_doi is not None
            else _clean_cell(old_row.get("Source_DOI"))
        )
        eff_notes = (
            _clean_cell(notes) if notes is not None else _clean_cell(old_row.get("Notes"))
        )

        db_registry = self._build_local_db_registry()
        queue_inchikey_map = {
            str(r["Parsed_InChIKey"]): str(r["Queue_ID"])
            for _, r in queue_df.iterrows()
            if str(r["Queue_ID"]) != queue_id
            and _clean_cell(r.get("Parsed_InChIKey"))
            and r.get("Import_Status") != "Rejected"
        }

        if eff_smiles:
            parsed = parse_molecule(
                {
                    "Name": eff_name,
                    "Aliases": eff_aliases,
                    "CAS": eff_cas,
                    "Raw_SMILES": eff_smiles,
                }
            )
            if not parsed["is_valid"]:
                return {"success": False, "error": f"结构校验未通过: {parsed['error']}"}
            if eff_cas and not parsed["CAS_Valid"]:
                return {"success": False, "error": f"CAS 号 ({eff_cas}) 校验位不合法，请核实后保存"}

            eval_info = self._evaluate_parsed_structure(
                parsed=parsed,
                db_registry=db_registry,
                queue_inchikey_map=queue_inchikey_map,
                matched_by=(
                    f"Manual_Resolved_CID:{chosen_cid}"
                    if chosen_cid
                    else "Manual_Edited_Structure"
                ),
                candidate_cid=eff_cid,
                molecule_status=eff_status,
                target_tags=eff_tags,
            )
            new_row = {
                **old_row,
                **eval_info,
                "Source_DOI": eff_doi,
                "Notes": eff_notes,
            }
        elif chosen_cid and use_pubchem:
            re_cand = {
                "Input_Channel": old_row["Input_Channel"],
                "Name": eff_name,
                "Aliases": eff_aliases,
                "CAS": "",  # 人工已指定唯一 CID 时不再因旧 CAS 冲突阻断
                "PubChem_CID": chosen_cid,
                "SMILES": "",
                "Uploaded_Mol_Path": old_row["Uploaded_Mol_Path"],
                "Molecule_Status": eff_status,
                "Target_Tags": eff_tags,
                "Source_DOI": eff_doi,
                "Notes": eff_notes,
            }
            new_row = self._resolve_single_candidate_to_queue_dict(
                cand=re_cand,
                queue_id=queue_id,
                batch_id=str(old_row["Batch_ID"]),
                db_registry=db_registry,
                queue_inchikey_map=queue_inchikey_map,
                use_pubchem=True,
            )
            new_row["Input_Name"] = old_row["Input_Name"]
            new_row["Input_CAS"] = old_row["Input_CAS"]
            new_row["Created_At"] = old_row["Created_At"]
            if eff_cas and validate_cas_checksum(eff_cas):
                new_row["Resolved_CAS"] = eff_cas
        else:
            return {
                "success": False,
                "error": "请至少选择有效的候选 PubChem CID 或填写合法的 SMILES 结构字符串",
            }

        now_str = datetime.now().isoformat(timespec="seconds")
        if confirm_after_resolve and new_row["Import_Status"] == "Pending_Identity_Check":
            new_row["Import_Status"] = "Identity_Confirmed"
        new_row["Reviewed_By"] = reviewer
        new_row["Reviewed_At"] = now_str
        new_row["Review_Note"] = review_note or "人工核验修正分子身份信息"

        for col in MOLECULE_IMPORT_QUEUE_COLUMNS:
            val_c = new_row.get(col, "")
            queue_df.at[idx, col] = "" if val_c is None else str(val_c)
        write_csv_atomic(queue_df, self.queue_path)

        self.audit_logger.append_entries(
            [
                {
                    "Reviewed_At": now_str,
                    "Reviewer": reviewer,
                    "Target_Module": "Molecule_Import",
                    "Queue_ID": queue_id,
                    "Entity_ID": new_row.get("Parsed_InChIKey", ""),
                    "Action_Type": (
                        "Resolve_And_Confirm"
                        if new_row["Import_Status"] == "Identity_Confirmed"
                        else "Resolve_Or_Edit"
                    ),
                    "Changed_Fields": "Canonical_SMILES; Candidate_CID; Resolved_CAS; Import_Status",
                    "Before_Summary": f"Status={old_row['Import_Status']}, CID={old_row['Candidate_CID']}, InChIKey={old_row['Parsed_InChIKey']}",
                    "After_Summary": f"Status={new_row['Import_Status']}, CID={new_row['Candidate_CID']}, InChIKey={new_row['Parsed_InChIKey']}",
                    "Review_Reason": new_row["Review_Note"],
                }
            ]
        )
        return {"success": True, "row": new_row}

    @serialized_writer
    def set_queue_review_decision(
        self,
        queue_ids: list[str],
        decision: str,
        review_note: str = "",
        reviewer: str = "Local_Researcher",
    ) -> dict[str, Any]:
        """批量或单条人工确认 (`Identity_Confirmed`)、退回待核 (`Pending_Identity_Check`) 或拒绝 (`Rejected`)。"""
        if decision not in {"Identity_Confirmed", "Rejected", "Pending_Identity_Check"}:
            raise ValueError(f"不支持的审核动作: {decision}")

        queue_df = self.load_import_queue()
        if queue_df.empty or not queue_ids:
            return {"updated_count": 0, "blocked": []}

        target_set = set(queue_ids)
        now_str = datetime.now().isoformat(timespec="seconds")
        updated_cnt = 0
        blocked: list[dict[str, str]] = []
        audit_rows: list[dict[str, Any]] = []

        for idx, row in queue_df.iterrows():
            qid = str(row["Queue_ID"])
            if qid not in target_set:
                continue
            if _clean_cell(row.get("Committed_Molecule_ID")):
                blocked.append(
                    {"Queue_ID": qid, "reason": f"已正式入库 ({row['Committed_Molecule_ID']})，状态不可回退"}
                )
                continue

            if decision == "Identity_Confirmed":
                # 科学硬约束：无确认结构、处于歧义态或 CAS 校验错误的记录严禁标记为 Identity_Confirmed！
                if row["Import_Status"] == "Ambiguous_Identity":
                    blocked.append(
                        {"Queue_ID": qid, "reason": "存在多候选 CID 或名称/CAS 冲突，请先在歧义面板选定具体结构"}
                    )
                    continue
                if not _clean_cell(row.get("Canonical_SMILES")) or not _clean_cell(
                    row.get("Parsed_InChIKey")
                ):
                    blocked.append(
                        {"Queue_ID": qid, "reason": "缺少有效化学结构或 InChIKey，无法确认"}
                    )
                    continue
                cas_check = _clean_cell(row.get("Resolved_CAS"))
                if cas_check and not validate_cas_checksum(cas_check):
                    blocked.append(
                        {"Queue_ID": qid, "reason": f"CAS ({cas_check}) 校验位错误，请先修正"}
                    )
                    continue

            prev_status = str(row["Import_Status"])
            queue_df.at[idx, "Import_Status"] = decision
            queue_df.at[idx, "Reviewed_By"] = reviewer
            queue_df.at[idx, "Reviewed_At"] = now_str
            if review_note:
                queue_df.at[idx, "Review_Note"] = review_note
            updated_cnt += 1

            audit_rows.append(
                {
                    "Reviewed_At": now_str,
                    "Reviewer": reviewer,
                    "Target_Module": "Molecule_Import",
                    "Queue_ID": qid,
                    "Entity_ID": str(row.get("Parsed_InChIKey", "")),
                    "Action_Type": decision,
                    "Changed_Fields": "Import_Status",
                    "Before_Summary": f"Import_Status={prev_status}",
                    "After_Summary": f"Import_Status={decision}",
                    "Review_Reason": review_note or f"人工设置状态为 {decision}",
                }
            )

        if updated_cnt > 0:
            write_csv_atomic(queue_df, self.queue_path)
            self.audit_logger.append_entries(audit_rows)

        return {"updated_count": updated_cnt, "blocked": blocked}

    # =========================================================================
    # 四、安全正式写入主分子库（写入前备份 + 进程锁 + 校验器 + 原子替换 + 幂等防重）
    # =========================================================================
    def commit_confirmed_molecules(
        self,
        queue_ids: list[str] | None = None,
        reviewer: str = "Local_Researcher",
        simulate_write_failure: bool = False,
    ) -> dict[str, Any]:
        """将已人工确认 (`Identity_Confirmed`) 的队列记录安全提交至 `data/molecules.csv` 与 `data/sources.csv`。"""
        with acquire_db_write_lock(self.data_dir):
            queue_df = self.load_import_queue()
            if queue_df.empty:
                return {
                    "success": False,
                    "added_count": 0,
                    "merged_duplicate_count": 0,
                    "skipped_already_committed_count": 0,
                    "rejected_unconfirmed_count": 0,
                    "error": "当前分子导入暂存队列为空",
                }

            target_set = set(queue_ids) if queue_ids is not None else None
            rows_to_commit: list[tuple[int, dict[str, Any]]] = []
            skipped_already = 0
            rejected_unconfirmed = 0

            for idx, row in queue_df.iterrows():
                qid = str(row["Queue_ID"])
                if target_set is not None and qid not in target_set:
                    continue
                if _clean_cell(row.get("Committed_Molecule_ID")):
                    skipped_already += 1
                    continue
                if str(row["Import_Status"]) != "Identity_Confirmed":
                    if target_set is not None:
                        rejected_unconfirmed += 1
                    continue
                rows_to_commit.append((idx, row.to_dict()))

            if not rows_to_commit:
                return {
                    "success": True,
                    "added_count": 0,
                    "merged_duplicate_count": 0,
                    "skipped_already_committed_count": skipped_already,
                    "rejected_unconfirmed_count": rejected_unconfirmed,
                    "backup_dir": None,
                    "committed_records": [],
                    "message": "没有待提交的已确认记录（或所选记录此前已完成入库）",
                }

            # 1. 写入前强制完整快照备份


            # 2. 内存载入现有 molecules.csv 与 sources.csv（全部校验通过前绝不落盘！）
            mol_path = self.data_dir / "molecules.csv"
            src_path = self.data_dir / "sources.csv"
            existing_mols_df = self.db_manager.load_molecules_db(mol_path)
            sources_df = self.db_manager.load_sources(src_path)

            reg = DuplicateRegistry()
            for _, mrow in existing_mols_df.iterrows():
                reg.register_or_merge(mrow.to_dict())

            def _ensure_source_in_memory(
                source_name: str,
                source_type: str,
                doi_or_url: str,
                raw_location: str,
                notes_txt: str,
                reliability: str = "High_Authoritative_DB",
            ) -> str:
                nonlocal sources_df
                if not sources_df.empty and doi_or_url:
                    hit = sources_df[
                        (sources_df["DOI_or_URL"] == doi_or_url)
                        & (sources_df["Source_Type"] == source_type)
                    ]
                    if source_type == "Literature_DOI":
                        hit = hit[hit.Verification_Status == "Pending_DOI_Check"]
                    if not hit.empty:
                        return str(hit.iloc[0]["Source_ID"])

                next_s = len(sources_df) + 1
                existing_sids = set(sources_df["Source_ID"].tolist())
                while f"SRC_{next_s:03d}" in existing_sids:
                    next_s += 1
                sid = f"SRC_{next_s:03d}"
                new_s = pd.DataFrame(
                    [
                        {
                            "Source_ID": sid,
                            "Source_Name": source_name,
                            "Source_Type": source_type,
                            "Publisher": "",
                            "Source_Version": "",
                            "DOI_or_URL": doi_or_url,
                            "Access_Date": date.today().isoformat(),
                            "Raw_Location": raw_location,
                            "Source_Reliability": reliability,
                            "Verification_Status": "Pending_DOI_Check" if source_type == "Literature_DOI" else "Verified_Structure_Only",
                            "Notes": notes_txt,
                        }
                    ],
                    columns=SOURCE_COLUMNS,
                )
                sources_df = pd.concat([sources_df, new_s], ignore_index=True)
                return sid

            now_str = datetime.now().isoformat(timespec="seconds")
            added_cnt = 0
            merged_cnt = 0
            committed_details: list[dict[str, Any]] = []
            audit_entries: list[dict[str, Any]] = []

            for q_idx, q_row in rows_to_commit:
                qid = str(q_row["Queue_ID"])
                incoming_check = {
                    "Name": q_row["Resolved_Name"] or q_row["Input_Name"],
                    "Aliases": q_row["Resolved_Aliases"],
                    "CAS": q_row["Resolved_CAS"],
                    "Raw_SMILES": q_row["Input_SMILES"] or q_row["Canonical_SMILES"],
                    "SMILES": q_row["Canonical_SMILES"],
                    "Molecule_Status": q_row["Molecule_Status"] or "Candidate",
                    "Notes": q_row["Notes"],
                }
                seen_keys = {m["InChIKey"] for m in reg.unique_molecules}
                v_res = validate_record(
                    incoming_check,
                    existing_inchikeys=seen_keys,
                    prop_dict=self.db_manager.prop_dict,
                )
                if not v_res["is_valid"]:
                    raise ValueError(
                        f"队列记录 {qid} 未通过写入前最终校验，已中止整批入库: {v_res['errors']}"
                    )

                # 注册来源（优先保留文献 Source_DOI；若无 DOI 且来自 PubChem 则关联 PubChem 来源）
                doi_val = _clean_cell(q_row.get("Source_DOI"))
                cid_val = _clean_cell(q_row.get("Candidate_CID"))
                if doi_val:
                    src_id = _ensure_source_in_memory(
                        source_name=f"Literature Candidate Source ({doi_val})",
                        source_type="Literature_DOI",
                        doi_or_url=doi_val,
                        raw_location=f"Stage 5.2 Confirmed Import ({qid})",
                        notes_txt=f"仅分子身份经人工确认 ({reviewer}, {now_str})",
                        reliability="Unassessed",
                    )
                elif cid_val:
                    src_id = _ensure_source_in_memory(
                        source_name="PubChem Compound Database (PUG REST API)",
                        source_type="Database_API",
                        doi_or_url="https://pubchem.ncbi.nlm.nih.gov/rest/pug",
                        raw_location=f"PubChem CID {cid_val}",
                        notes_txt="外部数据库提供分子身份，本地RDKit重算描述符并经人工确认入库",
                        reliability="High_Authoritative_DB",
                    )
                else:
                    src_id = _ensure_source_in_memory(
                        source_name="Stage 5 Researcher Confirmed Structure Import",
                        source_type="Manual_Curated",
                        doi_or_url="local://stage5/confirmed_structure_import",
                        raw_location=f"Queue {qid} ({q_row['Input_Channel']})",
                        notes_txt=f"ChemDraw/SMILES 结构经人工确认入库 ({reviewer})",
                        reliability="Curated_Local",
                    )

                origin_parts = [f"Stage5_{qid}"]
                if cid_val:
                    origin_parts.append(f"PubChem_CID:{cid_val}")
                if doi_val:
                    origin_parts.append(f"DOI:{doi_val}")
                origin_str = "|".join(origin_parts)

                note_parts = [p for p in [q_row["Notes"], q_row["Review_Note"]] if p]
                note_parts.append(f"[Confirmed:{reviewer}@{now_str}]")

                enriched = self.db_manager.build_enriched_molecule_record(
                    parsed=v_res["parsed"],
                    origin_id=origin_str,
                    source_id=src_id,
                    pubchem_cid=cid_val,
                    target_tags=q_row["Target_Tags"],
                    molecule_status=v_res["molecule_status"],
                    notes="; ".join(note_parts),
                    warnings=v_res["warnings"],
                )
                stored_rec, is_new = reg.register_or_merge(enriched)
                mol_id_assigned = str(stored_rec["Molecule_ID"])
                if is_new:
                    added_cnt += 1
                else:
                    merged_cnt += 1

                queue_df.at[q_idx, "Committed_Molecule_ID"] = mol_id_assigned
                queue_df.at[q_idx, "Committed_Source_ID"] = src_id
                queue_df.at[q_idx, "Committed_At"] = now_str

                committed_details.append(
                    {
                        "Queue_ID": qid,
                        "Molecule_ID": mol_id_assigned,
                        "Name": stored_rec["Name"],
                        "InChIKey": stored_rec["InChIKey"],
                        "Is_New": is_new,
                        "Source_ID": src_id,
                    }
                )
                audit_entries.append(
                    {
                        "Reviewed_At": now_str,
                        "Reviewer": reviewer,
                        "Target_Module": "Molecule_Commit",
                        "Queue_ID": qid,
                        "Entity_ID": mol_id_assigned,
                        "Action_Type": "Commit_New_Molecule" if is_new else "Commit_Merge_Duplicate",
                        "Changed_Fields": "data/molecules.csv; data/sources.csv",
                        "Before_Summary": f"Queue={qid}, Status=Identity_Confirmed",
                        "After_Summary": f"Molecule_ID={mol_id_assigned}, InChIKey={stored_rec['InChIKey']}, Source_ID={src_id}",
                        "Review_Reason": q_row["Review_Note"] or "人工确认通过后正式入库",
                    }
                )

            final_mols_df = pd.DataFrame(reg.unique_molecules)
            for col in MOLECULE_COLUMNS:
                if col not in final_mols_df.columns:
                    final_mols_df[col] = ""
            final_mols_df = final_mols_df[MOLECULE_COLUMNS]

            # 3. 临时文件校验与原子替换（若 simulate_write_failure=True，在替换前抛异常，原表丝毫不变！）
            backup_dir = commit_tables(self.data_dir, {
                mol_path: final_mols_df, src_path: sources_df[SOURCE_COLUMNS],
                self.queue_path: queue_df, self.audit_logger.audit_path: self.audit_logger.with_entries(audit_entries)
            }, "stage5_2_molecule_commit", fail_at=int(simulate_write_failure))

            return {
                "success": True,
                "added_count": added_cnt,
                "merged_duplicate_count": merged_cnt,
                "skipped_already_committed_count": skipped_already,
                "rejected_unconfirmed_count": rejected_unconfirmed,
                "total_db_molecules": len(final_mols_df),
                "backup_dir": backup_dir,
                "committed_records": committed_details,
                "message": (
                    f"正式入库完成：新增唯一分子 {added_cnt} 个，同构合并 {merged_cnt} 个；"
                    f"已备份至 {backup_dir.name}。"
                ),
            }
