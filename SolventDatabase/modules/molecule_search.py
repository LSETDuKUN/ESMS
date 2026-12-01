"""分子外部检索与歧义判定模块 (PubChem Search & Disambiguation)。

核心策略：
1. 支持按 Preferred_CID（人工指定确认 CID）、SMILES、CAS、Name 检索 PubChem。
2. 若同时提供 Name 与 CAS 且二者在 PubChem 指向不同的 CID，自动拦截并归入“多候选歧义列表”待人工核验。
3. 若单次查询返回多个不同结构的候选 CID（超过 1 个唯一 InChIKey），严禁盲目选取第一个，
   统一标记为 `ambiguous` 并返回前若干个候选详情供人工确认。
4. 对唯一命中的化合物，使用本地 RDKit 重新解析其 SMILES 并与 PubChem 分子式交叉核验。
"""

from __future__ import annotations

from typing import Any

from .pubchem_client import PubChemClient
from .structure_parser import normalize_aliases, parse_molecule


class PubChemMoleculeSearcher:
    """封装单分子/候选条目的 PubChem 检索、交叉核验与歧义分类。"""

    def __init__(
        self,
        client: PubChemClient | None = None,
        max_ambiguous_preview: int = 5,
        fetch_synonyms: bool = True,
    ) -> None:
        self.client = client or PubChemClient()
        self.max_ambiguous_preview = max_ambiguous_preview
        self.fetch_synonyms = fetch_synonyms

    def search_candidate(self, candidate: dict[str, Any]) -> dict[str, Any]:
        """检索单条候选分子记录。

        输入字段支持:
            Candidate_ID, Name, CAS, SMILES (或 Input_SMILES), Preferred_CID, Category, Target_Tags, Notes

        返回状态 (`status`):
            - `matched_unique`: 唯一可信匹配，已通过本地 RDKit 结构与分子式交叉核验
            - `ambiguous`: 存在多个候选 CID 或 Name/CAS 冲突，需人工确认
            - `not_found`: PubChem 中未找到对应记录
            - `failed`: 网络/API 错误或结构校验失败
        """
        cand_id = str(candidate.get("Candidate_ID") or "").strip()
        name = str(candidate.get("Name") or "").strip()
        cas = str(candidate.get("CAS") or "").strip()
        smiles_in = str(
            candidate.get("SMILES") or candidate.get("Input_SMILES") or ""
        ).strip()
        preferred_cid_str = str(candidate.get("Preferred_CID") or "").strip()

        for attr_val in ("nan", "待填写", "none", "null"):
            if name.lower() == attr_val:
                name = ""
            if cas.lower() == attr_val:
                cas = ""
            if smiles_in.lower() == attr_val:
                smiles_in = ""
            if preferred_cid_str.lower() == attr_val:
                preferred_cid_str = ""

        # 路径 1：用户已人工确认 Preferred_CID
        if preferred_cid_str:
            try:
                cid_num = int(preferred_cid_str)
            except ValueError:
                return self._fail_result(
                    cand_id, name, cas, smiles_in, f"Preferred_CID 非法整数: {preferred_cid_str}"
                )
            return self._resolve_cids(
                candidate=candidate,
                cids=[cid_num],
                matched_by="Preferred_CID",
                conflict_reason="",
            )

        # 路径 2：提供了明确 SMILES -> 按结构精确查询 PubChem CID
        if smiles_in:
            s_res = self.client.get_cids_by_smiles(smiles_in)
            if s_res["status"] == "error":
                return self._fail_result(cand_id, name, cas, smiles_in, s_res["error"])
            if s_res["status"] == "not_found":
                return self._not_found_result(cand_id, name, cas, smiles_in, "SMILES")
            return self._resolve_cids(
                candidate=candidate,
                cids=s_res["cids"],
                matched_by="SMILES",
                conflict_reason="",
            )

        # 路径 3：按 CAS 与 Name 检索并做一致性交叉验证
        cas_cids: list[int] = []
        name_cids: list[int] = []

        if cas:
            c_res = self.client.get_cids_by_name(cas)
            if c_res["status"] == "error":
                return self._fail_result(cand_id, name, cas, smiles_in, c_res["error"])
            cas_cids = c_res["cids"]

        if name:
            n_res = self.client.get_cids_by_name(name)
            if n_res["status"] == "error":
                return self._fail_result(cand_id, name, cas, smiles_in, n_res["error"])
            name_cids = n_res["cids"]

        if not cas and not name:
            return self._fail_result(
                cand_id, name, cas, smiles_in, "Name、CAS、SMILES 与 Preferred_CID 均为空"
            )

        # 同时提供了 Name 和 CAS 时的交叉验证
        if cas and name:
            if cas_cids and name_cids:
                overlap = [c for c in cas_cids if c in set(name_cids)]
                if len(overlap) == 1:
                    return self._resolve_cids(
                        candidate=candidate,
                        cids=overlap,
                        matched_by="Name+CAS_Verified",
                        conflict_reason="",
                    )
                if len(overlap) > 1:
                    return self._resolve_cids(
                        candidate=candidate,
                        cids=overlap,
                        matched_by="Name+CAS_Multiple",
                        conflict_reason=f"Name 与 CAS 交集仍包含 {len(overlap)} 个候选 CID",
                    )
                # 无交集说明名称和 CAS 在 PubChem 指向不同物质，必须拦截！
                combined = list(dict.fromkeys(cas_cids[:3] + name_cids[:3]))
                return self._resolve_cids(
                    candidate=candidate,
                    cids=combined,
                    matched_by="Name_CAS_Conflict",
                    conflict_reason=(
                        f"输入名称 ({name} -> CID {name_cids[:3]}) 与 CAS ({cas} -> CID {cas_cids[:3]}) "
                        f"指向不同化合物，需人工核实"
                    ),
                )
            if cas_cids and not name_cids:
                return self._resolve_cids(
                    candidate=candidate,
                    cids=cas_cids,
                    matched_by="CAS_Only(Name_Not_Found)",
                    conflict_reason="",
                )
            if name_cids and not cas_cids:
                return self._resolve_cids(
                    candidate=candidate,
                    cids=name_cids,
                    matched_by="Name_Only(CAS_Not_Found)",
                    conflict_reason="",
                )
            return self._not_found_result(cand_id, name, cas, smiles_in, "Name+CAS")

        # 仅提供了 CAS 或仅提供了 Name
        active_cids = cas_cids if cas else name_cids
        via = "CAS" if cas else "Name"
        if not active_cids:
            return self._not_found_result(cand_id, name, cas, smiles_in, via)

        return self._resolve_cids(
            candidate=candidate,
            cids=active_cids,
            matched_by=via,
            conflict_reason="",
        )

    def _resolve_cids(
        self,
        candidate: dict[str, Any],
        cids: list[int],
        matched_by: str,
        conflict_reason: str,
    ) -> dict[str, Any]:
        """拉取候选 CID 的身份记录，判断是否唯一无歧义并用本地 RDKit 交叉核验。"""
        cand_id = str(candidate.get("Candidate_ID") or "").strip()
        name_in = str(candidate.get("Name") or "").strip()
        cas_in = str(candidate.get("CAS") or "").strip()
        if cas_in.lower() in {"nan", "待填写"}:
            cas_in = ""

        preview_cids = cids[: self.max_ambiguous_preview]
        prop_res = self.client.get_compound_identities(preview_cids)
        if prop_res["status"] != "ok" or not prop_res["records"]:
            return self._fail_result(
                cand_id,
                name_in,
                cas_in,
                "",
                prop_res["error"] or f"无法获取 CID {preview_cids} 的结构属性",
            )

        records = prop_res["records"]

        # 若存在显式冲突，或返回了超过 1 个 CID，进入多候选人工确认队列
        if conflict_reason or len(cids) > 1:
            reason = conflict_reason or f"检索返回 {len(cids)} 个候选 CID，需人工确认目标结构"
            return {
                "status": "ambiguous",
                "Candidate_ID": cand_id,
                "Input_Name": name_in,
                "Input_CAS": cas_in,
                "Matched_By": matched_by,
                "Total_Candidate_CIDs": len(cids),
                "Candidate_CIDs": cids,
                "Candidates_Preview": records,
                "Reason": reason,
            }

        # 唯一 CID 命中：执行本地 RDKit 结构解析与分子式一致性检查
        pub_rec = records[0]
        pub_smiles = pub_rec["PubChem_SMILES"]
        if not pub_smiles:
            return self._fail_result(
                cand_id, name_in, cas_in, "", f"CID {pub_rec['CID']} 未返回有效 SMILES"
            )

        syn_info = (
            self.client.get_synonyms_and_cas(pub_rec["CID"])
            if self.fetch_synonyms
            else {"cas": "", "aliases": []}
        )
        final_cas = cas_in or syn_info["cas"]
        primary_name = name_in or pub_rec["Title"] or pub_rec["IUPACName"]

        alias_pool: list[str] = []
        if pub_rec["Title"]:
            alias_pool.append(pub_rec["Title"])
        if pub_rec["IUPACName"]:
            alias_pool.append(pub_rec["IUPACName"])
        if candidate.get("Aliases"):
            alias_pool.extend(normalize_aliases("", candidate.get("Aliases")))
        alias_pool.extend(syn_info["aliases"][:5])

        parsed = parse_molecule(
            {
                "Name": primary_name,
                "Aliases": alias_pool,
                "CAS": final_cas,
                "Raw_SMILES": pub_smiles,
            }
        )
        if not parsed["is_valid"]:
            return self._fail_result(
                cand_id,
                name_in,
                final_cas,
                pub_smiles,
                f"本地 RDKit 无法解析 PubChem SMILES (CID={pub_rec['CID']}): {parsed['error']}",
            )

        # 核对 PubChem 分子式与 RDKit 解析分子式是否一致
        pub_formula = pub_rec["MolecularFormula"]
        if pub_formula and parsed["Formula"] != pub_formula:
            return self._fail_result(
                cand_id,
                name_in,
                final_cas,
                pub_smiles,
                f"分子式交叉校验不一致: PubChem={pub_formula} vs RDKit={parsed['Formula']} (CID={pub_rec['CID']})",
            )

        return {
            "status": "matched_unique",
            "Candidate_ID": cand_id,
            "Matched_By": matched_by,
            "PubChem_Record": pub_rec,
            "Parsed": parsed,
            "Target_Tags": str(candidate.get("Target_Tags") or "").strip(),
            "Category_Hint": str(candidate.get("Category") or "").strip(),
            "Notes": str(candidate.get("Notes") or "").strip(),
        }

    @staticmethod
    def _not_found_result(
        cand_id: str, name: str, cas: str, smiles: str, query_mode: str
    ) -> dict[str, Any]:
        return {
            "status": "not_found",
            "Candidate_ID": cand_id,
            "Input_Name": name,
            "Input_CAS": cas,
            "Input_SMILES": smiles,
            "Query_Mode": query_mode,
            "Reason": "PubChem 未检索到匹配化合物",
        }

    @staticmethod
    def _fail_result(
        cand_id: str, name: str, cas: str, smiles: str, error_msg: str
    ) -> dict[str, Any]:
        return {
            "status": "failed",
            "Candidate_ID": cand_id,
            "Input_Name": name,
            "Input_CAS": cas,
            "Input_SMILES": smiles,
            "Error": error_msg,
        }
