"""结构去重、近亲变体识别与多别名/多目标标签合并模块。

设计原则：
1. 完整 27 位 InChIKey 完全相同 -> 确认为同一化学物种，合并别名 (Aliases)、多目标标签 (Target_Tags) 与原始 SMILES 记录，不重复计数。
2. 前 14 位连接层 (InChIKey_Connectivity) 相同但完整 InChIKey 不同 -> 属于立体异构体、同位素或不同质子化状态，
   在电解液研究中性质可能存在差异，严禁静默合并覆盖！保留为独立分子记录，同时写入变体关联告警日志。
"""

from __future__ import annotations

import re
from typing import Any

from .structure_parser import normalize_aliases


def merge_semicolon_tags(*tag_strings: str) -> str:
    """合并分号或竖线分隔的标签（如多研究目标 Target_Tags），大小写不敏感去重并保序。"""
    seen: set[str] = set()
    result: list[str] = []
    for raw in tag_strings:
        if not raw or str(raw).strip().lower() == "nan":
            continue
        for item in re.split(r"[;|,]", str(raw)):
            cleaned = item.strip()
            if cleaned and cleaned.lower() not in seen:
                seen.add(cleaned.lower())
                result.append(cleaned)
    return "; ".join(result)


class DuplicateRegistry:
    """维护唯一分子结构索引（完整 InChIKey 主键 + 14 位骨架连接层二级索引）。"""

    def __init__(self) -> None:
        self._by_inchikey: dict[str, dict[str, Any]] = {}
        self._by_connectivity: dict[str, list[str]] = {}
        self._merge_events: list[dict[str, Any]] = []
        self._variant_events: list[dict[str, Any]] = []

    @property
    def unique_molecules(self) -> list[dict[str, Any]]:
        """返回去重后的唯一分子记录列表。"""
        return list(self._by_inchikey.values())

    @property
    def merge_events(self) -> list[dict[str, Any]]:
        """返回完全同构（27 位 InChIKey 相同）的合并审计日志。"""
        return list(self._merge_events)

    @property
    def variant_events(self) -> list[dict[str, Any]]:
        """返回骨架相同但立体/质子化状态不同（未强行合并）的近亲变体日志。"""
        return list(self._variant_events)

    def has_inchikey(self, inchikey: str) -> bool:
        return bool(inchikey) and inchikey in self._by_inchikey

    def get_by_inchikey(self, inchikey: str) -> dict[str, Any] | None:
        return self._by_inchikey.get(inchikey)

    def find_connectivity_relatives(self, inchikey: str) -> list[dict[str, Any]]:
        """查找前 14 位骨架相同但完整 InChIKey 不同的已入库近亲分子（立体异构或质子化变体）。"""
        if not inchikey:
            return []
        conn = inchikey.split("-")[0]
        relatives: list[dict[str, Any]] = []
        for ik in self._by_connectivity.get(conn, []):
            if ik != inchikey and ik in self._by_inchikey:
                relatives.append(self._by_inchikey[ik])
        return relatives

    def register_or_merge(self, parsed_record: dict[str, Any]) -> tuple[dict[str, Any], bool]:
        """注册新分子或将其合并至已有相同完整 InChIKey 的记录中。

        返回:
            (merged_or_created_record, is_new_molecule)
        """
        inchikey = (parsed_record.get("InChIKey") or "").strip()
        if not inchikey:
            raise ValueError("无法对缺少 InChIKey 的记录执行结构去重")

        conn = inchikey.split("-")[0]

        if inchikey not in self._by_inchikey:
            new_index = len(self._by_inchikey) + 1
            mol_id = parsed_record.get("Molecule_ID") or f"MOL_{new_index:04d}"
            raw_smiles = (
                parsed_record.get("Raw_SMILES")
                or parsed_record.get("Input_Structure")
                or parsed_record.get("SMILES")
                or ""
            ).strip()

            stored = {
                **parsed_record,
                "Molecule_ID": mol_id,
                "Raw_SMILES": raw_smiles,
                "Target_Tags": merge_semicolon_tags(parsed_record.get("Target_Tags", "")),
                "Aliases_List": normalize_aliases(
                    parsed_record.get("Name", ""),
                    parsed_record.get("Aliases", ""),
                ),
            }
            stored["Aliases"] = "; ".join(stored["Aliases_List"])

            # 检查是否存在同骨架但不同立体构型或不同质子化态的已入库分子
            relatives = self.find_connectivity_relatives(inchikey)
            if relatives:
                rel_ids = [r["Molecule_ID"] for r in relatives]
                same_proton = all(r["InChIKey"][-1] == inchikey[-1] for r in relatives)
                variant_kind = (
                    "Stereo_Or_Isotope_Variant"
                    if same_proton
                    else "Protonation_Or_Charge_Variant"
                )
                flag_note = f"{variant_kind}_Of({','.join(rel_ids)})"
                prev_flags = (stored.get("Structure_Flags") or "").strip()
                stored["Structure_Flags"] = (
                    f"{prev_flags}; {flag_note}".strip("; ") if prev_flags else flag_note
                )
                self._variant_events.append(
                    {
                        "New_Molecule_ID": mol_id,
                        "New_Name": stored.get("Name", ""),
                        "New_InChIKey": inchikey,
                        "Related_Molecule_IDs": "; ".join(rel_ids),
                        "Variant_Kind": variant_kind,
                    }
                )

            self._by_inchikey[inchikey] = stored
            self._by_connectivity.setdefault(conn, []).append(inchikey)
            return stored, True

        # 完整 27 位 InChIKey 完全一致：合并别名、保留原始 SMILES 历史、合并多目标标签
        existing = self._by_inchikey[inchikey]
        incoming_name = (parsed_record.get("Name") or "").strip()
        incoming_aliases = normalize_aliases("", parsed_record.get("Aliases", ""))

        candidate_aliases: list[str] = list(existing.get("Aliases_List", []))
        if incoming_name:
            candidate_aliases.append(incoming_name)
        candidate_aliases.extend(incoming_aliases)

        merged_aliases = normalize_aliases(existing.get("Name", ""), candidate_aliases)
        existing["Aliases_List"] = merged_aliases
        existing["Aliases"] = "; ".join(merged_aliases)

        # 合并多目标标签 Target_Tags（允许同一分子同时服务于阻燃、耐高温、高电压等多个目标）
        existing["Target_Tags"] = merge_semicolon_tags(
            existing.get("Target_Tags", ""),
            parsed_record.get("Target_Tags", ""),
        )

        # 保留不同的原始输入 SMILES 以便溯源
        incoming_raw_smiles = (
            parsed_record.get("Raw_SMILES")
            or parsed_record.get("Input_Structure")
            or ""
        ).strip()
        existing_raw_smiles = (existing.get("Raw_SMILES") or "").strip()
        if incoming_raw_smiles and incoming_raw_smiles not in existing_raw_smiles.split("; "):
            existing["Raw_SMILES"] = (
                f"{existing_raw_smiles}; {incoming_raw_smiles}"
                if existing_raw_smiles
                else incoming_raw_smiles
            )

        # 补充 PubChem_CID
        incoming_cid = str(parsed_record.get("PubChem_CID") or "").strip()
        existing_cid = str(existing.get("PubChem_CID") or "").strip()
        if incoming_cid and not existing_cid:
            existing["PubChem_CID"] = incoming_cid

        # 核对 CAS
        incoming_cas = (parsed_record.get("CAS") or "").strip()
        existing_cas = (existing.get("CAS") or "").strip()
        cas_conflict = False
        if incoming_cas and not existing_cas:
            existing["CAS"] = incoming_cas
        elif incoming_cas and existing_cas and incoming_cas != existing_cas:
            cas_conflict = True
            note_addition = f"CAS冲突待核查({existing_cas} vs {incoming_cas})"
            prev_notes = (existing.get("Notes") or "").strip()
            if note_addition not in prev_notes:
                existing["Notes"] = f"{prev_notes}; {note_addition}".strip("; ")

        # 追踪记录来源
        prev_origin = (existing.get("Record_Origin") or "").strip()
        new_origin = (parsed_record.get("Record_Origin") or "").strip()
        if new_origin and new_origin not in prev_origin.split("; "):
            existing["Record_Origin"] = (
                f"{prev_origin}; {new_origin}" if prev_origin else new_origin
            )

        prev_src = (existing.get("Source_ID") or "").strip()
        new_src = (parsed_record.get("Source_ID") or "").strip()
        if new_src and new_src not in prev_src.split("; "):
            existing["Source_ID"] = f"{prev_src}; {new_src}" if prev_src else new_src

        self._merge_events.append(
            {
                "InChIKey": inchikey,
                "Target_Molecule_ID": existing["Molecule_ID"],
                "Primary_Name": existing["Name"],
                "Merged_Name": incoming_name,
                "Incoming_Raw_SMILES": incoming_raw_smiles,
                "Merged_Aliases": existing["Aliases"],
                "CAS_Conflict": cas_conflict,
                "Incoming_Origin": new_origin,
            }
        )
        return existing, False
