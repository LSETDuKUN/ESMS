"""分子结构解析模块：解析输入的分子标识与结构，保留原始 SMILES 与规范化 SMILES，
并检测盐/多组分、净电荷/质子化状态、立体异构中心及互变异构特征。
"""

from __future__ import annotations

import re
from typing import Any

from rdkit import Chem, RDLogger
from rdkit.Chem import inchi, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

# 抑制 RDKit 底层控制台告警，统一由返回字典报告错误
RDLogger.DisableLog("rdApp.error")
RDLogger.DisableLog("rdApp.warning")

CAS_PATTERN = re.compile(r"^\d{2,7}-\d{2}-\d$")
_TAUTOMER_ENUMERATOR = rdMolStandardize.TautomerEnumerator()


def normalize_aliases(primary_name: str, raw_aliases: str | list[str] | None) -> list[str]:
    """清理解析分子别名列表，剔除空白与重复项（大小写不敏感去重，保留原始大小写）。"""
    candidates: list[str] = []
    if isinstance(raw_aliases, str) and raw_aliases.strip():
        for part in re.split(r"[;|]", raw_aliases):
            cleaned = part.strip()
            if cleaned:
                candidates.append(cleaned)
    elif isinstance(raw_aliases, list):
        for item in raw_aliases:
            cleaned = str(item).strip()
            if cleaned:
                candidates.append(cleaned)

    seen_lower: set[str] = set()
    if primary_name and primary_name.strip():
        seen_lower.add(primary_name.strip().lower())

    unique_aliases: list[str] = []
    for alias in candidates:
        key = alias.lower()
        if key not in seen_lower:
            seen_lower.add(key)
            unique_aliases.append(alias)
    return unique_aliases


def validate_cas_checksum(cas_number: str) -> bool:
    """校验 CAS 号格式与校验位（如 64-17-5）。空值视为未提供（不由本函数判错）。"""
    cleaned = (cas_number or "").strip()
    if not cleaned:
        return True
    if not CAS_PATTERN.match(cleaned):
        return False
    digits_part, check_digit_str = cleaned.rsplit("-", 1)
    digits = digits_part.replace("-", "")
    check_digit = int(check_digit_str)
    total = sum(int(ch) * idx for idx, ch in enumerate(reversed(digits), start=1))
    return (total % 10) == check_digit


def _load_rdkit_mol(structure_str: str) -> tuple[Chem.Mol | None, str]:
    """支持从 SMILES 或 InChI 字符串构建 RDKit Mol 对象。"""
    text = (structure_str or "").strip()
    if not text:
        return None, "未提供分子结构字符串（SMILES 或 InChI 为空）"

    if text.startswith("InChI="):
        mol = inchi.MolFromInchi(text, sanitize=True, removeHs=True)
        if mol is None:
            return None, f"无法解析 InChI 结构: {text}"
        return mol, ""

    mol = Chem.MolFromSmiles(text, sanitize=True)
    if mol is None:
        return None, f"无法解析 SMILES 结构: {text}"
    return mol, ""


def inspect_chemical_state(mol: Chem.Mol, canonical_smiles: str) -> dict[str, Any]:
    """检测分子的组分状态（盐/混合物）、形式电荷/质子化状态、手性立体中心和互变异构规范式。

    设计原则：
    只做精确标注与预警，绝不静默脱盐或剥离立体构型，防止将锂盐、离子液体或特定立体异构体误合并。
    """
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    fragment_count = len(frags)
    formal_charge = int(Chem.GetFormalCharge(mol))
    has_charged_atoms = any(atom.GetFormalCharge() != 0 for atom in mol.GetAtoms())

    chiral_centers = Chem.FindMolChiralCenters(
        mol, includeUnassigned=True, useLegacyImplementation=False
    )
    assigned_stereo = sum(1 for _, tag in chiral_centers if tag != "?")
    unassigned_stereo = sum(1 for _, tag in chiral_centers if tag == "?")

    # 计算标准互变异构体 SMILES，检查输入互变异构式是否与 RDKit 标准互变异构体不同
    try:
        canon_taut_mol = _TAUTOMER_ENUMERATOR.Canonicalize(mol)
        tautomer_canonical_smiles = Chem.MolToSmiles(
            canon_taut_mol, canonical=True, isomericSmiles=True
        )
        is_noncanonical_tautomer = tautomer_canonical_smiles != canonical_smiles
    except Exception:
        tautomer_canonical_smiles = canonical_smiles
        is_noncanonical_tautomer = False

    flags: list[str] = []
    if fragment_count > 1:
        flags.append(f"MultiComponent_Or_Salt({fragment_count}_frags)")
    if formal_charge != 0:
        flags.append(f"NetCharge({formal_charge:+d})")
    elif has_charged_atoms and fragment_count == 1:
        flags.append("Zwitterion_Or_Polarized")

    if assigned_stereo > 0:
        flags.append(f"Stereo_Specified({assigned_stereo})")
    if unassigned_stereo > 0:
        flags.append(f"Stereo_Unspecified({unassigned_stereo})")
    if is_noncanonical_tautomer:
        flags.append("Tautomer_Variant")

    if not flags:
        flags.append("Neutral_Single_Component")

    return {
        "fragment_count": fragment_count,
        "formal_charge": formal_charge,
        "assigned_stereo_centers": assigned_stereo,
        "unassigned_stereo_centers": unassigned_stereo,
        "tautomer_canonical_smiles": tautomer_canonical_smiles,
        "is_noncanonical_tautomer": is_noncanonical_tautomer,
        "structure_flags": flags,
        "structure_flags_str": "; ".join(flags),
    }


def parse_molecule(input_data: str | dict[str, Any]) -> dict[str, Any]:
    """解析输入的分子结构和基本身份信息，同时保留原始结构字符串与标准化 SMILES。"""
    if isinstance(input_data, str):
        raw_structure = input_data.strip()
        name = ""
        raw_aliases: str | list[str] = ""
        cas = ""
    elif isinstance(input_data, dict):
        raw_structure = str(
            input_data.get("Raw_SMILES")
            or input_data.get("Input_SMILES")
            or input_data.get("SMILES")
            or input_data.get("InChI")
            or ""
        ).strip()
        name = str(input_data.get("Name") or "").strip()
        raw_aliases = input_data.get("Aliases") or ""
        cas = str(input_data.get("CAS") or "").strip()
    else:
        return {
            "is_valid": False,
            "error": f"不支持的输入类型: {type(input_data).__name__}",
            "Name": "",
            "Aliases": [],
            "Aliases_Str": "",
            "CAS": "",
            "CAS_Valid": False,
            "Raw_SMILES": "",
            "Input_Structure": "",
            "Canonical_SMILES": "",
            "Tautomer_Canonical_SMILES": "",
            "InChI": "",
            "InChIKey": "",
            "InChIKey_Connectivity": "",
            "Formula": "",
            "Structure_Flags": "",
        }

    if name.lower() == "nan":
        name = ""
    if cas.lower() == "nan":
        cas = ""
    if isinstance(raw_aliases, str) and raw_aliases.strip().lower() == "nan":
        raw_aliases = ""
    if raw_structure.lower() == "nan":
        raw_structure = ""

    aliases_list = normalize_aliases(name, raw_aliases)
    cas_valid = validate_cas_checksum(cas)

    mol, err_msg = _load_rdkit_mol(raw_structure)
    if mol is None:
        return {
            "is_valid": False,
            "error": err_msg,
            "Name": name,
            "Aliases": aliases_list,
            "Aliases_Str": "; ".join(aliases_list),
            "CAS": cas,
            "CAS_Valid": cas_valid,
            "Raw_SMILES": raw_structure,
            "Input_Structure": raw_structure,
            "Canonical_SMILES": "",
            "Tautomer_Canonical_SMILES": "",
            "InChI": "",
            "InChIKey": "",
            "InChIKey_Connectivity": "",
            "Formula": "",
            "Structure_Flags": "",
        }

    mol_clean = Chem.RemoveHs(mol)
    canonical_smiles = Chem.MolToSmiles(mol_clean, canonical=True, isomericSmiles=True)
    mol_inchi = inchi.MolToInchi(mol_clean) or ""
    mol_inchikey = (
        inchi.InchiToInchiKey(mol_inchi) if mol_inchi else Chem.MolToInchiKey(mol_clean)
    )
    connectivity_block = mol_inchikey.split("-")[0] if "-" in mol_inchikey else mol_inchikey[:14]
    formula = rdMolDescriptors.CalcMolFormula(mol_clean)
    state_info = inspect_chemical_state(mol_clean, canonical_smiles)

    return {
        "is_valid": True,
        "error": "",
        "Name": name or canonical_smiles,
        "Aliases": aliases_list,
        "Aliases_Str": "; ".join(aliases_list),
        "CAS": cas,
        "CAS_Valid": cas_valid,
        "Raw_SMILES": raw_structure,
        "Input_Structure": raw_structure,
        "Canonical_SMILES": canonical_smiles,
        "Tautomer_Canonical_SMILES": state_info["tautomer_canonical_smiles"],
        "InChI": mol_inchi,
        "InChIKey": mol_inchikey,
        "InChIKey_Connectivity": connectivity_block,
        "Formula": formula,
        "Structure_Flags": state_info["structure_flags_str"],
        "State_Detail": state_info,
    }
