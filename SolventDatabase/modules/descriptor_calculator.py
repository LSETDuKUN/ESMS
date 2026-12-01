"""分子描述符计算模块：基于 RDKit 计算第一层核心二维描述符与物理定义明确的三维范德华体积。

设计原则：
1. 核心 12 项二维拓扑描述符 (DESCRIPTOR_COLUMNS) 对所有有效单分子/多组分结构 100% 确定性计算。
2. `RDKit_Crippen_LogP` 明确标识算法来源，不与实验 LogP 混淆。
3. 扩展描述符 `RDKit_VdW_Volume_3D`（单位 Å³）采用明确的物理协议：
   加显式氢 -> ETKDGv3 (randomSeed=42) 三维嵌入 -> MMFF94s/UFF 力场弛豫 -> Bondi 半径 0.2 Å 网格体积积分。
   仅对中性单组分分子计算；若为多组分盐或三维嵌入失败，严格返回 None，不用经验估算值冒充。
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml
from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, GraphDescriptors, Lipinski, rdMolDescriptors

DEFAULT_DESCRIPTOR_CONFIG = Path(__file__).resolve().parent.parent / "config" / "descriptors.yaml"

DESCRIPTOR_COLUMNS: list[str] = [
    "Molecular_Weight",
    "Exact_Mass",
    "TPSA",
    "HBD",
    "HBA",
    "RDKit_Crippen_LogP",
    "Rotatable_Bonds",
    "Heavy_Atom_Count",
    "Ring_Count",
    "Aromatic_Ring_Count",
    "Fraction_Csp3",
    "Bertz_CT",
]

EXTENDED_DESCRIPTOR_COLUMNS: list[str] = [
    "RDKit_VdW_Volume_3D",
]


def load_descriptor_config(config_path: str | Path | None = None) -> dict[str, Any]:
    """读取 config/descriptors.yaml 描述符规范与统计纳入配置。"""
    path = Path(config_path) if config_path else DEFAULT_DESCRIPTOR_CONFIG
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8") as f:
        return yaml.safe_load(f) or {}


def get_pca_feature_columns(config_path: str | Path | None = None) -> list[str]:
    """从配置获取推荐纳入标准化与 PCA 分析的连续描述符列表（自动排除如 Exact_Mass 等完全共线项）。"""
    cfg = load_descriptor_config(config_path)
    core_list = cfg.get("core_2d_descriptors", [])
    if not core_list:
        return [c for c in DESCRIPTOR_COLUMNS if c != "Exact_Mass"]
    return [item["name"] for item in core_list if item.get("pca_include", True)]


def calculate_3d_vdw_volume(mol_clean: Chem.Mol, random_seed: int = 42) -> float | None:
    """按固定可复现协议计算单组分分子的 Bondi 范德华三维体积 (Å³)。"""
    # 多组分盐/离子对各碎片间气相距离不确定，不强行算单一体积
    if len(Chem.GetMolFrags(mol_clean)) != 1:
        return None

    mol_3d = Chem.AddHs(mol_clean)
    params = AllChem.ETKDGv3()
    params.randomSeed = random_seed
    embed_status = AllChem.EmbedMolecule(mol_3d, params)
    if embed_status != 0:
        # 小环或高张力分子开启随机坐标回退重试（仍固定随机种子保证可复现）
        params_retry = AllChem.ETKDGv3()
        params_retry.randomSeed = random_seed
        params_retry.useRandomCoords = True
        embed_status = AllChem.EmbedMolecule(mol_3d, params_retry)
        if embed_status != 0:
            return None

    try:
        if AllChem.MMFFHasAllMoleculeParams(mol_3d):
            AllChem.MMFFOptimizeMolecule(mol_3d, mmffVariant="MMFF94s", maxIters=200)
        elif AllChem.UFFHasAllMoleculeParams(mol_3d):
            AllChem.UFFOptimizeMolecule(mol_3d, maxIters=200)
        vol = float(AllChem.ComputeMolVolume(mol_3d, confId=0, gridSpacing=0.2, boxMargin=2.0))
        return round(vol, 2)
    except Exception:
        return None


def calculate_descriptors(
    smiles: str,
    include_3d_volume: bool = False,
) -> dict[str, Any]:
    """计算基础结构描述符（及可选的三维范德华体积扩展描述符）。

    参数:
        smiles: 分子的 SMILES 字符串。
        include_3d_volume: 是否同时计算扩展描述符 `RDKit_VdW_Volume_3D` (Å³)。

    返回:
        包含描述符键值及计算状态 (`is_valid`, `error`) 的字典。
    """
    cleaned = (smiles or "").strip()
    empty_result: dict[str, Any] = {col: None for col in DESCRIPTOR_COLUMNS}
    if include_3d_volume:
        empty_result["RDKit_VdW_Volume_3D"] = None

    if not cleaned or cleaned.lower() == "nan":
        return {
            "is_valid": False,
            "error": "SMILES 为空，无法计算描述符",
            **empty_result,
        }

    mol = Chem.MolFromSmiles(cleaned, sanitize=True)
    if mol is None:
        return {
            "is_valid": False,
            "error": f"无效的 SMILES，无法计算描述符: {cleaned}",
            **empty_result,
        }

    mol_clean = Chem.RemoveHs(mol)

    result: dict[str, Any] = {
        "is_valid": True,
        "error": "",
        "Formula": rdMolDescriptors.CalcMolFormula(mol_clean),
        "Molecular_Weight": round(float(Descriptors.MolWt(mol_clean)), 4),
        "Exact_Mass": round(float(Descriptors.ExactMolWt(mol_clean)), 6),
        "TPSA": round(float(Descriptors.TPSA(mol_clean)), 2),
        "HBD": int(Lipinski.NumHDonors(mol_clean)),
        "HBA": int(Lipinski.NumHAcceptors(mol_clean)),
        "RDKit_Crippen_LogP": round(float(Crippen.MolLogP(mol_clean)), 4),
        "Rotatable_Bonds": int(Lipinski.NumRotatableBonds(mol_clean)),
        "Heavy_Atom_Count": int(Lipinski.HeavyAtomCount(mol_clean)),
        "Ring_Count": int(rdMolDescriptors.CalcNumRings(mol_clean)),
        "Aromatic_Ring_Count": int(rdMolDescriptors.CalcNumAromaticRings(mol_clean)),
        "Fraction_Csp3": round(float(rdMolDescriptors.CalcFractionCSP3(mol_clean)), 4),
        "Bertz_CT": round(float(GraphDescriptors.BertzCT(mol_clean)), 2),
    }

    if include_3d_volume:
        result["RDKit_VdW_Volume_3D"] = calculate_3d_vdw_volume(mol_clean)

    return result
