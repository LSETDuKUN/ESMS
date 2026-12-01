"""分子结构指纹计算与相似性检索模块 (Morgan Fingerprint / ECFP Style)。

设计原则：
1. 默认采用 Morgan Fingerprint (`radius=2`, 即 ECFP4 等效半径，`n_bits=2048`，开启手性区分 `include_chirality=True`)。
2. 分子指纹属于离散高维结构编码，专门用于：
   - 分子间 Tanimoto 结构相似性度量；
   - 候选分子库内的相似分子检索 (Top-K Similarity Search)；
   - 后续基于指纹距离矩阵的独立结构聚类。
3. 严禁将 2048 维二值指纹直接拼接到 MW、TPSA 等连续型物理化学描述符矩阵中做 PCA！
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator


def _get_morgan_generator(
    radius: int = 2, n_bits: int = 2048, include_chirality: bool = True
) -> Any:
    return rdFingerprintGenerator.GetMorganGenerator(
        radius=radius,
        fpSize=n_bits,
        includeChirality=include_chirality,
    )


def calculate_morgan_fingerprint(
    smiles: str,
    radius: int = 2,
    n_bits: int = 2048,
    include_chirality: bool = True,
) -> dict[str, Any]:
    """计算单个分子的 Morgan Fingerprint。

    返回字典包含:
        - `is_valid`: 是否计算成功
        - `radius`, `n_bits`: 指纹参数
        - `on_bit_count`: 非零特征位数量（反映局部化学环境多样性）
        - `density`: 非零位占比 (`on_bit_count / n_bits`)
        - `on_bits`: 激活位索引列表 `list[int]`
        - `on_bits_str`: 分号分隔的稀疏位索引字符串（便于 CSV 紧凑可读追溯）
        - `bit_vect`: RDKit ExplicitBitVect 对象（用于快速 Tanimoto 运算）
        - `numpy_bits`: `np.ndarray` (shape=(n_bits,), dtype=uint8)
    """
    cleaned = (smiles or "").strip()
    if not cleaned or cleaned.lower() == "nan":
        return {
            "is_valid": False,
            "error": "SMILES 为空，无法生成分子指纹",
            "radius": radius,
            "n_bits": n_bits,
            "on_bit_count": 0,
            "density": 0.0,
            "on_bits": [],
            "on_bits_str": "",
            "bit_vect": None,
            "numpy_bits": np.zeros(n_bits, dtype=np.uint8),
        }

    mol = Chem.MolFromSmiles(cleaned, sanitize=True)
    if mol is None:
        return {
            "is_valid": False,
            "error": f"无效的 SMILES，无法生成分子指纹: {cleaned}",
            "radius": radius,
            "n_bits": n_bits,
            "on_bit_count": 0,
            "density": 0.0,
            "on_bits": [],
            "on_bits_str": "",
            "bit_vect": None,
            "numpy_bits": np.zeros(n_bits, dtype=np.uint8),
        }

    mol_clean = Chem.RemoveHs(mol)
    gen = _get_morgan_generator(
        radius=radius, n_bits=n_bits, include_chirality=include_chirality
    )
    bit_vect = gen.GetFingerprint(mol_clean)
    np_bits = gen.GetFingerprintAsNumPy(mol_clean).astype(np.uint8)
    on_bits = [int(i) for i in bit_vect.GetOnBits()]

    return {
        "is_valid": True,
        "error": "",
        "radius": radius,
        "n_bits": n_bits,
        "on_bit_count": len(on_bits),
        "density": round(len(on_bits) / float(n_bits), 6),
        "on_bits": on_bits,
        "on_bits_str": ";".join(str(b) for b in on_bits),
        "bit_vect": bit_vect,
        "numpy_bits": np_bits,
    }


def compute_tanimoto_similarity(
    smiles_a: str,
    smiles_b: str,
    radius: int = 2,
    n_bits: int = 2048,
) -> float | None:
    """计算两个分子之间的 Morgan 指纹 Tanimoto 相似度 [0.0, 1.0]。"""
    fp_a = calculate_morgan_fingerprint(smiles_a, radius=radius, n_bits=n_bits)
    fp_b = calculate_morgan_fingerprint(smiles_b, radius=radius, n_bits=n_bits)
    if not fp_a["is_valid"] or not fp_b["is_valid"]:
        return None
    sim = float(DataStructs.TanimotoSimilarity(fp_a["bit_vect"], fp_b["bit_vect"]))
    return round(sim, 4)


def build_fingerprint_datasets(
    molecules_df: pd.DataFrame,
    radius: int = 2,
    n_bits: int = 2048,
) -> tuple[pd.DataFrame, np.ndarray, pd.DataFrame]:
    """为分子表批量计算 Morgan 指纹，生成：
    1. 稀疏可读指纹元数据表 (`summary_df`, 含 Molecule_ID, InChIKey, On_Bit_Count, On_Bits_Indices)；
    2. 稠密二值指纹矩阵 (`bit_matrix`, shape=(N, n_bits), 供独立保存 `.npz`)；
    3. 分子间两两 Tanimoto 相似性矩阵表 (`similarity_df`)。
    """
    gen = _get_morgan_generator(radius=radius, n_bits=n_bits, include_chirality=True)
    summary_rows: list[dict[str, Any]] = []
    bit_vectors: list[Any] = []
    dense_rows: list[np.ndarray] = []
    labels: list[str] = []

    for _, row in molecules_df.iterrows():
        mol_id = str(row.get("Molecule_ID", ""))
        name = str(row.get("Name", ""))
        inchikey = str(row.get("InChIKey", ""))
        smiles = str(row.get("SMILES", "")).strip()

        mol = Chem.MolFromSmiles(smiles, sanitize=True) if smiles else None
        if mol is None:
            bit_vectors.append(None)
            dense_rows.append(np.zeros(n_bits, dtype=np.uint8))
            summary_rows.append(
                {
                    "Molecule_ID": mol_id,
                    "Name": name,
                    "InChIKey": inchikey,
                    "SMILES": smiles,
                    "FP_Type": f"Morgan_r{radius}_{n_bits}bits",
                    "Is_Valid": False,
                    "On_Bit_Count": 0,
                    "Bit_Density": 0.0,
                    "On_Bit_Indices": "",
                }
            )
        else:
            mol_clean = Chem.RemoveHs(mol)
            bv = gen.GetFingerprint(mol_clean)
            arr = gen.GetFingerprintAsNumPy(mol_clean).astype(np.uint8)
            on_bits = [int(i) for i in bv.GetOnBits()]
            bit_vectors.append(bv)
            dense_rows.append(arr)
            summary_rows.append(
                {
                    "Molecule_ID": mol_id,
                    "Name": name,
                    "InChIKey": inchikey,
                    "SMILES": smiles,
                    "FP_Type": f"Morgan_r{radius}_{n_bits}bits",
                    "Is_Valid": True,
                    "On_Bit_Count": len(on_bits),
                    "Bit_Density": round(len(on_bits) / float(n_bits), 6),
                    "On_Bit_Indices": ";".join(str(b) for b in on_bits),
                }
            )
        labels.append(f"{mol_id}:{name}")

    summary_df = pd.DataFrame(summary_rows)
    bit_matrix = (
        np.vstack(dense_rows) if dense_rows else np.zeros((0, n_bits), dtype=np.uint8)
    )

    n_mols = len(bit_vectors)
    sim_mat = np.zeros((n_mols, n_mols), dtype=float)
    for i in range(n_mols):
        for j in range(i, n_mols):
            if bit_vectors[i] is not None and bit_vectors[j] is not None:
                val = round(
                    float(DataStructs.TanimotoSimilarity(bit_vectors[i], bit_vectors[j])),
                    4,
                )
            else:
                val = np.nan
            sim_mat[i, j] = val
            sim_mat[j, i] = val

    similarity_df = pd.DataFrame(sim_mat, index=labels, columns=labels)
    similarity_df.insert(0, "Molecule", labels)
    return summary_df, bit_matrix, similarity_df


def search_similar_molecules(
    query_smiles: str,
    molecules_df: pd.DataFrame,
    top_k: int = 5,
    radius: int = 2,
    n_bits: int = 2048,
    exclude_exact_self: bool = False,
) -> pd.DataFrame:
    """在当前分子数据库中检索与输入 SMILES 最相似的前 top_k 个候选分子。"""
    q_fp = calculate_morgan_fingerprint(query_smiles, radius=radius, n_bits=n_bits)
    if not q_fp["is_valid"]:
        raise ValueError(q_fp["error"])

    gen = _get_morgan_generator(radius=radius, n_bits=n_bits, include_chirality=True)
    q_mol = Chem.RemoveHs(Chem.MolFromSmiles(query_smiles.strip()))
    q_inchikey = Chem.MolToInchiKey(q_mol)

    candidates: list[dict[str, Any]] = []
    for _, row in molecules_df.iterrows():
        ik = str(row.get("InChIKey", ""))
        if exclude_exact_self and ik == q_inchikey:
            continue
        smi = str(row.get("SMILES", "")).strip()
        mol = Chem.MolFromSmiles(smi, sanitize=True) if smi else None
        if mol is None:
            continue
        bv = gen.GetFingerprint(Chem.RemoveHs(mol))
        sim = round(float(DataStructs.TanimotoSimilarity(q_fp["bit_vect"], bv)), 4)
        candidates.append(
            {
                "Molecule_ID": row.get("Molecule_ID", ""),
                "Name": row.get("Name", ""),
                "Formula": row.get("Formula", ""),
                "SMILES": smi,
                "Functional_Groups": row.get("Functional_Groups", ""),
                "Tanimoto_Similarity": sim,
            }
        )

    res_df = pd.DataFrame(candidates)
    if res_df.empty:
        return res_df
    return res_df.sort_values(
        by=["Tanimoto_Similarity", "Molecule_ID"], ascending=[False, True]
    ).head(top_k).reset_index(drop=True)
