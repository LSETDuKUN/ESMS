"""分子描述符标准化与统计预处理模块 (Descriptor Standardization)。

核心设计原则：
1. 原始物理量纲数据 (`raw_df`) 与标准化无量纲数据 (`standardized_df`) 严格双轨独立保存，绝不覆盖原始描述符！
2. 仅对连续/数值型结构描述符执行标准化（默认使用 `config/descriptors.yaml` 中 `pca_include: true` 的特征，
   自动剔除与 `Molecular_Weight` 完全共线的 `Exact_Mass`，且绝不混入高维二值分子指纹）。
3. 稳健处理小样本边界情况：
   - 常数特征 / 零方差列（如全库无芳香环时 `Aromatic_Ring_Count` 标准差为 0）：标准化值安全置为 `0.0`，
     并在参数审计表中标记 `Zero_Variance_Flag=True`，避免产生 `NaN` 破坏后续 PCA 矩阵。
   - 缺失值保持 `NaN` 并单独统计缺失计数，绝不用均值静默插补掩盖计算异常。
   - 自动检测并记录 `|Z-score| > threshold`（默认 3.0）的极端分子编号供人工复核。
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from .descriptor_calculator import get_pca_feature_columns

IDENTITY_TRACE_COLUMNS: list[str] = [
    "Molecule_ID",
    "Name",
    "InChIKey",
    "SMILES",
    "Functional_Groups",
    "Matched_Rule_IDs",
    "Target_Tags",
]


def standardize_descriptors(
    raw_descriptors_df: pd.DataFrame,
    feature_columns: list[str] | None = None,
    method: str = "StandardScaler",
    zscore_outlier_threshold: float = 3.0,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """对描述符表执行标准化，返回 `(standardized_df, scaling_params_df)`。

    参数:
        raw_descriptors_df: 包含分子身份列与原始描述符列的 DataFrame（本函数绝不原地修改该输入表）。
        feature_columns: 待标准化的描述符列名列表；若为 None 则读取 `descriptors.yaml` 的 `pca_include` 列表。
        method: `"StandardScaler"` (均值0、总体标准差1，与 sklearn StandardScaler 一致)
                或 `"RobustScaler"` (中位数中心化、四分位距 IQR 缩放)。
        zscore_outlier_threshold: 判定极端值的 `|Z|` 阈值（默认 3.0）。

    返回:
        - `standardized_df`: 身份追溯列 + 标准化特征列（列名加 `Z_` 前缀以明确区分原始量纲列）
        - `scaling_params_df`: 每个特征的均值、标准差、中位数、IQR、极值、零方差标记及极端值分子清单
    """
    if method not in {"StandardScaler", "RobustScaler"}:
        raise ValueError(f"不支持的标准化方法: {method!r}，可选 'StandardScaler' 或 'RobustScaler'")

    active_features = feature_columns or get_pca_feature_columns()
    missing_cols = [c for c in active_features if c not in raw_descriptors_df.columns]
    if missing_cols:
        raise KeyError(f"输入数据缺少待标准化描述符列: {missing_cols}")

    trace_cols = [c for c in IDENTITY_TRACE_COLUMNS if c in raw_descriptors_df.columns]
    std_df = raw_descriptors_df[trace_cols].copy()
    mol_ids = (
        raw_descriptors_df["Molecule_ID"].astype(str).tolist()
        if "Molecule_ID" in raw_descriptors_df.columns
        else [f"ROW_{i + 1}" for i in range(len(raw_descriptors_df))]
    )

    param_rows: list[dict[str, Any]] = []

    for col in active_features:
        series_num = pd.to_numeric(raw_descriptors_df[col], errors="coerce")
        valid_mask = series_num.notna()
        valid_vals = series_num[valid_mask].to_numpy(dtype=float)

        valid_count = int(valid_mask.sum())
        missing_count = int((~valid_mask).sum())

        if valid_count == 0:
            std_df[f"Z_{col}"] = np.nan
            param_rows.append(
                {
                    "Feature": col,
                    "Scaled_Column": f"Z_{col}",
                    "Method": method,
                    "Valid_Count": 0,
                    "Missing_Count": missing_count,
                    "Mean": np.nan,
                    "Std_Pop": np.nan,
                    "Median": np.nan,
                    "IQR": np.nan,
                    "Min": np.nan,
                    "Max": np.nan,
                    "Zero_Variance_Flag": True,
                    "Outlier_Count": 0,
                    "Outlier_Molecule_IDs": "",
                }
            )
            continue

        mean_val = float(np.mean(valid_vals))
        std_val = float(np.std(valid_vals, ddof=0))
        median_val = float(np.median(valid_vals))
        q75, q25 = np.percentile(valid_vals, [75, 25])
        iqr_val = float(q75 - q25)
        min_val = float(np.min(valid_vals))
        max_val = float(np.max(valid_vals))

        is_zero_var = std_val < 1e-12
        scaled_series = pd.Series(np.nan, index=raw_descriptors_df.index, dtype=float)

        if is_zero_var:
            scaled_series.loc[valid_mask] = 0.0
        elif method == "StandardScaler":
            scaled_series.loc[valid_mask] = (series_num.loc[valid_mask] - mean_val) / std_val
        else:
            # RobustScaler: 若离散整数特征 IQR 为 0 但标准差非 0（如稀疏非零特征 HBD），回退使用 std_val 避免除零
            denom = iqr_val if iqr_val > 1e-12 else std_val
            scaled_series.loc[valid_mask] = (series_num.loc[valid_mask] - median_val) / denom

        std_df[f"Z_{col}"] = scaled_series.round(6)

        # 基于标准 Z-score 识别极端离群分子以便人工审查
        outlier_ids: list[str] = []
        if not is_zero_var:
            z_check = (series_num - mean_val) / std_val
            for idx_pos, z_val in enumerate(z_check.tolist()):
                if pd.notna(z_val) and abs(float(z_val)) > zscore_outlier_threshold:
                    outlier_ids.append(f"{mol_ids[idx_pos]}({z_val:+.2f})")

        param_rows.append(
            {
                "Feature": col,
                "Scaled_Column": f"Z_{col}",
                "Method": method,
                "Valid_Count": valid_count,
                "Missing_Count": missing_count,
                "Mean": round(mean_val, 6),
                "Std_Pop": round(std_val, 6),
                "Median": round(median_val, 6),
                "IQR": round(iqr_val, 6),
                "Min": round(min_val, 6),
                "Max": round(max_val, 6),
                "Zero_Variance_Flag": is_zero_var,
                "Outlier_Count": len(outlier_ids),
                "Outlier_Molecule_IDs": "; ".join(outlier_ids),
            }
        )

    scaling_params_df = pd.DataFrame(param_rows)
    return std_df, scaling_params_df
