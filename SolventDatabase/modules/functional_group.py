"""官能团规则管理、复合官能团核验与二值特征矩阵生成模块。"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd
import yaml
from rdkit import Chem

DEFAULT_CONFIG_PATH = Path(__file__).resolve().parent.parent / "config" / "functional_groups.yaml"


def _read_yaml_raw(config_path: str | Path | None = None) -> dict[str, Any]:
    path = Path(config_path) if config_path else DEFAULT_CONFIG_PATH
    if not path.exists():
        raise FileNotFoundError(f"未找到官能团规则配置文件: {path}")
    with path.open("r", encoding="utf-8") as f:
        return yaml.safe_load(f) or {}


def load_functional_group_rules(config_path: str | Path | None = None) -> list[dict[str, Any]]:
    """加载 YAML 中的官能团识别规则并预编译 SMARTS 模式。"""
    data = _read_yaml_raw(config_path)

    compiled_rules: list[dict[str, Any]] = []
    for raw_rule in data.get("rules", []):
        smarts_str = raw_rule.get("smarts", "")
        pattern = Chem.MolFromSmarts(smarts_str)
        if pattern is None:
            raise ValueError(f"规则 {raw_rule.get('rule_id')} 的 SMARTS 无效: {smarts_str}")

        exclude_patterns: list[Chem.Mol] = []
        for ex_smarts in raw_rule.get("exclude_smarts", []) or []:
            ex_pat = Chem.MolFromSmarts(ex_smarts)
            if ex_pat is None:
                raise ValueError(
                    f"规则 {raw_rule.get('rule_id')} 的排除 SMARTS 无效: {ex_smarts}"
                )
            exclude_patterns.append(ex_pat)

        compiled_rules.append(
            {
                **raw_rule,
                "_compiled_smarts": pattern,
                "_compiled_excludes": exclude_patterns,
            }
        )
    return compiled_rules


def identify_functional_groups(
    smiles: str,
    config_path: str | Path | None = None,
    rules: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """根据经过验证的规则识别分子中的全部官能团类别，并返回可追溯的规则编号与出现频次。"""
    cleaned = (smiles or "").strip()
    if not cleaned or cleaned.lower() == "nan":
        return {
            "is_valid": False,
            "error": "SMILES 为空，无法识别官能团",
            "matched_categories": [],
            "matched_labels_zh": [],
            "matched_rule_ids": [],
            "trace_summary": "",
            "matches": [],
        }

    mol = Chem.MolFromSmiles(cleaned, sanitize=True)
    if mol is None:
        return {
            "is_valid": False,
            "error": f"无效的 SMILES，无法识别官能团: {cleaned}",
            "matched_categories": [],
            "matched_labels_zh": [],
            "matched_rule_ids": [],
            "trace_summary": "",
            "matches": [],
        }

    mol_clean = Chem.RemoveHs(mol)
    active_rules = rules if rules is not None else load_functional_group_rules(config_path)

    matches: list[dict[str, Any]] = []
    for rule in active_rules:
        sub_matches = mol_clean.GetSubstructMatches(rule["_compiled_smarts"])
        if not sub_matches:
            continue

        excluded = any(
            mol_clean.HasSubstructMatch(ex_pat) for ex_pat in rule["_compiled_excludes"]
        )
        if excluded:
            continue

        matches.append(
            {
                "rule_id": rule["rule_id"],
                "category": rule["category"],
                "label_zh": rule.get("label_zh", rule["category"]),
                "recognition_method": rule.get("recognition_method", "SMARTS"),
                "validation_status": rule.get("validation_status", "未注明"),
                "match_count": len(sub_matches),
                "atom_indices": [list(t) for t in sub_matches],
            }
        )

    matched_categories = [m["category"] for m in matches]
    matched_labels_zh = [m["label_zh"] for m in matches]
    matched_rule_ids = [m["rule_id"] for m in matches]
    trace_summary = "; ".join(f"{m['rule_id']}:{m['category']}" for m in matches)

    return {
        "is_valid": True,
        "error": "",
        "matched_categories": matched_categories,
        "matched_labels_zh": matched_labels_zh,
        "matched_rule_ids": matched_rule_ids,
        "trace_summary": trace_summary or "Unclassified",
        "matches": matches,
    }


def verify_rule_examples(config_path: str | Path | None = None) -> list[dict[str, Any]]:
    """全量自检：检查每条规则是否均具备正反例、正反例是否零误判，以及复合多官能团用例是否完全吻合。"""
    raw_data = _read_yaml_raw(config_path)
    rules = load_functional_group_rules(config_path)
    issues: list[dict[str, Any]] = []

    for rule in rules:
        rid = rule["rule_id"]
        pos_list = rule.get("positive_examples", []) or []
        neg_list = rule.get("negative_examples", []) or []

        if not pos_list:
            issues.append({"rule_id": rid, "type": "missing_positive_examples"})
        if not neg_list:
            issues.append({"rule_id": rid, "type": "missing_negative_examples"})

        for pos in pos_list:
            res = identify_functional_groups(pos["smiles"], rules=rules)
            if rid not in res["matched_rule_ids"]:
                issues.append(
                    {
                        "rule_id": rid,
                        "type": "positive_example_missed",
                        "example_name": pos.get("name", ""),
                        "smiles": pos.get("smiles", ""),
                    }
                )
        for neg in neg_list:
            res = identify_functional_groups(neg["smiles"], rules=rules)
            if rid in res["matched_rule_ids"]:
                issues.append(
                    {
                        "rule_id": rid,
                        "type": "negative_example_false_positive",
                        "example_name": neg.get("name", ""),
                        "smiles": neg.get("smiles", ""),
                    }
                )

    for mg in raw_data.get("multi_group_test_cases", []) or []:
        res = identify_functional_groups(mg["smiles"], rules=rules)
        expected = sorted(mg.get("expected_rule_ids", []))
        actual = sorted(res["matched_rule_ids"])
        if actual != expected:
            issues.append(
                {
                    "rule_id": "MULTI_GROUP",
                    "type": "multi_group_mismatch",
                    "example_name": mg.get("name", ""),
                    "smiles": mg.get("smiles", ""),
                    "expected": expected,
                    "actual": actual,
                }
            )
    return issues


def build_functional_group_matrix(
    molecules_df: pd.DataFrame,
    config_path: str | Path | None = None,
) -> pd.DataFrame:
    """为分子库生成结构化官能团计数矩阵（每条规则一列，记录分子内该官能团出现的次数）。"""
    rules = load_functional_group_rules(config_path)
    rule_cols = [f"{r['rule_id']}_{r['category']}" for r in rules]
    rows: list[dict[str, Any]] = []

    for _, mol in molecules_df.iterrows():
        fg = identify_functional_groups(str(mol.get("SMILES", "")), rules=rules)
        count_map = {
            f"{m['rule_id']}_{m['category']}": int(m["match_count"])
            for m in fg["matches"]
        }
        row_dict: dict[str, Any] = {
            "Molecule_ID": mol.get("Molecule_ID", ""),
            "Name": mol.get("Name", ""),
            "InChIKey": mol.get("InChIKey", ""),
            "SMILES": mol.get("SMILES", ""),
            "Matched_Rule_IDs": fg["trace_summary"],
            "Group_Category_Count": len(fg["matches"]),
        }
        for col in rule_cols:
            row_dict[col] = count_map.get(col, 0)
        rows.append(row_dict)

    return pd.DataFrame(rows)
