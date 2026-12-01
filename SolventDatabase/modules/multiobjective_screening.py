"""Evidence-preserving Pareto comparison within a single condition cohort."""
import pandas as pd


def pareto(matrix, directions):
    metrics = [p for p, d in directions.items() if d != "describe"]
    candidates = {}
    reasons = {}
    for entity, group in matrix.groupby("Entity_ID"):
        vector, cohort, problems = [], [], []
        for prop in metrics:
            rows = group[group.Property_Name == prop]
            admitted = rows[rows.Status == "ADMITTED"]
            values = admitted[["Numeric_Value", "Cohort"]].drop_duplicates()
            if len(values) != 1 or ("Unresolved_Conflict" in rows and rows.Unresolved_Conflict.any()) or rows.Code.isin(["L2_UNRESOLVED_DATA_CONFLICT",
                                                   "L2_METHOD_INVERSION_CONFLICT_HOLD"]).any():
                codes = ", ".join(sorted(set(rows.Code))) or "NO_RECORD"
                reason = "多个独立值或条件" if len(values) > 1 else codes
                problems.append(f"{prop} ({reason})")
                continue
            value, conditions = values.iloc[0]
            direction = directions[prop]
            vector.append(-abs(value) if direction == "min_abs" else
                          -value if direction == "min" else value)
            cohort.append(conditions)
        if problems or len(metrics) < 2:
            reasons[entity] = ", ".join(problems) or "至少需要两个有比较方向的指标"
        else:
            candidates[entity] = (vector, tuple(cohort))

    result = []
    for entity in matrix.Entity_ID.unique():
        state = "INSUFFICIENT_COMPARABLE_CANDIDATES"
        note = reasons.get(entity, "同条件的完整候选不足两个")
        if entity in candidates:
            values, cohort = candidates[entity]
            note += f"；本对象条件 {dict(zip(metrics, cohort))}"
            peers = [v for other, (v, c) in candidates.items() if other != entity and c == cohort]
            if peers:
                dominated = any(all(a >= b for a, b in zip(peer, values)) and
                                any(a > b for a, b in zip(peer, values)) for peer in peers)
                state = "DOMINATED" if dominated else "NONDOMINATED"
                note = str(cohort)
        result.append((entity, state, note, entity in candidates))
    return pd.DataFrame(result, columns=["Entity_ID", "Pareto_Status", "Explanation", "Complete_Selected_Metrics"])
