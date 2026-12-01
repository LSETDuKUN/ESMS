"""中文科学状态解释、质量标记翻译与可读错误提示组件 (Stage 5.1 & 5.4 基础字典)。

严格落实科学性硬约束：
- 明确说明 `ADMITTED` 仅代表“符合当前比较条件”，绝不代表该分子已被证明性能优异；
- 严格区分研究角色 (`Molecule_Status`) 与导入核验状态 (`Import_Status`)；
- 对页面五种执行状态（尚未操作 / 正在处理 / 处理完成 / 部分成功 / 操作失败）提供统一视觉横幅。
"""

from __future__ import annotations

from typing import Any

import pandas as pd
import streamlit as st

# 1. Stage 3.3 / 5.4 筛选任务动态五态字典
SCREENING_OUTCOME_INFO: dict[str, dict[str, str]] = {
    "ADMITTED": {
        "label_zh": "符合比较条件",
        "badge": "🟢 符合比较条件 (ADMITTED)",
        "meaning": "存在通过证据等级审查、且测定温度/压力/方法满足当前筛选任务要求的有效记录。",
        "caution": "注意：ADMITTED 仅代表记录具备横向可比性，绝不代表该分子已被证明是性能优异的电解液溶剂！",
        "next_step": "可进入后续单指标阈值判断或同条件局部 Pareto 比较。",
    },
    "CONDITION_MISMATCH": {
        "label_zh": "实验条件不匹配",
        "badge": "🟠 实验条件不匹配 (CONDITION_MISMATCH)",
        "meaning": "数据库中存在该物性记录，但测定温度、压力或测试方法（如开杯 vs 闭杯闪点）不满足当前筛选要求。",
        "caution": "严禁将不同温度黏度或不同杯型闪点直接混比或取平均。",
        "next_step": "检索同条件文献实验记录，或在科学合理前提下调整筛选条件窗口。",
    },
    "INSUFFICIENT_EVIDENCE": {
        "label_zh": "证据不足",
        "badge": "🟣 证据不足 (INSUFFICIENT_EVIDENCE)",
        "meaning": "记录处于待核验状态、来源溯源层级不足（如仅厂商目录）、定性区间描述、缺少测试方法或存在未解冲突。",
        "caution": "未经核验或存在严重倒挂冲突的记录不得直接进入正式排序。",
        "next_step": "查看具体拒收代码，核查原始一手文献或补充明确测试方法。",
    },
    "MISSING_DATA": {
        "label_zh": "暂无数据",
        "badge": "⚪ 暂无数据 (MISSING_DATA)",
        "meaning": "当前数据库在该筛选对象和目标物性下尚未收录可用记录。",
        "caution": "严禁用 RDKit 描述符或模型预测值冒充实测数据填补空白；也并非所有缺失项都必须强行补齐。",
        "next_step": "如确属当前研究方向关键物性，可加入待检索采集清单。",
    },
    "PERFORMANCE_DISQUALIFIED": {
        "label_zh": "未满足性能阈值",
        "badge": "🔴 未满足性能阈值 (PERFORMANCE_DISQUALIFIED)",
        "meaning": "记录本身证据充分且实验条件完全匹配，但实测数值未达到当前设定的性能上/下限门槛。",
        "caution": "属于真实的实验性能淘汰，应与“缺数据”或“条件不匹配”严格区分。",
        "next_step": "核对实测数值与设定阈值，评估作为共溶剂低比例复配时是否仍具研究价值。",
    },
}

# 2. Stage 5.2 分子导入审核状态（严禁与 Molecule_Status 混用）
IMPORT_STATUS_INFO: dict[str, dict[str, str]] = {
    "Pending_Identity_Check": {
        "label_zh": "待核对结构",
        "badge": "🔵 待核对结构 (Pending_Identity_Check)",
        "meaning": "分子结构已通过 RDKit 解析并完成描述符计算，等待研究人员核对结构、名称、CAS 与官能团是否一致。",
    },
    "Ambiguous_Identity": {
        "label_zh": "身份存在歧义",
        "badge": "🟠 身份存在歧义 (Ambiguous_Identity)",
        "meaning": "名称与 CAS 指向不同化合物，或 PubChem 返回多个候选 CID，系统已自动拦截，等待人工选择确认。",
    },
    "Needs_Structure_Fix": {
        "label_zh": "待补充或修正结构",
        "badge": "🟡 待补充/修正结构 (Needs_Structure_Fix)",
        "meaning": "结构字符串无法解析、CAS 校验位有误、PubChem 未收录该新分子或网络中断，已保留原始输入待补充修正。",
    },
    "Identity_Confirmed": {
        "label_zh": "结构已人工确认",
        "badge": "🟢 结构已确认 (Identity_Confirmed)",
        "meaning": "研究人员已完成二维结构、化学状态与来源核对，允许正式写入主分子库。",
    },
    "Rejected": {
        "label_zh": "已拒绝入库",
        "badge": "⚫ 已拒绝入库 (Rejected)",
        "meaning": "结构有误或不属于目标溶剂范畴，保留审计记录但不会写入主分子库。",
    },
}

# 3. 分子科研角色状态 Molecule_Status
MOLECULE_ROLE_INFO: dict[str, dict[str, str]] = {
    "Candidate": {
        "label_zh": "候选溶剂 (Candidate)",
        "meaning": "纳入目标导向电解液共溶剂筛选与评估的候选分子。",
    },
    "Reference": {
        "label_zh": "基准参照溶剂 (Reference)",
        "meaning": "商业化常规溶剂或经典体系参照基准（如 EC、DMC、DME），用于横向对照。",
    },
    "Excluded": {
        "label_zh": "排除筛选 (Excluded)",
        "meaning": "含活泼质子等对锂金属剧烈反应的教学/对照分子（如乙醇、三氟乙醇），保留档案但不进入候选筛选。",
    },
}

# 4. Stage 3.2.2 物性质量标记解释
QUALITY_FLAG_INFO: dict[str, str] = {
    "Clean": "常规记录（无特殊异常标记）",
    "Reduced_Pressure_Measurement": "减压测量数据（不可直接与常压沸点横向比较）",
    "Unspecified_Cup_Method": "未注明开杯/闭杯测试方法（严格闭杯闪点筛选时自动拦截）",
    "Elevated_Temperature_Measurement": "高温条件实测值（须按目标温度窗口动态匹配，不可与室温值混比）",
    "Qualitative_Interval_Onset": "定性热分解温度区间（不可冒充标准 DSC/TGA 起始分解温度）",
    "Extrapolated_Value": "外推估算值（排除出纯实验通道，仅在预测数据视图独立展示）",
    "Data_Conflict_Unresolved": "跨文献显著数值差异待查原文（双记录并存，不取平均）",
    "Method_Inversion_Conflict": "开杯闪点显著低于闭杯闪点反常倒挂警告（严格排序中暂缓准入）",
    "Thermodynamic_Consistency_Warning": "与独立热力学核算存在偏差，保持待核验且不覆盖原始记录值",
}

# 5. 页面操作状态定义 (Section 3.1.3)
PAGE_STATE_INFO: dict[str, dict[str, str]] = {
    "Idle": {
        "label_zh": "尚未操作",
        "tone": "info",
        "default_msg": "当前处于只读浏览状态，未执行任何写入或外部批量任务。",
    },
    "Processing": {
        "label_zh": "正在处理",
        "tone": "info",
        "default_msg": "正在执行结构解析或外部接口检索，已完成的记录会自动增量保存。",
    },
    "Completed": {
        "label_zh": "处理完成",
        "tone": "success",
        "default_msg": "当前批次操作已全部顺利完成。",
    },
    "Partial_Success": {
        "label_zh": "部分成功",
        "tone": "warning",
        "default_msg": "部分记录已成功解析并保存，其余存在歧义或待补充项已保留在暂存队列中供人工处理。",
    },
    "Failed": {
        "label_zh": "操作失败",
        "tone": "error",
        "default_msg": "本次操作未能完成，请根据下方中文提示检查输入格式或网络连接；已有数据未被破坏。",
    },
}


def explain_screening_outcome(code: str) -> dict[str, str]:
    clean = (code or "").strip()
    return SCREENING_OUTCOME_INFO.get(
        clean,
        {
            "label_zh": clean or "未知状态",
            "badge": clean or "未知状态",
            "meaning": "未定义的筛选状态编码。",
            "caution": "",
            "next_step": "",
        },
    )


def explain_import_status(status: str) -> dict[str, str]:
    clean = (status or "").strip()
    return IMPORT_STATUS_INFO.get(
        clean,
        {
            "label_zh": clean or "未知导入状态",
            "badge": clean or "未知导入状态",
            "meaning": "未定义的导入审核状态。",
        },
    )


def explain_molecule_role(role: str) -> dict[str, str]:
    clean = (role or "").strip() or "Candidate"
    return MOLECULE_ROLE_INFO.get(
        clean,
        {"label_zh": clean, "meaning": "自定义分子研究角色。"},
    )


def explain_quality_flags(flags_str: str) -> str:
    if not flags_str or str(flags_str).strip() in {"", "Clean"}:
        return QUALITY_FLAG_INFO["Clean"]
    parts = [p.strip() for p in str(flags_str).replace("|", ";").split(";") if p.strip()]
    return "；".join(QUALITY_FLAG_INFO.get(p, p) for p in parts)


def format_readable_error(err: Exception | str) -> str:
    """将底层异常转换为面向科研人员的可读中文错误说明与操作建议。"""
    raw = str(err).strip()
    lower = raw.lower()
    if "10013" in lower or "proxyerror" in lower or "urlopen error" in lower or "timed out" in lower:
        return (
            f"网络连接或 PubChem 接口访问受限：{raw}。\n"
            "建议：已完成检索的分子仍保存在暂存队列中；您可稍后点击“断点重试”，或直接输入文献 SMILES / 上传 ChemDraw MOL 文件进行离线解析。"
        )
    if "无法解析 smiles" in lower or "molblock" in lower or "sanitize" in lower:
        return (
            f"分子化学结构解析未通过：{raw}。\n"
            "建议：请检查括号配对、氟/磷/硫原子化合价或使用 ChemDraw 导出标准 V2000 MOL/SDF 文件重新上传。"
        )
    if "cas" in lower and ("校验" in lower or "checksum" in lower):
        return (
            f"CAS 登记号格式或末位校验码不匹配：{raw}。\n"
            "建议：请核对文献原文是否抄录笔误；若该分子为尚无 CAS 号的新合成化合物，将 CAS 留空即可。"
        )
    if "锁超时" in raw or "lock" in lower:
        return (
            f"数据库并发安全保护拦截：{raw}。\n"
            "建议：检测到另一窗口正在写入 CSV，请等待数秒后重试。"
        )
    return f"操作提示：{raw}"


def render_page_state_banner(state_key: str, detail_message: str = "") -> None:
    """在页面顶部渲染统一的五态执行反馈横幅。"""
    meta = PAGE_STATE_INFO.get(state_key, PAGE_STATE_INFO["Idle"])
    text = f"**当前页面状态：{meta['label_zh']}** —— {detail_message or meta['default_msg']}"
    tone = meta["tone"]
    if tone == "success":
        st.success(text)
    elif tone == "warning":
        st.warning(text)
    elif tone == "error":
        st.error(text)
    else:
        st.info(text)


def render_screening_status_dictionary(expanded: bool = False) -> None:
    """渲染筛选五态与导入状态中文对照说明折叠面板。"""
    with st.expander("📖 筛选准入状态与证据术语中文说明（点击展开）", expanded=expanded):
        st.caption(
            "以下状态由三级动态准入引擎根据当前任务条件实时判定，不是手工录入的实验物性；"
            "尤其注意：**符合比较条件 (ADMITTED)** 仅表示数据可纳入横向对比，不等于性能优异。"
        )
        rows: list[dict[str, str]] = []
        for code, info in SCREENING_OUTCOME_INFO.items():
            rows.append(
                {
                    "系统状态码": code,
                    "中文显示": info["label_zh"],
                    "科学含义": info["meaning"],
                    "边界提示与建议操作": f"{info['caution']} {info['next_step']}".strip(),
                }
            )
        st.dataframe(pd.DataFrame(rows), width="stretch", hide_index=True)
