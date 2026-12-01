# 报告五：`Screening_Eligible` 准入逻辑测试与待确认修复报告

## 1. 现有静态 `Screening_Eligible` 逻辑缺陷诊断

对 `modules/data_validator.py` 中旧版 `evaluate_screening_eligibility()` 的逐项审查发现两处不足：
1. **缺少 `Data_Type` 校验（违反 5.3）**：未拦截 `Data_Type = Predicted` 或 `Calculated`，导致 `PROP_067`（环丁砜 `27.6 °C` 外推蒸气压，`Predicted`）在 `properties.csv` 中被误置为 `Screening_Eligible = True`。
2. **缺少物理可比条件与目标差异化策略（违反 5.4 / 5.5 / 5.7）**：单一静态布尔列未检查减压沸点（如 `PROP_034` `1.4665 kPa`）、非标高温测量值（如 `PROP_066` `118 °C` 蒸气压、`PROP_087` `70 °C` 黏度）、未注明熔点测定压力或未注明杯型的闪点（`PROP_053`）。

## 2. 新版多目标差异化准入函数 (`evaluate_strict_screening_eligibility`) 各模式通过统计

| 目标准入模式 (`target_mode`) | 准入记录数 (共89条) | 规则特征说明 |
| :--- | :---: | :--- |
| `strict_experimental_baseline` | **65** | 通用纯物质实验基准对比（最严标准：仅限标准温压区间下的已核验实验值） |
| `flame_retardant` | **65** | 阻燃目标筛选（闪点必须区分闭杯/开杯且仅限实验值，禁止未标明杯型或外推值进入排序） |
| `high_temperature` | **67** | 耐高温目标筛选（允许高温实测蒸气压/高温黏度进入高温行为分析，但仍禁止减压沸点冒充常压沸点及禁止预测值冒充实验值） |
| `high_voltage` | **66** | 高电压目标筛选（实验物性严格要求 Experimental；仅对 HOMO/LUMO/电离能/Li+结合能等前线电子结构指标允许明确计算级别的 Calculated 数据作为初筛辅助） |

## 3. 旧版 `Screening_Eligible` 与严格基准准入差异清单（待人工确认后修复，当前未改动原表）

共检出 **6** 条记录在严格基准模式下需收紧准入资格（完整对照表见 `F:\ESMS\SolventDatabase\exports\stage3_2_1_audit\05_proposed_repair_plan.csv`）：

| Property_ID | Molecule_ID | Property_Name | 数值 | Data_Type | 原准入 | 严格基准 | 耐高温模式 | 拦截原因 |
| :--- | :--- | :--- | :--- | :--- | :---: | :---: | :---: | :--- |
| `PROP_044` | `MOL_0011` | `Decomposition_Temperature` | `200.0 C` | `Experimental` | `False` | **`True`** | `True` |  |
| `PROP_053` | `MOL_0013` | `Flash_Point` | `107.0 C` | `Experimental` | `True` | **`False`** | `False` | 闪点未明确区分闭杯/开杯方法 (Test_Method='')，不可直接混同比较 |
| `PROP_066` | `MOL_0015` | `Vapor_Pressure` | `0.666612 kPa` | `Experimental` | `True` | **`False`** | `True` | Vapor_Pressure 测量温度 (118.0 C) 超出当前模式可比温区 [15.0, 45.0] C |
| `PROP_084` | `MOL_0017` | `Flash_Point` | `93.3333 C` | `Experimental` | `False` | **`True`** | `True` |  |
| `PROP_085` | `MOL_0017` | `Flash_Point` | `159.0 C` | `Experimental` | `False` | **`True`** | `True` |  |
| `PROP_087` | `MOL_0017` | `Viscosity` | `2.6 mPa*s` | `Experimental` | `True` | **`False`** | `True` | Viscosity 测量温度 (70.0 C) 超出当前模式可比温区 [15.0, 45.0] C |

> **操作说明**：遵照“先审计、后修复”原则，`data/properties.csv` 等原始文件当前保持 **零改动**。请审阅上述清单，确认同意后可一键执行修复。