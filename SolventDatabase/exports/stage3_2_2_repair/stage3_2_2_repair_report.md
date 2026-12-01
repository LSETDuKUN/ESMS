# Stage 3.2.2：有限数据修复与三级筛选准入重构验收报告

- **完成时间**：2026-12-01 13:21:56
- **原始数据备份目录**：`data/backups/pre_stage3_2_2/`（含 SHA-256 校验清单 `backup_manifest.json`）
- **记录总数保持不变**：修复前 `89` 条 -> 修复后 `89` 条（0 删除、0 未授权新增）
- **原始测量数值与来源 100% 零篡改校验**：**`PASS`**（全部 89 条 `Raw_Value` / `Raw_Unit` / `Standard_Value` / `Standard_Unit` / `Source_ID` 逐行完全一致）
- **基础实验筛选准入条数 (`Screening_Eligible=True`)**：修复前 `71` 条 -> 修复后 **`65`** 条

## 一、逐条重点修复记录清单

| Property_ID | 对象 | 性质 | 保留原值 | 溯源等级 | 质量标记 (`Quality_Flag`) | 基础准入变更 | 修复说明 |
| :--- | :--- | :--- | :--- | :--- | :--- | :---: | :--- |
| `PROP_012` | `FORM_TEST_01` | `Oxidation_Stability` | `` | `Mock_Or_Test` | `Clean` | `False -> False` | 完善配方归属，避免按单分子错误聚合，同时保留原始身份追溯信息 |
| `PROP_015` | `MOL_0003` | `Melting_Point` | `267.55 K` | `Primary_Cited_In_DB` | `Data_Conflict_Unresolved` | `True -> True` | 保留原始记录并标记跨文献数据冲突，不写入未经证实的杂质推测 |
| `PROP_016` | `MOL_0003` | `Melting_Point` | `4.6 C` | `Review_Compilation` | `Data_Conflict_Unresolved` | `True -> True` | 保留原始记录并对称标记跨文献数据冲突 |
| `PROP_034` | `MOL_0006` | `Boiling_Point` | `180.5 F` | `Secondary_DB_Record` | `Reduced_Pressure_Measurement` | `True -> False` | 标记减压沸点，排除出默认常压沸点直接比较通道 |
| `PROP_037` | `MOL_0011` | `Boiling_Point` | `516.7 K` | `Vendor_Catalog` | `Clean` | `True -> False` | 调整来源溯源等级为Vendor_Catalog，保留原始数值与数据库核对状态 |
| `PROP_044` | `MOL_0011` | `Decomposition_Temperature` | `200.0 C` | `Secondary_DB_Record` | `Qualitative_Interval_Onset` | `True -> False` | 标记为定性热分解区间，排除出标准DSC/TGA起始分解温度比较 |
| `PROP_053` | `MOL_0013` | `Flash_Point` | `107.0 C` | `Secondary_DB_Record` | `Unspecified_Cup_Method` | `True -> True` | 标记未注明杯型方法，在要求明确开闭杯的任务中予以拦截 |
| `PROP_066` | `MOL_0015` | `Vapor_Pressure` | `5.0 mmHg` | `Secondary_DB_Record` | `Elevated_Temperature_Measurement` | `True -> True` | 标记高温实测条件，交由Level 3根据具体目标温度动态判断可比性 |
| `PROP_067` | `MOL_0015` | `Vapor_Pressure` | `0.0062 mmHg` | `Secondary_DB_Record` | `Extrapolated_Value` | `True -> False` | 修复Screening_Eligible将其排除出纯实验筛选通道，保留独立预测数据展示能力 |
| `PROP_084` | `MOL_0017` | `Flash_Point` | `200.0 F` | `Secondary_DB_Record` | `Method_Inversion_Conflict` | `True -> False` | 增加开闭杯闪点反常倒挂科学冲突警告，暂缓参与严格排序，不写入未经证实的原因推测 |
| `PROP_085` | `MOL_0017` | `Flash_Point` | `159.0 C` | `Secondary_DB_Record` | `Method_Inversion_Conflict` | `True -> False` | 对称增加开闭杯闪点反常倒挂科学冲突警告，暂缓参与严格排序 |
| `PROP_087` | `MOL_0017` | `Viscosity` | `2.6 cP` | `Secondary_DB_Record` | `Elevated_Temperature_Measurement` | `True -> True` | 标记高温实测条件，交由Level 3根据具体目标温度动态判断可比性 |
| `PROP_088` | `MOL_0017` | `Heat_Of_Combustion` | `-40.4 MJ/kg` | `Unverified_Secondary` | `Thermodynamic_Consistency_Warning` | `False -> False` | 保持Pending_Verification与原始数值不变，不以热力学推算值覆盖实验记录 |

## 二、修复前后 9 个试点分子基础准入覆盖率对比

| 优先级 | 性质名称 | 修复前准入分子数 | 修复前覆盖率 | 修复后基础准入分子数 | 修复后基础覆盖率 | 变化说明 |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| `P0` | `Boiling_Point` | 9/9 | 100.0% | **9/9** | **100.0%** | 保持不变 |
| `P0` | `Melting_Point` | 8/9 | 88.9% | **8/9** | **88.9%** | 保持不变 |
| `P0` | `Vapor_Pressure` | 8/9 | 88.9% | **8/9** | **88.9%** | 保持不变 |
| `P0` | `Flash_Point` | 9/9 | 100.0% | **8/9** | **88.9%** | ADN(MOL_0017) 因开闭杯倒挂冲突冻结严格排序 |
| `P1` | `Decomposition_Temperature` | 1/9 | 11.1% | **0/9** | **0.0%** | EC(MOL_0011) 定性分解区间不再冒充标准DSC/TGA起始点 |
| `P1` | `Heat_Of_Combustion` | 3/9 | 33.3% | **3/9** | **33.3%** | 保持不变 |
| `P1` | `Dielectric_Constant` | 5/9 | 55.6% | **5/9** | **55.6%** | 保持不变 |
| `P1` | `Viscosity` | 6/9 | 66.7% | **6/9** | **66.7%** | 保持不变 |

## 三、三级动态准入引擎各典型任务场景测试统计（9 个试点分子）

| 任务场景 | ADMITTED (准入) | CONDITION_MISMATCH (条件不匹配) | INSUFFICIENT_EVIDENCE (证据不足) | MISSING_DATA (缺失) |
| :--- | :---: | :---: | :---: | :---: |
| 常压沸点对比 (101.325±5 kPa) | **9** | 0 | 0 | 0 |
| 室温蒸气压对比 (25±5 C, 仅实验值) | **7** | 1 | 1 | 0 |
| 高温蒸气压对比 (118±5 C, 动态温度窗口) | **1** | 7 | 1 | 0 |
| 严格闭杯闪点准入 (Closed_Cup, 冻结倒挂冲突) | **5** | 3 | 1 | 0 |
| 严格开杯闪点准入 (Open_Cup, 冻结倒挂冲突) | **5** | 3 | 1 | 0 |
| 室温黏度对比 (25±5 C) | **5** | 1 | 1 | 2 |
| 高温黏度对比 (70±5 C, 动态温度窗口) | **1** | 5 | 1 | 2 |
| 标准DSC/TGA起始热分解温度 | **0** | 0 | 1 | 8 |

## 四、附件清单

- 逐条变更明细 CSV：`F:\ESMS\SolventDatabase\exports\stage3_2_2_repair\record_by_record_changelog.csv`
- 修复前后覆盖率对比 CSV：`F:\ESMS\SolventDatabase\exports\stage3_2_2_repair\before_after_coverage_comparison.csv`
- 三级动态任务准入统计 CSV：`F:\ESMS\SolventDatabase\exports\stage3_2_2_repair\three_level_task_admission_summary.csv`