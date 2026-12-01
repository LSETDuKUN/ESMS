# flame_retardant

闪点反映点燃条件，自熄时间描述指定试验下每克样品的熄灭时间。两者均不足以判定电池热安全。

最低证据等级 Grade_C_Verified_Secondary_DB。严格阻断未解决冲突，仅采用来源及记录均经核验的数据。
- Flash_Point：Pure_Molecule，['Experimental']，方法 Closed_Cup，目标温度 None ± 5 °C，目标压力 None ± 5 kPa，方向 max，性能下限 None，上限 None
- Heat_Of_Combustion：Pure_Molecule，['Experimental']，方法 按记录分组，目标温度 None ± 5 °C，目标压力 None ± 5 kPa，方向 min_abs，性能下限 None，上限 None
- Self_Extinguishing_Time：Pure_Molecule，['Experimental']，方法 须注明，目标温度 None ± 5 °C，目标压力 None ± 5 kPa，方向 min，性能下限 None，上限 None
- Vapor_Pressure：Pure_Molecule，['Experimental']，方法 按记录分组，目标温度 25 ± 5 °C，目标压力 None ± 5 kPa，方向 min，性能下限 None，上限 None
- Decomposition_Temperature：Pure_Molecule，['Experimental']，方法 DSC_Onset，目标温度 None ± 5 °C，目标压力 None ± 5 kPa，方向 max，性能下限 None，上限 None

满足条件的分子 7 个，研究对象共 7 个。缺失的对象－指标组合 50 个。
各对象的证据等级、来源、缺口及逐条原因见随附 CSV。

Pareto 模式 `strict_all_metrics`，参与优化的指标为 Flash_Point, Heat_Of_Combustion, Self_Extinguishing_Time, Vapor_Pressure, Decomposition_Temperature。
仅比较各指标测量对象、记录温压与方法分组相同的完整对象。空字段表示条件未报告。局部前沿仅适用于上述指标与已报告条件。
完整对象须在每项优化指标上有唯一可用取值和条件且无未解决冲突；是否有同条件对照另行判断。

| 对象统计（类别可重叠） | 数量 |
|---|---:|
| Total_Entities | 15 |
| Entities_With_Any_Admitted_Data | 7 |
| Entities_With_Complete_Selected_Metrics | 0 |
| Entities_With_No_Records | 4 |
| Entities_With_Rejected_Records | 9 |

| 结果类别 | 涉及对象 | 对象－指标组合 |
|---|---:|---:|
| MISSING_DATA | 15 | 50 |
| INSUFFICIENT_EVIDENCE | 6 | 7 |
| CONDITION_MISMATCH | 6 | 7 |
| PERFORMANCE_DISQUALIFIED | 0 | 0 |

| 指标 | 满足条件的记录 | 涉及对象 | 缺失对象 |
|---|---:|---:|---:|
| Flash_Point | 6 | 5 | 4 |
| Heat_Of_Combustion | 3 | 3 | 11 |
| Self_Extinguishing_Time | 0 | 0 | 15 |
| Vapor_Pressure | 11 | 7 | 6 |
| Decomposition_Temperature | 0 | 0 | 14 |
当前无法进行可信 Pareto 分析。具体缺口见 pareto_results.csv。
