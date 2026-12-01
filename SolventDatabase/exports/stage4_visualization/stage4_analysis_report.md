# Stage 4 分子化学空间与实验性质分析

## 描述符相关性

描述符分析纳入 15 个 Candidate / Reference 分子。逐对使用有效样本，样本数见 correlation_sample_counts.csv。

零方差列：HBD, Aromatic_Ring_Count。共 11 个相关系数达到 |r| ≥ 0.90（两种方法分列）。

- Molecular_Weight 与 Exact_Mass：Pearson r = 1.000（n=15）。

- Molecular_Weight 与 Heavy_Atom_Count：Pearson r = 0.948（n=15）。

- Molecular_Weight 与 RDKit_VdW_Volume_3D：Pearson r = 0.953（n=15）。

- Exact_Mass 与 Heavy_Atom_Count：Pearson r = 0.948（n=15）。

- Exact_Mass 与 RDKit_VdW_Volume_3D：Pearson r = 0.953（n=15）。

- Rotatable_Bonds 与 RDKit_VdW_Volume_3D：Pearson r = 0.916（n=15）。

- Heavy_Atom_Count 与 RDKit_VdW_Volume_3D：Pearson r = 0.972（n=15）。

## PCA 化学空间

PCA 使用 15 个完整样本和 9 个非恒定描述符，在该样本重新拟合 StandardScaler。排除配置列：Aromatic_Ring_Count, HBD。

- PC1 解释 52.3% 方差。绝对轴系数最大的描述符为 Heavy_Atom_Count (+0.445)、Molecular_Weight (+0.442)、RDKit_Crippen_LogP (+0.401)。

- PC2 解释 19.3% 方差。绝对轴系数最大的描述符为 Fraction_Csp3 (+0.608)、TPSA (-0.594)、Bertz_CT (-0.374)。

轴系数符号表示当前坐标方向。样本较小，结构空间中的接近不能直接推断实验性能。

## 实验性质覆盖与补查优先级

按目标与测量对象分别统计实验指标。同一对象有多条记录时，优先展示有效数据，其次为条件不匹配、证据不足、缺失。未适用的对象留空。

补查顺序按有效覆盖率从低到高；同覆盖率优先涉及对象多的任务。

- flame_retardant / Decomposition_Temperature：有效 0/15；需检索缺失 14，核验来源 1，补查匹配条件 0。

- flame_retardant / Self_Extinguishing_Time：有效 0/15；需检索缺失 15，核验来源 0，补查匹配条件 0。

- high_temperature / Decomposition_Temperature：有效 0/15；需检索缺失 14，核验来源 1，补查匹配条件 0。

- high_voltage / Donor_Number：有效 0/15；需检索缺失 15，核验来源 0，补查匹配条件 0。

- high_voltage / Oxidation_Stability：有效 0/2；需检索缺失 2，核验来源 0，补查匹配条件 0。

- flame_retardant / Heat_Of_Combustion：有效 3/15；需检索缺失 11，核验来源 1，补查匹配条件 0。

- high_voltage / Dielectric_Constant：有效 4/15；需检索缺失 7，核验来源 3，补查匹配条件 1。

- flame_retardant / Flash_Point：有效 5/15；需检索缺失 4，核验来源 3，补查匹配条件 3。

- high_temperature / Viscosity：有效 5/15；需检索缺失 8，核验来源 1，补查匹配条件 1。

- flame_retardant / Vapor_Pressure：有效 7/15；需检索缺失 6，核验来源 1，补查匹配条件 1。

- high_temperature / Melting_Point：有效 7/15；需检索缺失 7，核验来源 1，补查匹配条件 0。

- high_temperature / Vapor_Pressure：有效 7/15；需检索缺失 6，核验来源 1，补查匹配条件 1。

- high_temperature / Boiling_Point：有效 9/15；需检索缺失 3，核验来源 3，补查匹配条件 0。

## flame_retardant

筛选快照：exports\stage3_3_screening\flame_retardant。

完整指标前沿：缺少同条件完整对象。具体到每个对象的缺项、冲突或条件差异见 pareto_assessment.csv。

任意两个有方向的指标均缺少至少两个同条件完整对象，暂停平行坐标及局部前沿绘图。

- Decomposition_Temperature 仅 0 个对象有可用值。

- Self_Extinguishing_Time 仅 0 个对象有可用值。

## high_temperature

筛选快照：exports\stage3_3_screening\high_temperature。

完整指标前沿：缺少同条件完整对象。具体到每个对象的缺项、冲突或条件差异见 pareto_assessment.csv。

任意两个有方向的指标均缺少至少两个同条件完整对象，暂停平行坐标及局部前沿绘图。

另绘单分子熔点与沸点平行坐标，各用原始摄氏温标并独立分面。仅展示每轴恰有一条准入记录的对象；不据此比较分子或推断运行温区。

- Decomposition_Temperature 仅 0 个对象有可用值。

- Vapor_Pressure 仅 0 个对象有可用值。

- Viscosity 仅 1 个对象有可用值。

## high_voltage

筛选快照：exports\stage3_3_screening\high_voltage。

完整指标前沿：缺少同条件完整对象。具体到每个对象的缺项、冲突或条件差异见 pareto_assessment.csv。

任意两个有方向的指标均缺少至少两个同条件完整对象，暂停平行坐标及局部前沿绘图。

- Donor_Number 仅 0 个对象有可用值。

- HOMO 仅 0 个对象有可用值。

- Ionization_Potential 仅 0 个对象有可用值。

- Li_Binding_Energy 仅 0 个对象有可用值。

- Oxidation_Stability 仅 0 个对象有可用值。

## 数据保全

运行前后 SHA-256 一致。

- candidate_list.csv  `92a4497ad74979425c6260e79b2f1aa05f9f799486a49897f4d4ca72c3557c91`

- formulations.csv  `fc0730fd27eef4d37bb478ee40bb3ac31755f29b1ced91d09ab814eb43c6ce7c`

- molecules.csv  `d2eb176cbfadf40d64714e3cd1cfc6217e0e5a259e7442e0a69da12699e3e42b`

- properties.csv  `c4e2c99b94338d2ffa9bc8b2909c3637f3416ca687e56e2335df562062a50167`

- sources.csv  `e6f86ddcc7079db53c9c20bd3189e33f9941da93be7127e7e2de965d63b8a825`

- stage3_2_pilot_properties.csv  `13f6870231f3387eadad836450497bba2a86de1d5ee20fe4eeb8e27797348f77`

- test_records.csv  `b390faade8c71ea43004f236c7044ed1eefae52e0f0bb07ae0649ae7bf0c347a`
