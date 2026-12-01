# Stage 3.1 数据库结构升级任务书与架构规范

## 一、升级背景与核心研究原则

在进入真实实验物性采集与多目标筛选之前，必须坚守两条不可逾越的科学底线：

1. **结构特征不等于电解液性能**：不能仅因分子含磷、含氟或具有较低 HOMO 能级，就直接认定其具有优异阻燃性或高压正极界面稳定性。
2. **配方表现不等于单分子固有属性**：不能将含有特定锂盐、共溶剂或特定电极界面下测得的氧化电位、离子电导率或黏度，直接归因于其中某一个纯溶剂单分子（这对磺酰胺共溶剂体系尤为关键）。

为此，Stage 3.1 采用**四表分离 + 统一物性字典**的渐进式升级架构，在不改动阶段一/阶段二已完成成果的前提下，补齐测量对象区分、电解液配方关联、结构化测量条件与来源真实性分级。

---

## 二、四表一字典职责边界

| 文件路径 | 核心职责 | 主键与外键关系 |
| :--- | :--- | :--- |
| `data/molecules.csv` | 管理唯一分子身份、原始/规范结构、RDKit 描述符、官能团及筛选角色 (`Molecule_Status`) | 主键 `Molecule_ID` + 唯一键 `InChIKey` |
| `data/formulations.csv` | 管理混合溶剂比例、锂盐种类与浓度、添加剂等实际配方体系 | 主键 `Formulation_ID`；组分引用 `Molecule_ID` |
| `data/properties.csv` | 管理单条测量/计算/预测记录、误差及测试条件 | 主键 `Property_ID`；按 `Measurement_Object` 关联 `Molecule_ID` 和/或 `Formulation_ID`；外键 `Source_ID` |
| `data/sources.csv` | 唯一数据来源注册中心，管理出版方、版本、可靠性与核验状态 | 主键 `Source_ID`（唯一维护 DOI/URL） |
| `config/properties.yaml` | 统一定义标准 `Property_Name`、标准单位、允许的 `Measurement_Object` 与推荐条件列 | 校验器强制字典约束 |

---

## 三、P0 与 P1 结构升级落地清单

### 1. [P0] 测量对象 (`Measurement_Object`) 与配方关联机制
- `properties.csv` 新增必填字段 `Measurement_Object`，严格限定四类取值：
  - `Pure_Molecule`：纯物质单分子固有性质（如纯溶剂沸点、纯溶剂闭杯闪点、孤立分子偶极矩）；**代码级拦截任何附带锂盐或 `Formulation_ID` 的错误归因**。
  - `Mixture`：不含锂盐的混合溶剂物性（须关联 `Formulation_ID`）。
  - `Electrolyte_Formulation`：含特定锂盐及浓度的完整电解液配方性质（如离子电导率、含盐氧化稳定性，须关联 `Formulation_ID`）。
  - `Electrode_Interface`：特定电极/电解液界面反应行为（须关联 `Formulation_ID` 并记录电极信息）。
- **典型修正**：原测试集中 `PROP_012`（`Pt vs Li/Li+ (1M salt)` 氧化稳定性）已由纯物质剥离，修正为 `Measurement_Object = Electrolyte_Formulation` 并关联 `FORM_TEST_01`。
- **物理合理性硬门禁**：例如 `Ionic_Conductivity`（离子电导率）严禁标记为 `Pure_Molecule`。

### 2. [P0] 统一物性名称与单位字典 (`config/properties.yaml`)
- 收录五大维度共 **20 项标准物性名称**（`Boiling_Point`、`Melting_Point`、`Vapor_Pressure`、`Flash_Point`、`Decomposition_Temperature`、`Heat_of_Decomposition`、`Heat_of_Combustion`、`Self_Extinguishing_Time`、`Dielectric_Constant`、`Dipole_Moment`、`Donor_Number`、`Li_Binding_Energy`、`Solvation_Free_Energy`、`Viscosity`、`Ionic_Conductivity`、`Oxidation_Stability`、`Reduction_Stability`、`HOMO`、`LUMO`、`Ionization_Potential`、`Electron_Affinity`）。
- 校验器拦截一切未注册的自由拼写，自动完成标准单位换算（温度 `C`、压力 `kPa`、黏度 `mPa*s`、电导率 `mS/cm`、能量 `eV` / `kcal/mol`）并完整保留原始数值与原始单位。

### 3. [P1] 可选结构化测量条件与实验误差字段 (`properties.csv`)
- 保留原始自由文本 `Measurement_Condition` 的同时，增加按需选填的结构化列（不强迫不同性质填满所有列）：
  - **误差与重复性**：`Uncertainty`、`Uncertainty_Type`（`SD`/`SE`/`CI95`/`Range`/`Instrument_Resolution`）、`Replicate_Count`
  - **方法与标准**：`Test_Method`、`Test_Standard`
  - **热力学条件**：`Temperature_C`、`Pressure_kPa`
  - **电化学与盐条件**：`Electrode`、`Reference_Electrode`、`Scan_Rate_mV_s`、`Salt_Type`、`Salt_Concentration`

### 4. [P1] 来源真实性核验 (`sources.csv`) 与候选角色分层 (`molecules.csv`)
- `sources.csv` 新增 `Publisher`、`Source_Version`、`Source_Reliability`、`Verification_Status`：
  - 将 `SRC_003`、`SRC_004`、`SRC_005` 显式标记为 `Mock_Demo_Exclude_From_Screening`，查询卡片自动弹出 `[MOCK/DEMO测试数据]` 警示；
  - 将 `SRC_001`、`SRC_002` 测试条目设为 `Pending_Original_Record_Check` 待逐条核对原始出处。
- `molecules.csv` 新增 `Molecule_Status`：
  - `Excluded`：教学演示或含活泼质子测试分子（如 `Ethanol`、`2,2,2-Trifluoroethanol`），留在库中作基准测试但不进入正式候选筛选；
  - `Reference`：传统商业碳酸酯与醚类参照分子（如 `EC`、`DMC`、`DEC`、`PC`、`DME`、`Diglyme`、`DOL`）；
  - `Candidate`：待评估的目标候选或功能对比分子。
- `descriptors.yaml` 与 `data/processed/descriptor_calculation_metadata.json` 自动记录 `RDKit` 版本、配置文件版本、计算时间戳与三维构象参数，且 PCA 特征名单唯一由 `descriptors.yaml` 的 `pca_include` 驱动。

---

## 四、下一阶段（Stage 3.2）小规模真实物性采集验证计划

暂不盲目扩充分子总数，也不急于编写评分权重代码；建议先围绕库内 **8–9 个代表性分子**开展真实物性与文献证据试采集：

1. **碳酸酯基准**：`EC` (`MOL_0011`)、`DMC` (`MOL_0003`)
2. **醚类参照**：`DME` (`MOL_0004`)、`Diglyme` (`MOL_0016`)
3. **磷酸酯/膦酸酯参照**：`TMP` (`MOL_0013`)、`TEP` (`MOL_0014`)、`DEEP` (`MOL_0006`)
4. **高极性腈类/砜类参照**：`ADN` (`MOL_0017`)、`Sulfolane` (`MOL_0015`)
5. **核心研究方向（磺酰胺类）**：由研究者与导师选定 1–2 个结构明确、有可靠文献实验数据的代表性磺酰胺分子入库（并在 `formulations.csv` 中同步建立对应的共溶剂电解液配方记录）。
