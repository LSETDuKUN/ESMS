# SolventDatabase 使用指南（Stage 1 & Stage 1.5 PubChem Collector）

这是**面向锂金属电池电解液的分子数据库与候选溶剂筛选平台**的基础数据底座。

### 核心研究原则落实
1. **外部数据库仅提供身份，本地 RDKit 统一重算结构描述符**：避免不同数据库（如 XLogP3 vs Wildman-Crippen）描述符算法混用，且明确将计算脂水分配系数命名为 `RDKit_Crippen_LogP`。
2. **保留原始与规范化双结构，精细区分异构与盐态**：同时保存 `Raw_SMILES` 与规范化 `SMILES`；完整 27 位 `InChIKey` 相同才自动合并别名与目标标签；若前 14 位骨架相同但属于**立体异构体**或**不同质子化/电荷态**，作为独立记录保留并在 `Structure_Flags` 中标注预警。
3. **支持多研究目标标签 (`Target_Tags`)**：允许同一分子同时标注 `Flame_Retardant`、`High_Temperature`、`High_Voltage`、`Baseline_Reference` 等多个目标，避免强行单归类。
4. **多候选歧义零盲猜**：PubChem 查询返回多个候选 CID 或出现 `Name` 与 `CAS` 指向冲突时，自动隔离至 `ambiguous_candidates.csv` 待人工确认，绝不静默挑第一个入库。

---

## 一、环境运行方式

进入项目目录后可直接使用虚拟环境解释器，或先激活虚拟环境：

```powershell
cd f:\ESMS\SolventDatabase
.\.venv\Scripts\Activate.ps1
```
*(若未激活虚拟环境，将下方命令中的 `python` 替换为 `.\.venv\Scripts\python.exe` 即可)*

---

## 二、常用命令全集

### 1. 本地数据库检索与筛选

```powershell
# 按英文全称或常用缩写别名查库（输出完整分子卡片+描述符+实验物性）
python main.py --name "Diethyl ethylphosphonate"
python main.py -q "DEEP"
python main.py --name "Dimethyl sulfone"

# 按研究目标标签筛选（如阻燃、耐高温、高电压）
python main.py --target "Flame_Retardant"
python main.py --target "High_Voltage"

# 按官能团类别或规则号筛选（支持磷酸酯 FG_004 / 膦酸酯 FG_005 / 亚磷酸酯 FG_011 / 次膦酸酯 FG_012 等 12 类）
python main.py --group "FG_005"

# 查看当前本地库全部唯一分子总表
python main.py --list
```

### 2. PubChem 在线单分子检索（Project 1.5）

```powershell
# 在线查询 PubChem 身份 + 本地 RDKit 重算描述符预览（不改动本地数据库）
python main.py --pubchem-search "Trimethyl phosphate" --cas "512-56-1"

# 预览确认无误后，加 --update-db 正式写入 data/molecules.csv（自动登记来源时间与查重）
python main.py --pubchem-search "Trimethyl phosphate" --cas "512-56-1" --targets "Flame_Retardant; High_Temperature" --update-db

# 若遇到多候选歧义提示，可人工指定确认后的唯一 CID 入库：
python main.py --pubchem-search "Trimethyl phosphate" --cid 31381 --update-db
```

### 3. PubChem 候选名单批量检索与五类质量核验报告

先在 [candidate_list.csv](file:///f:/ESMS/SolventDatabase/data/candidate_list.csv) 维护你和导师确认的候选分子名称/CAS/多目标标签：

```powershell
# 第一步：预演模式（不改动 data/molecules.csv，在 exports/pubchem_import/ 下生成五张核验表）
python main.py --pubchem-batch --input data/candidate_list.csv

# 第二步：检查核验表无误（并在 Preferred_CID 填好歧义项）后，加 --update-db 正式入库
python main.py --pubchem-batch --input data/candidate_list.csv --update-db
```

批量运行自动产出的**五类报告**位于 `exports/pubchem_import/`（Excel 直接打开不乱码）：
1. `added_molecules.csv`：新增分子及 RDKit 重算描述符记录；
2. `duplicate_molecules.csv`：与本地库重复合并或同骨架立体/质子化变体报告；
3. `ambiguous_candidates.csv`：多个候选 CID 或名称/CAS 冲突的待人工确认列表；
4. `not_found_molecules.csv`：PubChem 未找到的分子列表；
5. `failed_queries.csv`：网络异常或分子式交叉校验失败报告。

### 4. 本地单分子试算与手动入库

```powershell
# 仅本地试算 SMILES（不入库）
python main.py --smiles "COP(OC)OC" --name "Trimethyl phosphite"

# 本地手动新增入库
python main.py --add --smiles "COP(OC)OC" --name "Trimethyl phosphite" --aliases "TMPi" --cas "121-45-9" --targets "High_Voltage"
```

### 5. 阶段二：结构描述符批量计算、Morgan 指纹、标准化与相似性检索

```powershell
# 一键运行阶段二完整流水线（对 data/molecules.csv 全库分子计算 12 项二维描述符 + 3D 范德华体积、
# 验证官能团规则、生成 Morgan 指纹、输出原始与标准化双份数据集及五项质量验收报告）
python main.py --stage2

# 如需切换为中位数/四分位距稳健标准化 (RobustScaler)：
python main.py --stage2 --scaler RobustScaler

# 利用 Morgan 指纹 (ECFP4, 2048 bits) 在库内检索结构最相似的前 K 个分子（可输入库内名称/别名或任意新 SMILES）
python main.py --similar "TMP" --top-k 5
python main.py --similar "CCOP(=O)(C)OCC" --top-k 5
```

阶段二产出的分层数据集（全部自带 UTF-8 BOM，Excel 直接双击打开无乱码）：
- `data/processed/descriptors_raw.csv`：保留物理量纲的原始描述符表（含 `Exact_Mass` 与三维范德华体积 `RDKit_VdW_Volume_3D`），用于查询与物理化学解释；
- `data/processed/descriptors_standardized.csv`：供后续 PCA / 相关性 / 聚类使用的标准化连续特征表（`Z_*` 列，**严格与 2048 维分子指纹物理隔离**）；
- `data/processed/descriptor_scaling_params.csv`：各特征均值、标准差、中位数、IQR、零方差标记与 `|Z|>3` 离群审计表；
- `data/processed/functional_group_matrix.csv`：12 类官能团规则在每个分子中的出现频次矩阵；
- `data/processed/morgan_fingerprints.csv` & `morgan_fingerprints_2048.npz`：Morgan 指纹稀疏索引表与压缩二值矩阵；
- `exports/stage2_descriptors/tanimoto_similarity_matrix.csv`：全库分子两两 Tanimoto 结构相似度矩阵；
- `exports/stage2_descriptors/stage2_qa_report.md`：阶段二五项自动化质量验收报告。

### 6. 运行全套自动化质量检查与单元测试

```powershell
python -m unittest discover -s tests -v
```

## Stage 3.3 目标筛选

在项目根目录使用项目虚拟环境运行：

```powershell
python main.py --screening-targets
python main.py --screen flame_retardant --export
python main.py --screen high_temperature --temperature 70 --export
python main.py --screen high_voltage --export
python main.py --screen flame_retardant --metric Flash_Point --method Open_Cup --minimum 60
python main.py --screen high_temperature --metric Vapor_Pressure --metric Viscosity --temperature 70 --temperature-tolerance 2
```

指标、方向与默认条件见 `config/screening_targets.yaml`。可用 `--object` 选择测量对象，`--entity` 指定分子或配方 ID。氧化稳定性默认考察界面，配方实验可指定 `--object Electrolyte_Formulation`。电化学比较要求具体配方、电极、参比、扫描速率及明确标注的氧化判据（Measurement_Condition 中的 criterion=… 或 判据=…，也支持 Oxidation_Criterion 列）。计算性质按方法与计算条件分组。

单指标可指定 `--method`、`--minimum`、`--maximum`（性质字典的标准单位）。多指标下温度作用于温度相关物性，压力作用于沸点；单指标可显式指定任一条件。温压容差用 `--temperature-tolerance`、`--pressure-tolerance`，最低证据等级用 `--evidence`。默认闭杯闪点、25 °C 挥发性与黏度、101.325 kPa 沸点，温压容差分别为 5 °C 和 5 kPa。

`--export` 将当次查询的六份结果写入 `exports/stage3_3_screening/<模式>/`。比较矩阵采用长表，每个独立记录占一行。通过证据审查但未满足阈值的记录单列。无已知单调优化方向的指标仅作描述。Pareto 要求至少两个方向明确的指标、两个完整且同条件的研究对象；同一指标有多个不同准入值时保留全部值并暂停该对象的判定。缺失值留空。分子物性、配方实验与界面证据分别归属，描述符不填补实测缺口。

### Stage 3.3.1 局部 Pareto

```powershell
python main.py --screen flame_retardant --pareto-mode strict_all_metrics --export
python main.py --screen flame_retardant --pareto-mode selected_metrics --metric Flash_Point --metric Vapor_Pressure --export
```

严格模式采用目标配置中的全部优化指标，描述性指标单列。局部模式要求至少两个方向明确的不同指标。局部结果存入目标目录下的 `selected_metrics/<指标组合>/`。温压容差决定单项准入；Pareto 进一步匹配各指标实际记录的温度、压力、杯型及方法。相同条件下数值不一致或有未解决冲突时，该对象暂停判定。完整对象数可以大于实际有同条件对照的对象数。

统计范围是当前研究对象类型及指标范围。对象计数按 ID 去重；有准入记录和有拒绝记录两类可重叠。性能阈值未过的有效记录计入有准入数据，独立标记为 PERFORMANCE_DISQUALIFIED。逐记录状态与原因见 screening_results.csv 的 Outcome 和 Code。

## Stage 4 化学空间与实验性质图表

使用项目虚拟环境并安装 requirements.txt 中的依赖。完整运行用 `python main.py --stage4`。四个独立入口为 `--analyze-descriptors`、`--pca`、`--property-coverage`、`--visualize-screening flame_retardant`。PCA 可用 `--pca-color Functional_Groups`、`Target_Tags` 或 `Molecule_Status`；多标签组合按原样保留。指定已保存的局部筛选时，可附加 `--screening-dir 路径`。

输出位于 exports/stage4_visualization。图以 300 dpi PNG 和矢量 SVG 双格式提供。相关系数按成对有效数据估计，PCA 用配置选中的非恒定列与完整样本重新标准化。载荷图展示单位主轴向量系数。覆盖图使用 Stage 3.3 当前默认任务条件（温度相关性质默认 25 ± 5 °C），筛选散点图取自已保存的指定快照，包含其实际条件。NR 表示未报告。平行坐标与局部 Pareto 使用同一条件组；仅在同组完整对象足够时展示跨分子比较。

---

## Stage 5 可视化科研工作台（第 1–2 批：基础 UI 与候选分子导入核验）

在保留上述全部命令行功能的基础上，新增本地 Streamlit 网页工作台：

### 1. 启动方式

```powershell
cd f:\ESMS\SolventDatabase
.\.venv\Scripts\python.exe -m streamlit run app.py
```

也可直接双击项目根目录的 `start_solvent_database.bat` 一键检查虚拟环境并启动浏览器界面。

### 2. 已开放核心能力（Stage 5.1 & 5.2）

- **01 数据总览 (`Dashboard`)**：只读展示唯一分子规模、研究角色分布（`Candidate` / `Reference` / `Excluded`）、核心实验物性覆盖率、筛选准入状态中文字典与人工审核历史。打开或刷新页面绝不修改任何原始 CSV。
- **02 分子库管理 (`Molecule Library`)**：
  1. **已入库分子检索与分层详情卡片**：支持多条件检索、二维结构预览与 PNG 下载、Morgan 指纹相似分子检索，并严格分离纯溶剂实验物性、纯溶剂预测/计算物性与含盐电解液配方/电极界面记录。
  2. **四通道候选分子导入预演**：支持 `名称/CAS`、`PubChem CID`、`文献 SMILES` 以及 ChemDraw 导出的 `.mol` / `.sdf` 文件（批量导入模板见 `data/templates/molecule_import_template.csv`）。
  3. **暂存审核与安全入库**：所有候选分子先写入 `data/staging/molecule_import_queue.csv`，支持上传原图与 RDKit 重绘二维结构并排核对、多候选 CID 消歧、人工确认/拒绝及审计留痕（`data/audit/review_history.csv`）；正式入库采用写入前自动快照备份 + 进程文件锁 + UTF-8 BOM 临时文件原子替换 + 幂等防重保护。

