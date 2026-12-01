# 阶段二：分子描述符、官能团、分子指纹与标准化质量验收报告

- **生成时间**：2026-12-01 10:34:35
- **验收总结论**：PASS（全部五项核心验收通过）
- **分子库总规模**：17 个唯一分子
- **标准化方法**：`StandardScaler`（纳入 11 个连续型非冗余结构特征）

## 一、五项核心质量检查结果

1. **计算失败检查**：通过 （描述符失败：0，指纹失败：0）
2. **字段缺失与覆盖率检查**：通过 （12 项核心二维描述符覆盖率：`100.0%`，标准化矩阵缺失格数：`0`，扩展三维范德华体积覆盖率：`100.0%`）
3. **重复与异常分布检查**：通过 （重复 InChIKey：`0`，重复 Molecule_ID：`0`，分子式冲突：`0`）
   - 零方差常数特征（已安全置 0.0）：`['Aromatic_Ring_Count']`
   - `|Z| > 3.0` 统计离群提示（保留真实结构特征供关注）：`无`
4. **官能团规则正反例及多基团验证**：通过 （规则冲突数：`0`；未命中现有 12 类标签的分子：`无`）
5. **跨表原始记录可追溯性检查**：通过 （`molecules.csv` / `descriptors_raw` / `descriptors_standardized` / `functional_group_matrix` / `morgan_fingerprints` 五表主键 100% 对齐，且连续描述符与 2048 维指纹严格物理隔离）

## 二、阶段二产出数据集清单

- 原始物理量纲描述符表：`F:\ESMS\SolventDatabase\data\processed\descriptors_raw.csv`
- 标准化统计分析描述符表（供后续 PCA/聚类）：`F:\ESMS\SolventDatabase\data\processed\descriptors_standardized.csv`
- 标准化参数与分布审计表：`F:\ESMS\SolventDatabase\data\processed\descriptor_scaling_params.csv`
- 官能团规则计数矩阵：`F:\ESMS\SolventDatabase\data\processed\functional_group_matrix.csv`
- Morgan 分子指纹稀疏表：`F:\ESMS\SolventDatabase\data\processed\morgan_fingerprints.csv`
- Morgan 分子指纹二进制稠密矩阵：`F:\ESMS\SolventDatabase\data\processed\morgan_fingerprints_2048.npz`
- Tanimoto 结构相似性矩阵：`F:\ESMS\SolventDatabase\exports\stage2_descriptors\tanimoto_similarity_matrix.csv`
