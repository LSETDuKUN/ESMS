# Stage 3.2：代表性分子实验性质采集与数据质量核验报告

- **生成时间**：2026-12-01 17:32:29
- **质量门禁总结论**：PASS（零未核验/Mock数据泄露，纯溶剂与配方100%隔离）
- **properties.csv 总记录数**：89 条
  - 正式准入纯物质实验记录 (`Screening_Eligible=True & Pure_Molecule & Experimental`)：65 条
  - 待进一步核实原始文献记录 (`Pending_Verification`，已隔离)：6 条
  - 早期结构测试与模拟演示记录 (`Test_Sample_Only` / `Mock_Excluded`，已隔离)：12 条

## 一、9 个试点分子实验数据覆盖率统计

- **P0 核心物性（沸点、熔点、蒸气压、闪点）已核验覆盖率**：`33/36` (`91.7%`)
- **P1 扩展物性（热分解温度、燃烧热、介电常数、动力黏度）已核验覆盖率**：`14/36` (`38.9%`)
- **科学诚实性说明**：对于缺乏可靠定量实验出处的条目（如部分溶剂缺乏纯态起始热分解温度、或外部库存在明显笔误如 CAMEO 将乙基膦酸二乙酯沸点 388 °F 误植为熔点、或仅给出运动黏度 `cSt` 而非动力黏度 `mPa*s`），均严格保持 `Missing` 或标记为 `Pending_Verification`，绝不自行编造或用结构描述符替代。

| Molecule_ID | Name | Status | P0 (BP / MP / VP / FP) 已核验 | P1 (Td / ΔcH / εr / η) 已核验 | 总核验覆盖率 |
| :--- | :--- | :--- | :---: | :---: | :---: |
| `MOL_0003` | Dimethyl carbonate | `Reference` | 4/4 | 2/4 | 6/8 (75.0%) |
| `MOL_0004` | 1,2-Dimethoxyethane | `Reference` | 4/4 | 3/4 | 7/8 (87.5%) |
| `MOL_0006` | Diethyl ethylphosphonate | `Candidate` | 2/4 | 0/4 | 2/8 (25.0%) |
| `MOL_0011` | Ethylene carbonate | `Reference` | 4/4 | 3/4 | 7/8 (87.5%) |
| `MOL_0013` | Trimethyl phosphate | `Candidate` | 4/4 | 0/4 | 4/8 (50.0%) |
| `MOL_0014` | Triethyl phosphate | `Candidate` | 4/4 | 1/4 | 5/8 (62.5%) |
| `MOL_0015` | Sulfolane | `Candidate` | 4/4 | 2/4 | 6/8 (75.0%) |
| `MOL_0016` | Diglyme | `Reference` | 4/4 | 2/4 | 6/8 (75.0%) |
| `MOL_0017` | Adiponitrile | `Candidate` | 3/4 | 1/4 | 4/8 (50.0%) |

## 二、来源核验状态统计

| Source_ID | 来源名称 | 可靠性分级 | 关联总条数 | Verified | Pending | Test/Mock | 正式筛选准入 |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `SRC_LOCAL` | Local Curated Input | `Curated_Input` | 0 | 0 | 0 | 0 | **0** |
| `SRC_001` | NIST Chemistry WebBook | `High_Authoritative_DB` | 6 | 0 | 0 | 6 | **0** |
| `SRC_002` | PubChem Compound Database | `Aggregated_Public_DB` | 2 | 0 | 0 | 2 | **0** |
| `SRC_003` | [MOCK] Test Literature Record | `Mock_Test_Only` | 2 | 0 | 0 | 2 | **0** |
| `SRC_004` | [DEMO] Internal QSPR Demo Model v0.1 | `Mock_Test_Only` | 1 | 0 | 0 | 1 | **0** |
| `SRC_005` | [DEMO] DFT Calculation Demo (B3LYP/6-311++G**) | `Mock_Test_Only` | 1 | 0 | 0 | 1 | **0** |
| `SRC_007` | PubChem Compound Database (PUG REST API) | `High_Authoritative_DB` | 0 | 0 | 0 | 0 | **0** |
| `SRC_NIST_SRD69` | NIST Chemistry WebBook (SRD 69) | `High_Authoritative_DB` | 16 | 16 | 0 | 0 | **15** |
| `SRC_NLM_HSDB` | Hazardous Substances Data Bank (HSDB, NLM/NIH) | `High_Authoritative_DB` | 38 | 37 | 1 | 0 | **33** |
| `SRC_ILO_ICSC` | ILO-WHO International Chemical Safety Cards (ICSCs) | `High_Authoritative_DB` | 9 | 9 | 0 | 0 | **8** |
| `SRC_XU_2004` | K. Xu, Chem. Rev. 2004, 104(10), 4303-4418 | `Peer_Reviewed_Literature` | 9 | 9 | 0 | 0 | **9** |
| `SRC_SEC_UNCHECKED` | Secondary Electrolyte Compilation (Pending Original PDF Verification) | `Secondary_Citation` | 5 | 0 | 5 | 0 | **0** |

## 三、多来源独立保留与测试条件差异典型审计

- 共检出多来源显著数值/条件差异对照项：`10` 组（全部保留独立记录，未合并求平均）
- 推荐结构化条件待补充提示：`71` 条

## 四、交付文件清单

- 试点分子 P0+P1 覆盖率矩阵：`F:\ESMS\SolventDatabase\exports\stage3_2_properties\pilot_p0_p1_coverage_matrix.csv`
- 来源核验状态统计表：`F:\ESMS\SolventDatabase\exports\stage3_2_properties\source_verification_summary.csv`
- 正式准入纯物质实验数据集：`F:\ESMS\SolventDatabase\exports\stage3_2_properties\screening_eligible_pure_properties.csv`
- 多源差异与测量条件审计表：`F:\ESMS\SolventDatabase\exports\stage3_2_properties\quality_anomalies_and_conflicts.csv`
