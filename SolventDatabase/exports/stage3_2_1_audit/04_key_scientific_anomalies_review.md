# 报告四：重点科学异常数据深度复核报告

针对任务书第四节指定的 5 项重点科学争议及本轮审计新发现的 1 项压力条件可比性风险，逐项给出物化机理与热力学复核结论：

---

## 1. 碳酸二甲酯 (DMC, `MOL_0003`) 熔点差异：`PROP_015` (`-5.6 °C`) vs `PROP_016` (`+4.6 °C`)
- **库内现状**：
  - `PROP_015`：`267.55 ± 0.5 K` (`-5.60 °C`)，引自 NIST WebBook 收录的早期文献 *Biltz, Fischer, et al., 1930*。
  - `PROP_016`：`+4.6 °C`，引自 *K. Xu, Chem. Rev. 2004, 104, 4303 (Table 1)*（且 NIST WebBook 相变表另载有 *Ding, J. Chem. Eng. Data 2004* 对电池级高纯 DMC 的 DSC 测定值 $T_{\text{fus}} = 278.2\text{ K} = +5.05\text{ °C}$ 及三相点 $277.06\text{ K} = +3.91\text{ °C}$）。
- **科学原因**：1930 年代由光气醇解法制备的早期 DMC 含有微量甲醇、水或氯甲酸甲酯杂质，造成显著凝固点降低（及过冷现象）；现代无水电池级 DMC（纯度 >99.9%）真实凝固点为 **`+4.0 ~ +4.6 °C`**（冬季低温易结冰，这正是锂电工程中众所周知的事实）。
- **复核处置建议**：保留 `PROP_015` 原始历史记录不删除，但将其 `Record_Verification_Status` 调整为 `Pending_Verification`（备注：`1930年早期低纯度历史文献值，被现代高纯无水测定值取代`），将 `Screening_Eligible` 置为 `False`，防止低温性能筛选误判 DMC 在 `-5 °C` 仍为液态。

---

## 2. 己二腈 (Adiponitrile, `MOL_0017`) 燃烧热复核：`PROP_088` (`-40.4 MJ/kg`)
- **热化学严格核算（区分 HHV / LHV、恒容 $\Delta_c U$ / 恒压 $\Delta_c H$ 与参考态）**：
  - 分子式：$\text{C}_6\text{H}_8\text{N}_2(l)$，$M = 108.144\text{ g/mol}$。
  - 标准燃烧反应（298.15 K, 1 bar）：$\text{C}_6\text{H}_8\text{N}_2(l) + 8\,\text{O}_2(g) \rightarrow 6\,\text{CO}_2(g) + 4\,\text{H}_2\text{O}(l/g) + \text{N}_2(g)$。
  - 依据 NIST WebBook 经核验的液态标准生成焓 $\Delta_f H^\circ_{\text{liquid}}(\text{ADN}) = +84.9 \pm 0.4\text{ kJ/mol}$（*Lebedeva & Katin, 1973*）及 CODATA 标准生成焓：
    1. **恒压高热值 (HHV, 产物水为液态 $\text{H}_2\text{O}(l)$)**：$\Delta_c H^\circ = 6(-393.51) + 4(-285.83) - 84.9 = -3589.3\text{ kJ/mol} \implies \mathbf{33.19\text{ MJ/kg}}$；
    2. **恒压低热值 (LHV, 产物水为气态 $\text{H}_2\text{O}(g)$)**：$\Delta_c H^\circ_{\text{net}} = -3413.2\text{ kJ/mol} \implies \mathbf{31.56\text{ MJ/kg}}$；
    3. **氧弹恒容燃烧热 ($\Delta_c U^\circ$)**：因 $\Delta n_g = -1\text{ mol}$，Washburn / 体积功修正 $\Delta n_g RT = -2.48\text{ kJ/mol}$（仅差 `0.02 MJ/kg`，即 `33.17 MJ/kg`）。
- **科学结论**：无论采用 HHV、LHV 还是恒容氧弹定义，纯液态己二腈的燃烧热绝对不可能达到 HSDB `627` 转引的 `40.4 MJ/kg` (`4369 kJ/mol`，超出能量守恒达 `+780 kJ/mol`）。Stage 3.2 将 `PROP_088` 拦截为 `Pending_Verification` (`Screening_Eligible = False`) 完全正确！
- **规范升级建议**：在 `properties.yaml` 中要求录入 `Heat_Of_Combustion` 时在 `Test_Method` 明确标注 `HHV_Liquid_H2O` 或 `LHV_Gas_H2O`，禁止高热值与低热值直接混比。

---

## 3. 环丁砜 (Sulfolane, `MOL_0015`) 蒸气压：`PROP_066` 实测值 vs `PROP_067` 外推值
- **库内现状**：
  - `PROP_066`：`5.0 mmHg` (`0.6666 kPa`) @ **`118.0 °C`**，`Data_Type = Experimental`。
  - `PROP_067`：`0.0062 mmHg` (`0.000827 kPa`) @ **`27.6 °C`**，HSDB 原文注明 `/Extrapolated/`，`Data_Type = Predicted`。
- **审计发现的准入漏洞（重大发现）**：
  1. 虽然 `PROP_067` 被正确标记为 `Data_Type = Predicted`，但因旧版 `evaluate_screening_eligibility()` 未检查 `Data_Type`，导致 `PROP_067` 在 `properties.csv` 中被标为 **`Screening_Eligible = True`**（违反第五节第 3 条“不允许预测值自动作为实验值进入筛选”）。
  2. `PROP_066` 虽为真实实验值，但测定温度为 **`118.0 °C`**，在常温挥发性筛选中绝不可与 `20–25 °C` 下的其他溶剂蒸气压直接横向打分，仅可纳入耐高温目标下的高温挥发参考。

---

## 4. 己二腈 (`MOL_0017`) 等溶剂的闪点：开杯 (`Open_Cup`) vs 闭杯 (`Closed_Cup`) 方法学审查
- **库内现状**：`PROP_084` 为 `93.33 °C` (`200 °F`, `Open_Cup`, HSDB `627` / NIOSH)，`PROP_085` 为 `159.0 °C` (`Closed_Cup`, ILO-ICSC `0211`)，二者相差 **`65.7 °C`**！
- **物化异常剖析**：对于同一种高纯液体，闭杯闪点 (`CC`) 因蒸气密闭聚集通常**低于**开杯闪点 (`OC`) `5–15 °C`。己二腈出现 `OC (93 °C) << CC (159 °C)` 的反常倒挂，表明早期工业安全手册（NIOSH/CHRIS 沿用的 `200 °F`）极可能测自含微量低沸点单腈杂质（如丙腈/丙烯腈）的工业粗品，而高纯己二腈闭杯闪点在 `159–163 °C` 区间。
- **全库闪点方法学审计**：同时发现 `PROP_053`（TMP `107 °C`, ICSC `0686`）未标明 `Closed_Cup` 还是 `Open_Cup`。后续阻燃筛选必须按 `Closed_Cup` 与 `Open_Cup` 分通道比较，严禁将二者直接求均值或混排。

---

## 5. 磷酸三乙酯 (TEP, `MOL_0014`) 黏度：动力黏度 (`mPa*s`) vs 运动黏度 (`cSt`) 隔离复核
- **核验结果**：HSDB `2561` 报道的 `1.46 cSt (25 °C)` 为运动黏度 $\nu = \eta / \rho$。`data_validator.py` 已在代码层显式抛出 `ValueError` 拒绝 `cSt` 混入 `Viscosity (mPa*s)`，`properties.csv` 中 TEP 动力黏度保持诚实缺失（`0` 污染）。后续须采集直接测定的动力黏度文献值（或同时提供同温度实测密度与原始文献双出处后方可换算）。

---

## 6. 审计额外发现：乙基膦酸二乙酯 (DEEP, `MOL_0006`) 减压沸点可比性风险
- **发现详情**：`PROP_033` 为常压沸点 `198.0 °C` (`101.325 kPa`)，而 `PROP_034` 为减压蒸馏沸点 `82.5 °C` (`180.5 °F @ 11 mmHg = 1.4665 kPa`)，当前两条记录的 `Screening_Eligible` 均为 `True`。
- **处置建议**：`PROP_034` 是完全真实的实验数据，应保留在库中，但在常压沸点横向筛选准入中必须通过压力窗口（`95 ~ 106 kPa`）自动排除减压沸点，防止程序误取最小值将 DEEP 沸点当成 `82.5 °C`。