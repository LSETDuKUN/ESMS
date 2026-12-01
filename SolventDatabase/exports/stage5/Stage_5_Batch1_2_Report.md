# Stage 5 第一轮（第 1 批 + 第 2 批）开发与质量验收报告

- **当前分支**：`main`（按要求仅在本地工作区完成开发与测试，未执行远程推送）
- **交付范围**：Stage 5.1（Streamlit 基础多页面工作台与分层分子浏览）+ Stage 5.2（多通道候选分子导入预演、歧义隔离、人工确认与原子安全入库）
- **正式数据库零篡改核验 (`SHA-256`)**：**`PASS`**（四张主表字节级 100% 未变）
  - `data/molecules.csv`：`d2eb176cbfadf40d64714e3cd1cfc6217e0e5a259e7442e0a69da12699e3e42b`
  - `data/properties.csv`：`c4e2c99b94338d2ffa9bc8b2909c3637f3416ca687e56e2335df562062a50167`
  - `data/sources.csv`：`e6f86ddcc7079db53c9c20bd3189e33f9941da93be7127e7e2de965d63b8a825`
  - `data/formulations.csv`：`fc0730fd27eef4d37bb478ee40bb3ac31755f29b1ced91d09ab814eb43c6ce7c`

## 一、24 个真实候选共溶剂分子在线批量预演摘要

使用 `data/templates/stage5_2_candidate_batch_24.csv` 涵盖阻燃有机磷、耐高温/高电压砜腈及含氟碳酸酯/氢氟醚、含氟磺酰胺三大梯队共 **24 个候选分子**，真实调用 PubChem PUG REST + 本地 RDKit 重算描述符，结果导出于 `exports/stage5/stage5_2_batch24_preview_queue.csv`：

- **`Pending_Identity_Check`（唯一匹配，待人工确认）**：**20 条**
  - 其中自动识别 `Succinonitrile` 与主库已有 `MOL_0008` 完整 27 位 `InChIKey` 完全一致（标记 `Exact_InChIKey_Duplicate`，确认入库时仅合并别名与标签，不新建重复主键）；
  - 成功识别含氟磺酰胺 `DMTMSA`（`FG_008:Sulfonamide; FG_009:Fluorinated_Group`）、含氟亚磷酸酯 `TTFPi`（`FG_011:Phosphite_Ester`）与含氟膦酸酯 `DETFEP` / `BTFEMP`（`FG_005:Phosphonate_Ester`）。
- **`Ambiguous_Identity`（交叉核验发现结构/立体/CAS 冲突，自动隔离待人工消歧）**：**4 条**
  - 如自动捕获 `cis/meso` 与 `trans-(4R,5R)` 二氟代碳酸乙烯酯（DFEC）的 27 位 `InChIKey` 立体异构差异，以及 `N,N-Dimethylsulfamoyl fluoride` 与氯代物 CAS `13360-57-1` 的指向冲突，验证了零盲猜安全门禁的实际科研价值。

## 二、自动化回归测试汇总

- **历史 Stage 1–4 单元测试**：**47 / 47 全部通过**
- **新增 Stage 5.1–5.2 自动化测试**：**6 / 6 全部通过**（含 `T5-01`、`T5-02`、`T5-03`、`T5-04`、55 分子单批容量、`T5-05`、`T5-07`、`T5-13`、`T5-14`、`T5-17` 及 Streamlit `AppTest` 六页面切换测试）
- **总计**：**53 / 53 项测试全部通过**
