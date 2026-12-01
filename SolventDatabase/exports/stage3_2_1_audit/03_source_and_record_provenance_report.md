# 报告三：来源机构可靠性与单条记录原始溯源核验报告

## 1. 全库 89 条物性记录的真实溯源层级统计

> 核心区分：**数据库或期刊权威（如 NIST、HSDB、ILO-ICSC、*Chem. Rev.*）不自动等同于一手实验论文直接核验**。以下对每条记录的底层证据链进行了穿透分类：

| 溯源层级 (`Provenance_Tier`) | 记录条数 | 科学含义说明 |
| :--- | :---: | :--- |
| `Primary_Experimental_Cited` | 11 | NIST 明确列出原始测定作者与发表年份（如 `Steele 1996`, `Choi 1971`, `Marsh 1987`） |
| `Evaluated_MultiPaper_Average_DB` | 3 | NIST TRC 对多篇独立原始文献（8–11 篇）的统计评估均值及不确定度 |
| `Handbook_Secondary_Via_DB` | 1 | NIST 转引自 *CRC Handbook* (`Weast & Grasselli, 1989`) 二次工具书 |
| `Vendor_Catalog_Via_DB` | 1 | **需降级**：NIST 转引自试剂商目录（`Aldrich 1990`）而非学术测定论文 |
| `Review_Secondary_Citation` | 9 | 权威综述转引（Xu, *Chem. Rev.* 2004, `Table 1`），后续可进一步回溯 Riddick/Ue 原始文献 |
| `Database_Secondary_Compilation` | 47 | 权威安全/毒理专论二次汇编（`NLM HSDB` 专论号 / `ILO-ICSC` 卡片号，部分卡片未附原始参考文献） |
| `Unchecked_Secondary_Citation` | 5 | 待核实二级转引队列（已在 Stage 3.2 标为 `Pending_Verification` 隔离） |
| `Legacy_Test_Or_Mock` | 12 | Stage 1 结构与单位换算测试记录及 Mock 演示数据（全部已隔离） |

## 2. DOI / URL / External_Record_ID 对应性检查

- `properties.csv` 中 `Source_DOI` 与 `sources.csv` 主表 `DOI_or_URL` 冲突条数：**0**
- Stage 3.2 全部 77 条记录（`PROP_013`–`PROP_089`）均具备非空的 `External_Record_ID`（如 `NIST_C616386_...`、`HSDB_6928`、`ICSC_0211`、`DOI:10.1021/cr030203g_Table1`）。
- **改进点**：当前 `Database_Secondary_Compilation`（HSDB / ICSC）共 47 条记录在 Stage 3.2 中均标为 `Verified`；建议在体系中引入 `Verified_Primary` 与 `Verified_Secondary_DB` 双级区分，并对下表 5 条存在底层出处薄弱或定性模糊的记录执行降级/撤权。

## 3. 建议人工确认后降级或修正的具体记录清单

| Property_ID | Molecule_ID | Property_Name | 当前状态 | 溯源层级 | 审计处理建议 |
| :--- | :--- | :--- | :--- | :--- | :--- |