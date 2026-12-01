# 报告一：CSV 字段完整性与对齐审计报告

- **审计时间**：2026-12-01 13:22:07
- **读取方式**：Python 标准库 `csv.reader` 严格逐行解析（未使用宽松容错跳过）

## 1. 四张主表列数对齐与编码检查

| 数据表 | UTF-8 BOM | 表头列数 | 标准定义列数 | 数据行数 | 列数错位行数 | SHA-256 前12位 |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `molecules.csv` | 是 | 31 | 31 | 17 | **0** | `d2eb176cbfad` |
| `formulations.csv` | 是 | 13 | 13 | 2 | **0** | `fc0730fd27ee` |
| `properties.csv` | 是 | 35 | 35 | 89 | **0** | `c4e2c99b9433` |
| `sources.csv` | 是 | 11 | 11 | 12 | **0** | `e6f86ddcc707` |

## 2. `properties.csv` 13 项核心字段逐行扫描结果

- **缺失标准列名**：`无`
- **多余异常列名**：`无`
- **主键 `Property_ID` 重复项**：`无 (89 条全部唯一)`
- **Stage 3.2 新增记录 (`PROP_013`–`PROP_089`, 共 77 条) 13 项字段完整性**：**77/77 全部齐全无错位**。
- **历史遗留提示 (`PROP_001`–`PROP_012`, 共 12 条)**：这 12 条为 Stage 1 早期结构测试记录，未填写 `External_Record_ID`（均已标记为 `Test_Sample_Only` 或 `Mock_Excluded`，未进入筛选）。

逐行核验明细见：`F:\ESMS\SolventDatabase\exports\stage3_2_1_audit\01_csv_row_check_detail.csv`