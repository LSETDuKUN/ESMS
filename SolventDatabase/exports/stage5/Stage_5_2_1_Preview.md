# MOL_0020 来源撤销预演

待研究人员确认。以下为当前主库推导的字段差异。

|文件|记录|字段|当前值|确认后|
|---|---|---|---|---|
|molecules.csv|MOL_0020|Source_ID|SRC_015|SRC_007|
|molecules.csv|MOL_0020|Record_Origin|Stage5_MQ_0003\|PubChem_CID:303454\|DOI:10.1149/1.1553789|Stage5_MQ_0003\|PubChem_CID:303454|
|sources.csv|SRC_015|Verification_Status|Verified|Rejected|
|molecule_import_queue.csv|MQ_0003|Source_DOI|10.1149/1.1553789|（空）|
|molecule_import_queue.csv|MQ_0003|Committed_Source_ID|SRC_015|SRC_007|

保留原分子结构与 PubChem CID 303454 身份来源。既有审核事件 REV_00008 保留；正式提交时追加 Molecule_Correction 事件及完整字段差异。properties.csv 和 formulations.csv 未引用 SRC_015。
