"""测试数据库整体流水线、精细去重（立体异构不误合并）、多目标标签合并及六项核心标准。"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from modules.csv_io import read_csv_safe, write_csv_safe  # noqa: E402
from modules.data_validator import validate_record  # noqa: E402
from modules.database import SolventDatabaseManager  # noqa: E402
from modules.duplicate_checker import DuplicateRegistry  # noqa: E402
from modules.structure_parser import parse_molecule  # noqa: E402


class TestSolventDatabaseCriteria(unittest.TestCase):
    def setUp(self) -> None:
        self.manager = SolventDatabaseManager(base_dir=PROJECT_ROOT)
        self.test_csv = PROJECT_ROOT / "data" / "test_records.csv"
        self.molecules_df, self.merge_events, self.rejected = (
            self.manager.ingest_molecule_records(self.test_csv)
        )
        self.properties_df, self.prop_issues = self.manager.validate_and_link_properties()

    def test_criterion_1_and_2_deduplication_aliases_raw_smiles_and_target_tags(self) -> None:
        """同构异名合并别名、保留全部原始 SMILES 写法，并自动合并多个研究目标标签。"""
        self.assertEqual(len(self.rejected), 0)
        self.assertEqual(len(self.molecules_df), 10)
        self.assertEqual(len(self.merge_events), 2)

        dme_row = self.molecules_df[self.molecules_df["Name"] == "1,2-Dimethoxyethane"].iloc[0]
        aliases = [a.strip() for a in dme_row["Aliases"].split(";")]
        self.assertIn("DME", aliases)
        self.assertIn("Glyme", aliases)
        # 两种原始输入 SMILES (COCCOC 与 C(COC)OC) 均被保留追溯
        self.assertIn("COCCOC", dme_row["Raw_SMILES"])
        self.assertIn("C(COC)OC", dme_row["Raw_SMILES"])
        # T004 与 T007 的不同目标标签自动合并
        self.assertIn("Baseline_Reference", dme_row["Target_Tags"])
        self.assertIn("Li_Metal_Reference", dme_row["Target_Tags"])

    def test_stereoisomers_and_protonation_variants_not_blindly_merged(self) -> None:
        """立体异构体与不同质子化态共享 14 位骨架，但不得强行合并为同一条记录。"""
        reg = DuplicateRegistry()
        rac_pc = parse_molecule({"Name": "Propylene carbonate", "SMILES": "CC1COC(=O)O1"})
        r_pc = parse_molecule({"Name": "(R)-Propylene carbonate", "SMILES": "C[C@H]1COC(=O)O1"})
        _, is_new_1 = reg.register_or_merge(rac_pc)
        rec_2, is_new_2 = reg.register_or_merge(r_pc)

        self.assertTrue(is_new_1)
        self.assertTrue(is_new_2)
        self.assertEqual(len(reg.unique_molecules), 2)
        self.assertEqual(len(reg.variant_events), 1)
        self.assertIn("Stereo_Or_Isotope_Variant_Of(MOL_0001)", rec_2["Structure_Flags"])

    def test_criterion_3_missing_experimental_data_not_fabricated(self) -> None:
        self.assertEqual(self.prop_issues, [])
        missing_rows = self.properties_df[self.properties_df["Missing_Flag"] == True]  # noqa: E712
        self.assertEqual(len(missing_rows), 2)
        for _, row in missing_rows.iterrows():
            self.assertEqual(row["Raw_Value"], "")
            self.assertEqual(row["Standard_Value"], "")

    def test_criterion_4_and_5_data_types_and_multisource_coexistence(self) -> None:
        dmso2_props = self.properties_df[
            self.properties_df["Molecule_Name_Input"] == "Dimethyl sulfone"
        ]
        bp_rows = dmso2_props[dmso2_props["Property_Name"] == "Boiling_Point"]
        self.assertEqual(len(bp_rows), 3)
        self.assertEqual(set(bp_rows["Data_Type"].tolist()), {"Experimental", "Predicted"})
        self.assertIn("Calculated", set(dmso2_props["Data_Type"].tolist()))

        bad_prop = validate_record(
            {
                "Property_Name": "Flash_Point",
                "Raw_Value": "50",
                "Raw_Unit": "C",
                "Data_Type": "Guessed_Value",
                "Source_ID": "SRC_001",
            }
        )
        self.assertFalse(bad_prop["is_valid"])

    def test_criterion_6_rule_traceability_and_unit_conversion(self) -> None:
        tfe_row = self.molecules_df[
            self.molecules_df["Name"] == "2,2,2-Trifluoroethanol"
        ].iloc[0]
        self.assertIn("FG_009:Fluorinated_Group", tfe_row["Matched_Rule_IDs"])
        self.assertIn("FG_010:Hydroxyl_Alcohol", tfe_row["Matched_Rule_IDs"])

        sn_bp = self.properties_df[self.properties_df["Property_ID"] == "PROP_004"].iloc[0]
        self.assertEqual(sn_bp["Raw_Value"], "539.15")
        self.assertAlmostEqual(float(sn_bp["Standard_Value"]), 266.0, places=2)

    def test_search_by_name_alias_group_and_target_tag(self) -> None:
        # 先把内存 dataframe 临时测试查询逻辑
        tmp_csv = PROJECT_ROOT / "exports" / "_unit_test_molecules.csv"
        self.molecules_df.to_csv(tmp_csv, index=False, encoding="utf-8")
        try:
            by_name = self.manager.search_molecules(
                keyword="Diethyl ethylphosphonate", molecules_csv=tmp_csv
            )
            self.assertEqual(len(by_name), 1)
            by_target = self.manager.search_molecules(
                target_tag="Flame_Retardant", molecules_csv=tmp_csv
            )
            self.assertEqual(len(by_target), 2)  # DEEP + TFE
        finally:
            if tmp_csv.exists():
                tmp_csv.unlink()

    def test_excel_utf8_bom_and_gbk_fallback_compatibility(self) -> None:
        """验证所有 data/*.csv 均具备 UTF-8 BOM + CRLF（防 Excel 乱码串行），且支持读取 GBK 保存的 CSV。"""
        for csv_file in sorted((PROJECT_ROOT / "data").glob("*.csv")):
            raw_bytes = csv_file.read_bytes()
            self.assertTrue(
                raw_bytes.startswith(b"\xef\xbb\xbf"),
                f"{csv_file.name} 缺少 UTF-8 BOM 头，Excel 双击打开会乱码",
            )
            self.assertIn(b"\r\n", raw_bytes, f"{csv_file.name} 应使用标准 CRLF 换行符")

        # 模拟用户在中文 Windows Excel 中另存为 ANSI (GB18030/GBK) 编码的 CSV
        gbk_tmp = PROJECT_ROOT / "exports" / "_unit_test_gbk.csv"
        try:
            gbk_content = "Name,Notes\r\nEthylene carbonate,商业电解液高介电环状碳酸酯基准\r\n"
            gbk_tmp.write_bytes(gbk_content.encode("gb18030"))
            df_gbk = read_csv_safe(gbk_tmp)
            self.assertEqual(df_gbk.iloc[0]["Notes"], "商业电解液高介电环状碳酸酯基准")

            # 重新通过 write_csv_safe 写出后应自动带有 UTF-8 BOM
            write_csv_safe(df_gbk, gbk_tmp)
            self.assertTrue(gbk_tmp.read_bytes().startswith(b"\xef\xbb\xbf"))
        finally:
            if gbk_tmp.exists():
                gbk_tmp.unlink()


if __name__ == "__main__":
    unittest.main()
