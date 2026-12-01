"""测试阶段二：基础描述符+三维体积、复合官能团、Morgan 指纹隔离、描述符标准化及五项质量验收。"""

from __future__ import annotations

import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from modules import (  # noqa: E402
    SolventDatabaseManager,
    Stage2DescriptorPipeline,
    calculate_descriptors,
    calculate_morgan_fingerprint,
    compute_tanimoto_similarity,
    identify_functional_groups,
    read_csv_safe,
    search_similar_molecules,
    standardize_descriptors,
    verify_rule_examples,
)


class TestStage2Features(unittest.TestCase):
    def test_2_1_exact_mass_and_3d_vdw_volume(self) -> None:
        """测试 12 项核心二维描述符 (含 Exact_Mass) 与可复现 3D 范德华体积计算。"""
        d1 = calculate_descriptors("COP(=O)(OC)OC", include_3d_volume=True)
        d2 = calculate_descriptors("COP(=O)(OC)OC", include_3d_volume=True)
        self.assertTrue(d1["is_valid"])
        self.assertAlmostEqual(d1["Exact_Mass"], 140.023845, places=4)
        self.assertIsNotNone(d1["RDKit_VdW_Volume_3D"])
        self.assertGreater(d1["RDKit_VdW_Volume_3D"], 80.0)
        # 固定随机种子确保可复现一致
        self.assertEqual(d1["RDKit_VdW_Volume_3D"], d2["RDKit_VdW_Volume_3D"])

        # 多组分盐不强行估算单一分子体积，严格返回 None
        salt_desc = calculate_descriptors(
            "[Li+].O=S(=O)(F)[N-]S(=O)(=O)F", include_3d_volume=True
        )
        self.assertTrue(salt_desc["is_valid"])
        self.assertIsNone(salt_desc["RDKit_VdW_Volume_3D"])

    def test_2_2_multi_functional_groups_and_sulfonamide_vs_sulfone(self) -> None:
        """验证复合多官能团（含氟磺酰胺 FSA/DMTMSA、含氟磷酸酯 TFP、腈醚）与正反例规则库。"""
        self.assertEqual(verify_rule_examples(), [])

        fsa = identify_functional_groups("CN(C)S(=O)(=O)F")
        self.assertEqual(sorted(fsa["matched_rule_ids"]), ["FG_008", "FG_009"])

        dmtmsa = identify_functional_groups("CN(C)S(=O)(=O)C(F)(F)F")
        self.assertEqual(sorted(dmtmsa["matched_rule_ids"]), ["FG_008", "FG_009"])

        tfp = identify_functional_groups("FC(F)(F)COP(=O)(OCC(F)(F)F)OCC(F)(F)F")
        self.assertEqual(sorted(tfp["matched_rule_ids"]), ["FG_004", "FG_009"])

    def test_2_3_morgan_fingerprint_and_similarity_search(self) -> None:
        """验证 Morgan 指纹计算与结构相似分子排序（TMP 与 TEP 相似度显著高于碳酸酯）。"""
        fp_tmp = calculate_morgan_fingerprint("COP(=O)(OC)OC")
        self.assertTrue(fp_tmp["is_valid"])
        self.assertEqual(fp_tmp["n_bits"], 2048)
        self.assertGreater(fp_tmp["on_bit_count"], 5)

        sim_tmp_tep = compute_tanimoto_similarity(
            "COP(=O)(OC)OC", "CCOP(=O)(OCC)OCC"
        )
        sim_tmp_ec = compute_tanimoto_similarity("COP(=O)(OC)OC", "O=C1OCCO1")
        self.assertIsNotNone(sim_tmp_tep)
        self.assertIsNotNone(sim_tmp_ec)
        self.assertGreater(sim_tmp_tep, sim_tmp_ec)  # type: ignore[arg-type]

        mgr = SolventDatabaseManager(base_dir=PROJECT_ROOT)
        db_df = mgr.load_molecules_db()
        top_hits = search_similar_molecules(
            "COP(=O)(OC)OC", db_df, top_k=3, exclude_exact_self=True
        )
        self.assertFalse(top_hits.empty)
        # 排除磷酸三甲酯自身后，库内最相似的应为磷酸三乙酯或乙基膦酸二乙酯
        self.assertIn(
            top_hits.iloc[0]["Name"],
            {"Triethyl phosphate", "Diethyl ethylphosphonate"},
        )

    def test_2_4_descriptor_standardization_preserves_raw_and_handles_zero_variance(self) -> None:
        """验证标准化不篡改原始表、零方差特征置 0.0 无 NaN，且同时支持 StandardScaler 与 RobustScaler。"""
        sample_df = pd.DataFrame(
            [
                {
                    "Molecule_ID": "M1",
                    "Name": "A",
                    "InChIKey": "IK1",
                    "SMILES": "CCO",
                    "Molecular_Weight": 46.07,
                    "TPSA": 20.23,
                    "Aromatic_Ring_Count": 0,
                },
                {
                    "Molecule_ID": "M2",
                    "Name": "B",
                    "InChIKey": "IK2",
                    "SMILES": "COC(=O)OC",
                    "Molecular_Weight": 90.08,
                    "TPSA": 35.53,
                    "Aromatic_Ring_Count": 0,
                },
                {
                    "Molecule_ID": "M3",
                    "Name": "C",
                    "InChIKey": "IK3",
                    "SMILES": "CCOP(=O)(OCC)OCC",
                    "Molecular_Weight": 182.16,
                    "TPSA": 44.76,
                    "Aromatic_Ring_Count": 0,
                },
            ]
        )
        orig_copy = sample_df.copy()
        feats = ["Molecular_Weight", "TPSA", "Aromatic_Ring_Count"]

        std_df, params_df = standardize_descriptors(
            sample_df, feature_columns=feats, method="StandardScaler"
        )
        # 原始输入表丝毫未变
        pd.testing.assert_frame_equal(sample_df, orig_copy)
        # 标准差为 0 的特征安全置为 0.0，无任何 NaN
        self.assertEqual(int(std_df.isna().sum().sum()), 0)
        self.assertTrue((std_df["Z_Aromatic_Ring_Count"] == 0.0).all())
        arom_param = params_df[params_df["Feature"] == "Aromatic_Ring_Count"].iloc[0]
        self.assertTrue(bool(arom_param["Zero_Variance_Flag"]))
        # 非零方差列均值约为 0，标准差约为 1
        self.assertAlmostEqual(float(std_df["Z_Molecular_Weight"].mean()), 0.0, places=5)
        self.assertAlmostEqual(
            float(np.std(std_df["Z_Molecular_Weight"].to_numpy(), ddof=0)), 1.0, places=5
        )

        # RobustScaler 同样无 NaN
        rob_df, _ = standardize_descriptors(
            sample_df, feature_columns=feats, method="RobustScaler"
        )
        self.assertEqual(int(rob_df.isna().sum().sum()), 0)

    def test_2_5_full_stage2_pipeline_and_qa_checks(self) -> None:
        """在独立沙盒目录复制真实分子库运行阶段二全流程，验证五项质量检查与指纹/描述符物理隔离。"""
        tmp_dir = Path(tempfile.mkdtemp())
        try:
            for sub in ("data", "config", "exports"):
                (tmp_dir / sub).mkdir()
            shutil.copy(
                PROJECT_ROOT / "data" / "molecules.csv",
                tmp_dir / "data" / "molecules.csv",
            )
            shutil.copy(
                PROJECT_ROOT / "config" / "functional_groups.yaml",
                tmp_dir / "config" / "functional_groups.yaml",
            )
            shutil.copy(
                PROJECT_ROOT / "config" / "descriptors.yaml",
                tmp_dir / "config" / "descriptors.yaml",
            )

            mgr = SolventDatabaseManager(base_dir=tmp_dir)
            pipe = Stage2DescriptorPipeline(db_manager=mgr)
            qa = pipe.run(write_back_db=True)

            self.assertTrue(qa["all_passed"])
            self.assertEqual(qa["core_2d_coverage_pct"], 100.0)
            self.assertTrue(qa["traceability_passed"])

            raw_df = read_csv_safe(qa["output_paths"]["raw_descriptors"])
            std_df = read_csv_safe(qa["output_paths"]["standardized_descriptors"])
            fp_npz = np.load(qa["output_paths"]["morgan_fp_npz"])

            # 确认原始描述符表保留物理数值，标准化表仅含 Z_ 连续列（不含任何 2048 维指纹列）
            self.assertIn("Exact_Mass", raw_df.columns)
            self.assertIn("RDKit_VdW_Volume_3D", raw_df.columns)
            self.assertNotIn("Z_Exact_Mass", std_df.columns)  # 默认剔除与 MW 完全共线的 Exact_Mass
            self.assertIn("Z_Molecular_Weight", std_df.columns)
            self.assertEqual(fp_npz["bits"].shape, (len(raw_df), 2048))
        finally:
            shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
