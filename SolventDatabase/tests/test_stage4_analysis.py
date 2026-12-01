import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
from PIL import Image
from sklearn.preprocessing import StandardScaler

from main import build_arg_parser
from modules.database import SolventDatabaseManager
from modules.csv_io import read_csv_safe, write_csv_safe
from modules.descriptor_statistics import descriptor_sample
from modules.stage4_analysis import run_analysis
from modules.property_visualization import visualize


class TestStage4(unittest.TestCase):
    def test_full_export_and_sample(self):
        db=SolventDatabaseManager()
        source=db.export_dir/"stage3_3_screening"
        with TemporaryDirectory() as temp:
            import shutil
            db.export_dir=Path(temp)
            shutil.copytree(source,db.export_dir/"stage3_3_screening")
            snapshots={p:hashlib.sha256(p.read_bytes()).digest() for p in db.data_dir.glob("*.csv")}
            run_analysis(db,build_arg_parser().parse_args(["--stage4"]))
            out=db.export_dir/"stage4_visualization"
            mol,x,selected=descriptor_sample(db)
            active=x[selected].loc[:,x[selected].nunique()>1].dropna()
            weights=pd.read_csv(out/"pca_loadings.csv",index_col=0)
            self.assertEqual(list(weights.index),list(active))
            scores=pd.read_csv(out/"pca_scores.csv",index_col=0)
            self.assertEqual(scores.Name.to_dict(),mol.loc[active.index,"Name"].to_dict())
            np.testing.assert_allclose(StandardScaler().fit_transform(active) @ weights,scores[["PC1","PC2"]],atol=1e-9)
            counts=pd.read_csv(out/"property_coverage.csv")
            self.assertTrue((counts.Eligible_Entities==counts[["MISSING_DATA","INSUFFICIENT_EVIDENCE","CONDITION_MISMATCH","ADMITTED"]].sum(axis=1)).all())
            evidence=read_csv_safe(out/"coverage_evidence.csv")
            self.assertTrue((evidence[evidence.Status=="MISSING_DATA"].Numeric_Value=="").all())
            for name in ("pca_score_plot","pca_loading_plot","descriptor_correlation_pearson",
                         "descriptor_correlation_spearman","property_coverage_heatmap","high_temperature/phase_parallel_profiles"):
                with Image.open(out/(name+".png")) as img:
                    self.assertGreater(img.info["dpi"][0],299)
                    img.verify()
                self.assertTrue(ET.parse(out/(name+".svg")).getroot().tag.endswith("svg"))
            self.assertFalse(list(out.rglob("local_pareto.png")))
            self.assertTrue(all(hashlib.sha256(p.read_bytes()).digest()==h for p,h in snapshots.items()))

    def test_pareto_plot_requires_matched_pressure(self):
        db=SolventDatabaseManager()
        sample=read_csv_safe(db.export_dir/"stage3_3_screening/flame_retardant/screening_results.csv")
        props=["Flash_Point","Vapor_Pressure"]
        template=sample[(sample.Entity_ID=="MOL_0011")&(sample.Status=="ADMITTED") & sample.Property_Name.isin(props)].drop_duplicates("Property_Name")
        self.assertEqual(len(template),2)
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            peer=template.assign(Entity_ID="test_peer")
            for mismatch in (False,True):
                out=root/str(mismatch)
                out.mkdir()
                if mismatch:
                    peer.loc[peer.Property_Name=="Flash_Point","Pressure_kPa"]="80"
                write_csv_safe(pd.concat([template,peer]),root/"screening_results.csv")
                visualize(db,out,"flame_retardant",root)
                self.assertEqual((out/"parallel_coordinates.svg").exists(),not mismatch)
                self.assertEqual((out/"local_pareto.png").exists(),not mismatch)
