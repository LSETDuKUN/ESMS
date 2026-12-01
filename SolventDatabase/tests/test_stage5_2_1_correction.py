import io
import json
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd
from modules.csv_io import read_csv_safe, write_csv_safe
from ui.services.molecule_service import MoleculeWorkbenchService
from ui.services.source_correction import correction, lookup_doi


class TestCorrections(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        root=Path(self.tmp.name)
        base=Path(__file__).resolve().parents[1]
        for folder in ("data","config"):
            shutil.copytree(base/folder,root/folder)
        self.s=MoleculeWorkbenchService(root)
        self.d=self.s.data_dir
        self.args=dict(action="unlink",old="SRC_015",reason="test evidence",reviewer="tester")

    def apply(self,**changes):
        kw=self.args|changes
        preview=correction(self.s,"MOL_0020",{},**kw)
        return correction(self.s,"MOL_0020",{},confirmation=preview["token"],**kw)

    def test_metadata_resolution_does_not_assert_relevance(self):
        msg={"DOI":"10.1000/abc","title":["Unrelated review"],"type":"review","issued":{"date-parts":[[2024]]},
             "container-title":["Example"],"author":[{"given":"A","family":"B"}]}
        with patch("ui.services.source_correction.urlopen",return_value=io.BytesIO(json.dumps({"message":msg}).encode())):
            meta=lookup_doi("https://doi.org/10.1000/ABC")
        self.assertEqual((meta["Status"],meta["Authors"],meta["Year"]),("DOI_Resolved",["A B"],2024))
        with self.assertRaises(ValueError):
            self.apply(action="replace",doi=meta["DOI"],kind="Review",state="Verified_Primary",metadata=meta)
        self.apply(action="replace",doi=meta["DOI"],kind="Review",state="DOI_Resolved",metadata=meta)
        src=read_csv_safe(self.d/"sources.csv").iloc[-1]
        self.assertEqual((src.Verification_Status,src.Source_Reliability),("DOI_Resolved","Unassessed"))
        q=self.s.load_import_queue().set_index("Committed_Molecule_ID").loc["MOL_0020"]
        self.assertEqual((q.Source_DOI,q.Committed_Source_ID),(meta["DOI"],src.Source_ID))

    def test_lookup_unavailable(self):
        for err in [TimeoutError(),OSError("404")]:
            with patch("ui.services.source_correction.urlopen",side_effect=err):
                self.assertEqual(lookup_doi("10.1000/abc")["Status"],"Pending_DOI_Check")

    def test_unlink_shared_and_preserve_structure(self):
        mol=read_csv_safe(self.d/"molecules.csv")
        mol.loc[0,"Source_ID"]="SRC_LOCAL; SRC_015"
        write_csv_safe(mol,self.d/"molecules.csv")
        properties=(self.d/"properties.csv").read_bytes()
        history=self.s.audit_logger.load_history()
        result=self.apply()
        new=read_csv_safe(self.d/"molecules.csv")
        pd.testing.assert_frame_equal(mol.drop(columns=["Source_ID","Record_Origin"]),new.drop(columns=["Source_ID","Record_Origin"]))
        self.assertNotIn("10.1149",new.loc[new.Molecule_ID=="MOL_0020","Record_Origin"].item())
        self.assertEqual(new.loc[0,"Source_ID"],mol.loc[0,"Source_ID"])
        self.assertEqual(read_csv_safe(self.d/"sources.csv").set_index("Source_ID").at["SRC_015","Verification_Status"],"Verified")
        self.assertEqual(properties,(self.d/"properties.csv").read_bytes())
        pd.testing.assert_frame_equal(history,self.s.audit_logger.load_history().iloc[:-1])
        self.assertTrue((Path(result["backup"])/"audit/review_history.csv").exists())

    def test_partial_commit_restores_four_tables(self):
        paths=[self.d/"molecules.csv",self.d/"sources.csv",self.s.queue_path,self.s.audit_logger.audit_path]
        q=self.s.load_import_queue()
        i=q.index[q.Committed_Molecule_ID=="MOL_0020"][0]
        q.loc[i,["Committed_Molecule_ID","Committed_Source_ID","Committed_At","Source_DOI"]]=["","","","10.1000/unit-test"]
        write_csv_safe(q,self.s.queue_path)
        before=[p.read_bytes() for p in paths]
        for position in (2,3,4):
            with self.assertRaises(RuntimeError):
                self.s.commit_confirmed_molecules(queue_ids=[q.at[i,"Queue_ID"]],simulate_write_failure=position)
            self.assertEqual([p.read_bytes() for p in paths],before)
        self.s.commit_confirmed_molecules(queue_ids=[q.at[i,"Queue_ID"]])
        self.assertEqual(read_csv_safe(paths[1]).iloc[-1].Verification_Status,"Pending_DOI_Check")
