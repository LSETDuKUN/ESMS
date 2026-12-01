import hashlib
import unittest

import pandas as pd

from main import build_arg_parser
from modules.database import SolventDatabaseManager
from modules.multiobjective_screening import pareto
from modules.target_screening import screen


class TestTargetScreening(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.db = SolventDatabaseManager()
        cls.parser = build_arg_parser()

    def analyze(self, mode, *options):
        args = self.parser.parse_args(["--screen", mode, *options])
        return screen(self.db, args)

    def test_flash_methods(self):
        for method in ("Open_Cup", "Closed_Cup"):
            _, _, audit, _ = self.analyze("flame_retardant", "--metric", "Flash_Point", "--method", method)
            self.assertEqual(set(audit[audit.Admitted].Test_Method), {method})
            self.assertFalse(audit.set_index("Property_ID").at["PROP_053", "Admitted"])

    def test_high_temperature_and_conflicts(self):
        _, _, audit, _ = self.analyze("high_temperature", "--temperature", "70")
        records = audit.set_index("Property_ID")
        for pid in ("PROP_034", "PROP_066", "PROP_015", "PROP_016"):
            self.assertFalse(records.at[pid, "Admitted"])
        self.assertTrue(records.at["PROP_087", "Admitted"])
        self.assertEqual(records.at["PROP_015","Rejection_Code"], "L2_UNRESOLVED_DATA_CONFLICT")

    def test_missing_and_evidence_channels(self):
        summary, matrix, audit, frontier = self.analyze("high_voltage")
        self.assertIn("实验氧化稳定性证据不足", summary)
        self.assertFalse(audit.set_index("Property_ID").at["PROP_012","Admitted"])
        self.assertTrue(matrix[matrix.Status == "MISSING_DATA"].Numeric_Value.isna().all())
        self.assertFalse((matrix[matrix.Property_Name == "HOMO"].Status == "ADMITTED").any())
        self.assertEqual(set(frontier.Pareto_Status), {"INSUFFICIENT_COMPARABLE_CANDIDATES"})

    def test_independent_sources_and_pending(self):
        _, matrix, audit, _ = self.analyze("flame_retardant")
        self.assertFalse(audit.set_index("Property_ID").at["PROP_088","Admitted"])
        selected = matrix[matrix.Property_ID.isin(["PROP_075","PROP_076"])]
        self.assertEqual(len(selected), 2)
        self.assertEqual(selected.Source_ID.nunique(), 2)

    def test_dominance_cohorts_and_ambiguous_values(self):
        records = [(e,p,"ADMITTED","ADMITTED_OK",v,"same") for e,x,y in
                   [("a",1,4),("b",2,3),("c",0,2),("d",1,4)] for p,v in [("x",x),("y",y)]]
        records.append(("d","x","ADMITTED","ADMITTED_OK",0,"same"))
        table = pd.DataFrame(records, columns=["Entity_ID","Property_Name","Status","Code","Numeric_Value","Cohort"])
        result = pareto(table, {"x":"min","y":"max"}).set_index("Entity_ID")
        self.assertEqual(result.Pareto_Status.to_dict(), dict(a="NONDOMINATED",b="DOMINATED",
                         c="NONDOMINATED",d="INSUFFICIENT_COMPARABLE_CANDIDATES"))

    def test_screening_preserves_raw_files(self):
        def hashes():
            return {p.name: hashlib.sha256(p.read_bytes()).digest() for p in self.db.data_dir.glob("*.csv")}
        original = hashes()
        for mode in ("flame_retardant","high_temperature","high_voltage"):
            self.analyze(mode)
        self.assertEqual(original, hashes())
