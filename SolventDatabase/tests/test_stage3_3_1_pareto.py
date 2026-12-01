import unittest

from main import build_arg_parser
from modules.database import SolventDatabaseManager
from modules.target_screening import screen
from modules.multiobjective_screening import pareto


class TestLocalFrontier(unittest.TestCase):
    def run_local(self, *metrics):
        args = build_arg_parser().parse_args(["--screen", "flame_retardant", "--pareto-mode",
            "selected_metrics", *[arg for metric in metrics for arg in ("--metric", metric)]])
        return screen(SolventDatabaseManager(), args)

    def test_requires_two_distinct_metrics(self):
        for metrics in [(), ("Flash_Point",), ("Flash_Point", "Flash_Point")]:
            with self.assertRaises(ValueError):
                self.run_local(*metrics)

    def test_counts_and_temperature_separation(self):
        summary, matrix, _, result = self.run_local("Flash_Point", "Vapor_Pressure")
        complete = result[result.Complete_Selected_Metrics]
        self.assertEqual(len(complete), 2)
        self.assertEqual(set(result.Pareto_Status), {"INSUFFICIENT_COMPARABLE_CANDIDATES"})
        admitted = matrix[(matrix.Status == "ADMITTED") & matrix.Entity_ID.isin(complete.Entity_ID)]
        self.assertEqual(set(admitted[admitted.Property_Name == "Vapor_Pressure"].Temperature_C.astype(float)), {20,25})
        registered = SolventDatabaseManager().load_molecules_db()
        total = (registered.Molecule_Status != "Excluded").sum()
        for key, count in [("Total_Entities",total), ("Entities_With_Any_Admitted_Data",7),
                           ("Entities_With_Complete_Selected_Metrics",2), ("Entities_With_No_Records",total - matrix.loc[matrix.Property_ID!="","Entity_ID"].nunique()),
                           ("Entities_With_Rejected_Records",9)]:
            self.assertIn(f"| {key} | {count} |",summary)
        self.assertTrue({"MISSING_DATA","INSUFFICIENT_EVIDENCE","CONDITION_MISMATCH"} <= set(matrix.Outcome))

    def test_matched_peer_and_changed_cup_or_pressure(self):
        import json
        import pandas as pd
        _, matrix, _, result = self.run_local("Flash_Point","Vapor_Pressure")
        source = result[result.Complete_Selected_Metrics].iloc[0].Entity_ID
        original = matrix[matrix.Entity_ID == source]
        peer = original.assign(Entity_ID="comparison")
        directions = {"Flash_Point":"max","Vapor_Pressure":"min"}
        for index, value in [(1,"Open_Cup"),(4,80.0)]:
            matched = pd.concat([original,peer],ignore_index=True)
            self.assertEqual(set(pareto(matched,directions).Pareto_Status), {"NONDOMINATED"})
            idx = matched.index[(matched.Entity_ID == "comparison") & (matched.Property_Name == "Flash_Point")
                                & (matched.Status == "ADMITTED")]
            for i in idx:
                conditions = json.loads(matched.at[i,"Cohort"])
                conditions[index] = value
                matched.at[i,"Cohort"] = json.dumps(conditions,ensure_ascii=False)
            self.assertEqual(set(pareto(matched,directions).Pareto_Status), {"INSUFFICIENT_COMPARABLE_CANDIDATES"})
