"""Cross-check the published roll fallback, sky statuses and matched preshot tables."""
from pathlib import Path
import csv
import json
import unittest

ROOT=Path(__file__).resolve().parents[1]/"results"


def rows(path):
    return list(map(json.loads,(ROOT/path).read_text(encoding="utf-8-sig").splitlines()))


class MatchedData(unittest.TestCase):
    def test_orion_snapshot(self):
        p=ROOT/"M2-71/orion"
        s=json.loads((p/"summary.json").read_text(encoding="utf8"))
        self.assertTrue(s["simulated"] and not s["hardware_approved"])
        with (p/"comparison.csv").open(encoding="utf-8-sig",newline="") as fh:
            a=list(csv.DictReader(fh))
        self.assertEqual(len(a),7)
        self.assertEqual(len(s["rows"]),7)
        for r,b in zip(s["rows"],a):
            self.assertEqual(r["name"],b["name"])
            self.assertAlmostEqual(float(b["preshot_s"])+r["exposure_s"],r["total_s"])
            self.assertLessEqual(max(r["guarded_model_px"],r["center_px"]),.5)
            self.assertAlmostEqual(r["next_s"],r["exposure_s"]+.1)
            self.assertGreater(r["next_model_px"],.5)

    def test_decision_sees_only_prefix(self):
        for r in rows("M2-71/preview/early.jsonl"):
            choices=r["trials"]
            self.assertLessEqual(r["goal_s"],r["reference_s"]+1e-9)
            self.assertGreaterEqual(r["goal_s"],r["reference_s"]*.98-1e-9)
            for n in range(3,r["selected"]):
                self.assertNotIn(choices[str(n)]["status"],("pass","truth_failed"))
            for n in ("5",str(r["selected"])):
                self.assertEqual(choices[n]["seconds"],r["goal_s"])
                self.assertLessEqual(choices[n]["center_px"],.5)

    def test_sky_audit(self):
        from scripts.m72_sky import select
        sky=rows("M2-72/sky.jsonl")
        audit=rows("M2-72/audit.jsonl")
        self.assertEqual(len({(r["i"],r["j"]) for r in sky}),66*24)
        def key(r):
            return (r["i"],r["j"],r["seconds"])
        self.assertEqual(list(map(key,select(sky))),list(map(key,audit)))
        for r in sky+audit:
            if r["status"]=="pass":
                self.assertEqual(r["visibility"],"clear")
                self.assertLessEqual(max(r["model_px"],r["center_px"]),.50)
                self.assertLessEqual(r["radial_um"],1300.)
            else:
                self.assertNotIn("seconds",r)
        for r in audit:
            self.assertLessEqual(r["center_after_px"],r["center_before_px"])
            self.assertLessEqual(max(r["edge_plus_drift_px"],r["center_plus_drift_px"]),.5)
            self.assertAlmostEqual(r["frames"]*r["sub_s"],r["seconds"])

    def test_all_roll_outliers_retained(self):
        roll=rows("M2-72/roll.jsonl")
        cases=rows("M2-72/exceptions.jsonl")
        def key(r):
            return (r["lens"],r["mm"],r["target"],r["ha"],r["roll"])
        self.assertEqual(len({key(r) for r in roll}),432)
        unexpected={key(r) for r in roll if "delta_center" not in r or r["delta_center"]>.01 or r["delta_full"]>.05}
        self.assertEqual(unexpected,{key(r) for r in cases})
        for r in cases:
            v=r["trials"][-1]
            self.assertEqual((v["five"]["status"],v["three"]["status"]),("pass","pass"))
            if r["reason"]=="duration":
                self.assertLess(v["seconds"],r["requested"])
            else:
                self.assertEqual(v["seconds"],r["requested"])
                self.assertGreater(v["delta_center"],.01)
