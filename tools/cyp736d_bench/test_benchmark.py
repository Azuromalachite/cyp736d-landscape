"""Synthetic paired receipts exercise the scorer without inference."""
import hashlib
import json
import unittest
from pathlib import Path

import benchmark as b


class Audit(unittest.TestCase):
    def setUp(self):
        self.data = b.panel()
        self.rows = list(b.plan(self.data))
        for row in self.rows:
            case = self.data[row["case"]]
            pose = case["pose"]
            m = {f: pose[f] for f in ("cip_3D", "closest_atom_to_Fe", "C3_to_Fe_A",
                                       "C2_to_Fe_A", "clashes_lt2A")}
            m.update(fe_sg_A=case["fe_sg_A"], axial_cys=case["axial_cys"])
            row.update(input_sha256=hashlib.sha256(row["case"].encode()).hexdigest(),
                       build_sha256=hashlib.sha256(row["arm"].encode()).hexdigest(),
                       status="completed", metrics=m,
                       elapsed_s=2 if row["arm"] == "reference" else 1)

    def score(self):
        return b.score(self.rows, self.data)

    def test_replay(self):
        expected = Path(__file__).with_name("baseline.json").read_text(encoding="utf-8")
        self.assertEqual(b.baseline(self.data), json.loads(expected))
        self.assertEqual(len(self.rows), 64)
        self.assertTrue(self.score()["all_pairs_same_class"])
        self.assertEqual(self.score()["median_case_speedup"], 2)

    def test_atom_flip(self):
        self.rows[1]["metrics"].update(closest_atom_to_Fe="C2", C2_to_Fe_A=4)
        wt = self.score()["cases"][self.rows[0]["case"]]
        self.assertEqual((wt["exact"], wt["broad"]), (3, 4))

    def test_class_flip(self):
        self.rows[1]["metrics"]["closest_atom_to_Fe"] = "C6"
        self.assertFalse(self.score()["all_pairs_same_class"])

    def test_quality(self):
        for f, v in (("cip_3D", "R"), ("clashes_lt2A", 1), ("axial_cys", "CYS1")):
            m = self.rows[1]["metrics"]
            old, m[f] = m[f], v
            self.assertEqual(self.score()["cases"][self.rows[0]["case"]]["eligible"], 3)
            m[f] = old

    def test_failure(self):
        self.rows[1].update(status="oom", metrics=None)
        self.assertIsNone(self.score()["median_case_speedup"])
        self.assertEqual(self.score()["failures"]["candidate"], 1)
        self.assertFalse(self.score()["all_pairs_same_class"])

    def test_nonfinite(self):
        self.rows[0]["metrics"]["fe_sg_A"] = float("nan")
        with self.assertRaises(ValueError):
            self.score()

    def test_mismatch(self):
        for f, v in (("build_sha256", "0"*64), ("input_sha256", "1"*64),
                     ("elapsed_s", -1), ("seed", 999)):
            old, self.rows[0][f] = self.rows[0][f], v
            with self.assertRaises(ValueError):
                self.score()
            self.rows[0][f] = old

    def test_duplicates(self):
        self.rows[1] = self.rows[0]
        with self.assertRaises(ValueError):
            self.score()

    def test_missing(self):
        self.rows.pop()
        with self.assertRaises(ValueError):
            self.score()

    @unittest.skipUnless(Path("/bin/sh").exists(), "POSIX adapter")
    def test_cpu_runner(self):
        import tempfile
        import run_pairs
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for row in self.rows:
                (root / (row["case"] + ".json")).write_text(
                    json.dumps(row["metrics"]), encoding="utf-8")
            for arm in b.ARMS:
                (root / arm).write_text(arm, encoding="utf-8")
            adapter = root / "adapter"
            adapter.write_text('#!/bin/sh\ncp "$2" "$4/metrics.json"\n', encoding="utf-8")
            adapter.chmod(0o700)
            out = root / "out"
            report = run_pairs.run(root, adapter, out, 10)
            self.assertTrue(report["all_pairs_same_class"])
            rows = json.loads((out / "attempts.json").read_text(encoding="utf-8"))
            self.assertEqual(len(rows), 64)
            with self.assertRaises(FileExistsError):
                run_pairs.run(root, adapter, out, 10)

    def test_table(self):
        doc = Path(__file__).with_name("README.md").read_text(encoding="utf-8")
        for v in b.baseline(self.data)["cases"].values():
            self.assertIn(f"| {v[2]} | {v[3]:.3f} | {v[4]:.3f} |", doc)
