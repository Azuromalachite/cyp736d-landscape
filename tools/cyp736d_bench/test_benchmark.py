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
            # Synthetic placeholder distances serve only to exercise the scorer.
            atoms = dict.fromkeys(sorted(b.ATOMS), 10.0)
            atoms.update(C2=m["C2_to_Fe_A"], C3=m["C3_to_Fe_A"])
            atoms[m["closest_atom_to_Fe"]] = pose["closest_dist_A"]
            m["atom_to_Fe_A"] = atoms
            row.update(adapter_sha256="a"*64, returncode=0,
                       input_sha256=hashlib.sha256(row["case"].encode()).hexdigest(),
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
        self.rows[1]["metrics"]["atom_to_Fe_A"]["C2"] = 4
        self.assertTrue(self.score()["review_required"])
        wt = self.score()["cases"][self.rows[0]["case"]]
        self.assertEqual((wt["exact"], wt["broad"]), (3, 4))

    def test_class_flip(self):
        self.rows[1]["metrics"]["closest_atom_to_Fe"] = "C6"
        self.rows[1]["metrics"]["atom_to_Fe_A"]["C6"] = 4
        self.assertFalse(self.score()["all_pairs_same_class"])

    def test_quality(self):
        for f, v in (("cip_3D", "R"), ("clashes_lt2A", 1), ("axial_cys", "CYS1")):
            m = self.rows[1]["metrics"]
            old, m[f] = m[f], v
            self.assertEqual(self.score()["cases"][self.rows[0]["case"]]["eligible"], 3)
            m[f] = old

    def test_failure(self):
        self.rows[1].update(status="oom", metrics=None, returncode=42)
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

    def test_order_neutral_and_reciprocal(self):
        for penalty in (1.1, 1.2, 1.5, 2):
            for i, row in enumerate(self.rows):
                row["elapsed_s"] = 1 if i % 2 else penalty
            report = self.score()
            self.assertAlmostEqual(report["median_case_speedup"], 1)
            order = report["cases"][b.WT]["speedup_by_first_arm"]
            self.assertAlmostEqual(order["reference"], penalty)
            self.assertAlmostEqual(order["candidate"], 1/penalty)
        for i, row in enumerate(self.rows):
            row["elapsed_s"] = i+1
        forward = self.score()["median_case_speedup"]
        for row in self.rows:
            row["elapsed_s"] = 1 / row["elapsed_s"]
        self.assertAlmostEqual(forward*self.score()["median_case_speedup"], 1)

    def test_shared_control_collapse(self):
        for row in self.rows:
            if row["case"] == b.SA:
                m = row["metrics"]
                m.update(closest_atom_to_Fe="C3", C3_to_Fe_A=4)
                m["atom_to_Fe_A"]["C3"] = 4
        result = self.score()
        self.assertTrue(result["all_pairs_same_class"])
        self.assertFalse(result["controls_preserved"])
        self.assertTrue(result["review_required"])
        self.assertIsNone(result["median_case_speedup"])
        self.assertEqual(result["timing_only_speedup"], 2)
        self.assertFalse(result["controls"]["reference"]["101"]["preserved"])

    def test_receipt_contradictions(self):
        for key, value in (("returncode", 42), ("returncode", False),
                           ("invalid_metrics", True), ("adapter_sha256", "b"*64),
                           ("adapter_sha256", None), ("seed", 101.0)):
            with self.subTest(key=key), self.assertRaises(ValueError):
                b.score([dict(self.rows[0], **{key: value}), *self.rows[1:]], self.data)

    def test_invalid_export(self):
        self.rows[0].update(status="failed", metrics=None, invalid_metrics=True)
        self.assertEqual(self.score()["failures"]["reference"], 1)

    def test_distance_map(self):
        m = self.rows[0]["metrics"]
        original = m["atom_to_Fe_A"]
        for atoms in ({}, dict(original, C999=2), dict(original, C6=3),
                      dict(original, C2=7), dict(original, O1=float("nan"))):
            m["atom_to_Fe_A"] = atoms
            with self.assertRaises(ValueError):
                self.score()
        m.update(atom_to_Fe_A=original, closest_atom_to_Fe="C999")
        with self.assertRaises(ValueError):
            self.score()

    def test_nearest_tie(self):
        m = self.rows[1]["metrics"]
        m["atom_to_Fe_A"]["O1"] = m["C3_to_Fe_A"]
        self.assertEqual(self.score()["cases"][b.WT]["holds"][0][-1], "ambiguous")

    def test_geometry(self):
        m = self.rows[1]["metrics"]
        m["fe_sg_A"] += 2
        self.assertIsNone(self.score()["median_case_speedup"])
        m["fe_sg_A"] = 3.246
        result = self.score()
        self.assertEqual(result["cases"][b.WT]["geometry_alerts"], [[101, ["fe_sg_A"]]])
        self.assertTrue(result["review_required"])

    def test_all_clashes(self):
        for row in self.rows:
            row["metrics"]["clashes_lt2A"] = 1
        self.assertIsNone(self.score()["median_case_speedup"])

    def test_launch_and_timeout(self):
        import tempfile
        import run_pairs
        from unittest.mock import patch
        import subprocess
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for k in [*self.data, *b.ARMS, "adapter"]:
                (root / (k + ".json" if k in self.data else k)).write_text(k, encoding="utf-8")
            for error, status in ((PermissionError(), "launch_failed"),
                                  (subprocess.TimeoutExpired("x", 1), "timed_out")):
                out = root / status
                with patch("run_pairs.subprocess.run", side_effect=error), self.assertRaises(RuntimeError):
                    run_pairs.run(root, root/"adapter", out, 1)
                rows = json.loads((out/"attempts.json").read_text(encoding="utf-8"))
                self.assertEqual(rows[0]["status"], status)
                self.assertIsNone(rows[1]["status"])
                with self.assertRaises(ValueError):
                    b.score(rows, self.data)
