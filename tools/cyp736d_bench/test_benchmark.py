"""Synthetic paired receipts exercise the scorer without inference."""
import hashlib
import json
import unittest
from unittest.mock import patch
import archive_check as ac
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
    @patch("archive_check.verify", side_effect=lambda root, adapter: {
        "adapter_sha256": hashlib.sha256(adapter.read_bytes()).hexdigest()})
    def test_cpu_runner(self, check):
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
            report = run_pairs.run(root, adapter, out, 10, root)
            self.assertTrue(report["all_pairs_same_class"])
            rows = json.loads((out / "attempts.json").read_text(encoding="utf-8"))
            self.assertEqual(len(rows), 64)
            with self.assertRaises(FileExistsError):
                run_pairs.run(root, adapter, out, 10, root)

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

    @patch("archive_check.verify", side_effect=lambda root, adapter: {
        "adapter_sha256": hashlib.sha256(adapter.read_bytes()).hexdigest()})
    def test_launch_and_timeout(self, check):
        import tempfile
        import run_pairs
        from unittest.mock import patch
        import subprocess
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for k in [*self.data, *b.ARMS, "adapter"]:
                (root / (k + ".json" if k in self.data else k)).write_text(k, encoding="utf-8")
            for error, status in ((KeyboardInterrupt(), "interrupted"),
                                  (PermissionError(), "launch_failed"),
                                  (subprocess.TimeoutExpired("x", 1), "timed_out")):
                out = root / status
                with patch("run_pairs.subprocess.run", side_effect=error), self.assertRaises(KeyboardInterrupt if status == "interrupted" else RuntimeError):
                    run_pairs.run(root, root/"adapter", out, 1, root)
                rows = json.loads((out/"attempts.json").read_text(encoding="utf-8"))
                self.assertEqual(rows[0]["status"], status)
                self.assertIsNone(rows[1]["status"])
                with self.assertRaises(ValueError):
                    b.score(rows, self.data)

    def test_archive_required(self):
        import tempfile
        import run_pairs
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for k in [*self.data, *b.ARMS, "adapter"]:
                (root / (k + ".json" if k in self.data else k)).write_text(k, encoding="utf-8")
            with patch("run_pairs.subprocess.run") as launch, self.assertRaises(FileNotFoundError):
                run_pairs.run(root, root/"adapter", root/"out", 1, root/"absent")
            launch.assert_not_called()

    def test_summary_crosscheck(self):
        detail = b.read_json(b.SOURCE.with_name("bcifs_wt_geometry_qc.json"))
        fields = detail["naringenin_analysis"]["reactive_atom_distances"]
        observed = {k.split()[0].replace("'", "p"): v["dist_to_Fe_A"] for k, v in fields.items()}
        pose = self.data[b.WT]["pose"]
        diff = {k: round(1000*(v-pose[k+"_to_Fe_A"])) for k, v in observed.items()
                if k+"_to_Fe_A" in pose}
        self.assertEqual(diff, {"C2": -1, "C3": 0, "C1p": 0, "O4p": 0, "O7": 0})
        self.assertEqual(detail["heme_qc"]["fe_sg_dist"], self.data[b.WT]["fe_sg_A"])

    def test_archive_summary_fields(self):
        for row in self.rows[::8]:
            case = self.data[row["case"]]
            m = row["metrics"]
            for k in ("C1p", "O4p", "O7"):
                m["atom_to_Fe_A"][k] = case["pose"][k+"_to_Fe_A"]
            distances = m["atom_to_Fe_A"].copy()
            ac.verify_case(case, m, distances, m["fe_sg_A"])
            distances["C10"] += 0.01
            with self.assertRaises(ValueError):
                ac.verify_case(case, m, distances, m["fe_sg_A"])

    def test_sensitivity(self):
        self.rows[0]["elapsed_s"] = 8
        self.rows[0]["metrics"]["clashes_lt2A"] = 1
        result = self.score()
        wt = result["cases"][b.WT]
        self.assertEqual(wt["qc_eligible_speedup"], 2)
        self.assertEqual(wt["eligible"], 3)
        self.assertAlmostEqual(wt["timing_sensitivity"]["range"][1], 8)
        self.assertEqual(wt["timing_sensitivity"]["leave_one_out"], [2, 2])
        self.assertEqual(len(result["cases"]["gecyp93c2_hem_2s_nar"]["near_ties"]), 8)

    def test_duplicate_keys(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bad.json"
            path.write_text('{"C2":4,"C2":5}', encoding="utf-8")
            with self.assertRaises(ValueError):
                b.read_json(path)

    def test_mapped_coordinates(self):
        import tempfile
        # Topology fixture in arbitrary planar coordinates, never a model prediction.
        xy = {"O1": (0, 0), "C2": (1, 0), "C3": (1, 1), "C4": (0, 2),
              "C10": (-1, 2), "C9": (-1, 1), "C5": (-2, 3), "C6": (-3, 3),
              "C7": (-3, 2), "C8": (-2, 1), "O4": (0, 3), "O5": (-2, 4),
              "O7": (-4, 2), "C1p": (2, 0), "C2p": (3, 0), "C3p": (4, -1),
              "C4p": (4, -2), "C5p": (3, -2), "C6p": (2, -1), "O4p": (5, -2)}
        edges = ("O1-C2 C2-C3 C3-C4 C4-C10 C10-C9 C9-O1 C10-C5 C5-C6 C6-C7 "
                 "C7-C8 C8-C9 C2-C1p C1p-C2p C2p-C3p C3p-C4p C4p-C5p C5p-C6p "
                 "C6p-C1p C4-O4 C5-O5 C7-O7 C4p-O4p")
        idx = {k: str(i+1) for i, k in enumerate(xy)}
        mapping = dict(ligand=idx, fe="21", sg="22",
                       bonds=[[idx[k] for k in e.split("-")] for e in edges.split()])
        fields = "id label_asym_id label_comp_id label_seq_id type_symbol label_atom_id Cartn_x Cartn_y Cartn_z"
        lines = ["data_fixture", "loop_", *["_atom_site."+k for k in fields.split()]]
        lines += [f"{idx[k]} L LIG . {k[0]} {k} {x} {y} 0" for k, (x, y) in xy.items()]
        lines += ["21 B HEM . Fe FE 1 1 4", "22 A CYS 464 S SG 1 1 7"]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "model.cif"
            path.write_text("\n".join(lines), encoding="utf-8")
            atoms = ac.atom_rows(path)
            d, sg = ac.coordinate_metrics(atoms, mapping)
            self.assertEqual((min(d, key=d.get), d["C3"], sg), ("C3", 4, 3))
            # Exercise the positive archive path against a synthetic reference only.
            adapter = Path(tmp) / "adapter"
            adapter.write_bytes(b"fixture")
            folder = Path(tmp) / b.WT
            folder.mkdir()
            model = folder / "model.cif"
            model.write_bytes(path.read_bytes())
            sha = hashlib.sha256(model.read_bytes()).hexdigest()
            mapping.update(prediction_id="synthetic", model_sha256=sha)
            (folder/"mapping.json").write_text(json.dumps(mapping), encoding="utf-8")
            m = dict(self.rows[0]["metrics"], atom_to_Fe_A=d, model_sha256=sha,
                     adapter_sha256=hashlib.sha256(adapter.read_bytes()).hexdigest(),
                     C2_to_Fe_A=d["C2"], C3_to_Fe_A=d["C3"], fe_sg_A=sg)
            (folder/"metrics.json").write_text(json.dumps(m), encoding="utf-8")
            pose = {a+"_to_Fe_A": d[a] for a in ("C2", "C3", "C1p", "O4p", "O7")}
            pose.update(closest_dist_A=4, closest_atom_to_Fe="C3", cip_3D="S", clashes_lt2A=0)
            case = dict(self.data[b.WT], prediction_id="synthetic", pose=pose, fe_sg_A=sg)
            with patch("benchmark.panel", return_value={b.WT: case}):
                self.assertIn(b.WT, ac.verify(Path(tmp), adapter)["cases"])
                model.write_bytes(model.read_bytes()+b"\n")
                with self.assertRaises(ValueError):
                    ac.verify(Path(tmp), adapter)
            idx["C2"], idx["C3"] = idx["C3"], idx["C2"]
            with self.assertRaises(ValueError):
                ac.coordinate_metrics(atoms, mapping)
            path.write_text("\n".join(lines + [lines[-1]]), encoding="utf-8")
            with self.assertRaises(ValueError):
                ac.atom_rows(path)
