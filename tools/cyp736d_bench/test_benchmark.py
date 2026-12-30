"""Synthetic paired receipts exercise the scorer without inference."""
import hashlib
import json
import unittest
from unittest.mock import patch
import archive_check as ac
from pathlib import Path

import benchmark as b


IDENTITY = dict(protein_chain="A", heme_chain="B", ligand_chain="L", ligand_comp="LIG")


def fake_check(adapter_hash):
    return dict(panel=b.DIGEST, adapter_sha256=adapter_hash, cases={
        k: dict(identity=IDENTITY, coordinate_sha256=b.fingerprint([k]), model_sha256=b.fingerprint(k), mapping_sha256="c"*64,
                metrics_sha256="d"*64) for k in b.panel()})


def manifest(root, case, data):
    import run_pairs
    (root / "fixture").write_bytes(b"synthetic")
    item = dict(path="fixture", sha256=run_pairs.digest(root / "fixture"))
    return dict(case=case, expected_cip=data[case]["expected_cip"],
                assets={k:item for k in run_pairs.ASSETS}, identity=IDENTITY)


def synthetic_model():
    xy = {"O1": (0, 0), "C2": (1, 0), "C3": (1, 1), "C4": (0, 2),
          "C10": (-1, 2), "C9": (-1, 1), "C5": (-2, 3), "C6": (-3, 3),
          "C7": (-3, 2), "C8": (-2, 1), "O4": (0, 3), "O5": (-2, 4),
          "O7": (-4, 2), "C1p": (2, 0), "C2p": (3, 0), "C3p": (4, -1),
          "C4p": (4, -2), "C5p": (3, -2), "C6p": (2, -1), "O4p": (5, -2)}
    edges = ("O1-C2 C2-C3 C3-C4 C4-C10 C10-C9 C9-O1 C10-C5 C5-C6 C6-C7 "
             "C7-C8 C8-C9 C2-C1p C1p-C2p C2p-C3p C3p-C4p C4p-C5p C5p-C6p "
             "C6p-C1p C4-O4 C5-O5 C7-O7 C4p-O4p")
    idx = {k: str(i+1) for i, k in enumerate(xy)}
    identity = dict(protein_chain="A", heme_chain="B", ligand_chain="L", ligand_comp="LIG")
    mapping = dict(identity=identity, ligand=idx, fe="21", sg="22",
                   bonds=[[idx[k] for k in e.split("-")] for e in edges.split()])
    fields = "id label_asym_id label_comp_id label_seq_id type_symbol label_atom_id Cartn_x Cartn_y Cartn_z"
    lines = ["data_fixture", "loop_", *["_atom_site."+k for k in fields.split()]]
    lines += [f"{idx[k]} L LIG . {k[0]} {k} {x} {y} {-0.4 if k == 'C2' else 0}" for k, (x, y) in xy.items()]
    lines += ["21 B HEM . Fe FE 1 1 4", "22 A CYS 464 S SG 1 1 7",
              "23 A CYS 464 C CA 3 1 7", "24 B HEM . C CHA 2 1 4",
              "25 B HEM . N NA 3 1 4", "26 B HEM . N NB 1 3 4",
              "27 B HEM . N NC -1 1 4", "28 B HEM . N ND 1 -1 4"]
    return lines, mapping, identity, idx


class Audit(unittest.TestCase):
    def setUp(self):
        self.data = b.panel()
        self.rows = list(b.plan(self.data))
        self.checked = fake_check("a"*64)
        self.checked.update(protocol=b.protocol(self.data), timeout_s=100, builds={k: hashlib.sha256(k.encode()).hexdigest()
                                                    for k in b.ARMS},
                            live={k: dict(identity=IDENTITY, input_sha256=hashlib.sha256(k.encode()).hexdigest())
                                  for k in self.data})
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

            row.update(preflight_sha256=b.fingerprint(self.checked), timeout_s=100,
                       model_sha256=b.fingerprint([row["case"], row["seed"], row["arm"]]),
                       mapping_sha256="d"*64)
            for key in ("case", "seed", "arm", "input_sha256", "build_sha256",
                        "adapter_sha256", "model_sha256", "mapping_sha256"):
                m[key] = row[key]
        self.clock()

    def clock(self):
        for i, row in enumerate(self.rows):
            start = i*101*10**9
            ns = round(row["elapsed_s"]*1e9)
            row.update(start_ns=start, end_ns=start+ns, elapsed_s=ns/1e9)

    def score(self):
        return b.score(self.rows, self.data, self.checked)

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
    @patch("archive_check.verify", side_effect=lambda root, adapter: fake_check(hashlib.sha256(adapter.read_bytes()).hexdigest()))
    def test_cpu_runner(self, check):
        import tempfile
        import run_pairs
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for row in self.rows:
                (root / (row["case"] + ".json")).write_text(
                    json.dumps(dict(row["metrics"], **manifest(root,row["case"],self.data))), encoding="utf-8")
            for arm in b.ARMS:
                (root / arm).write_text(arm, encoding="utf-8")
                (root / arm).chmod(0o700)
            adapter = root / "adapter"
            adapter.write_text("""#!/usr/bin/env python3
import hashlib, json, sys
from pathlib import Path
exe, src, seed, out = map(Path, sys.argv[1:])
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
model = out / "model.cif"
mapping = out / "mapping.json"
model.write_text(str(out), encoding="utf-8")
mapping.write_text("{}", encoding="utf-8")
m = json.loads(src.read_text(encoding="utf-8"))
m.update(arm=exe.name, case=src.stem, seed=int(str(seed)), model_sha256=digest(model),
         input_sha256=digest(src), build_sha256=digest(exe), mapping_sha256=digest(mapping),
         adapter_sha256=digest(Path(sys.argv[0])))
(out/"metrics.json").write_text(json.dumps(m), encoding="utf-8")
""", encoding="utf-8")
            adapter.chmod(0o700)
            out = root / "out"
            def stub(folder, case, row, identity):
                return dict(digest=row["model_sha256"], clashes={"protein": 0, "heme": 0},
                            heme={k: (i, 0, 0) for i, k in enumerate(sorted(b.ATOMS))},
                            local={k: (i, 0, 0) for i, k in enumerate(sorted(b.ATOMS))})
            pin = run_pairs.run(root, adapter, out, 10, root, preflight_only=True)["preflight_sha256"]
            with patch("run_pairs.validate_model", side_effect=stub):
                report = run_pairs.run(root, adapter, out, 10, root, expected_pin=pin)
                (out / "0" / "metrics.json").write_text("{}", encoding="utf-8")
                with self.assertRaises(ValueError):
                    run_pairs.replay(out / "attempts.json", self.data, pin)
            with patch("run_pairs.validate_model", return_value={"digest": "f"*64}):
                with self.assertRaisesRegex(ValueError, "coordinate reuse"):
                    run_pairs.run(root, adapter, root/"repeat", 10, root, expected_pin=pin)
            stopped = b.read_json(root/"repeat"/"attempts.json")
            self.assertEqual(stopped[2]["status"], "coordinate_reuse")
            self.assertIsNone(stopped[3]["status"])
            self.assertTrue(report["all_pairs_same_class"])
            rows = json.loads((out / "attempts.json").read_text(encoding="utf-8"))
            self.assertEqual(len(rows), 64)
            with self.assertRaises(FileExistsError):
                run_pairs.run(root, adapter, out, 10, root, expected_pin=pin)

    def test_table(self):
        doc = Path(__file__).with_name("README.md").read_text(encoding="utf-8")
        for v in b.baseline(self.data)["cases"].values():
            self.assertIn(f"| {v[2]} | {v[3]:.3f} | {v[4]:.3f} |", doc)

    def test_order_neutral_and_reciprocal(self):
        for penalty in (1.1, 1.2, 1.5, 2):
            for i, row in enumerate(self.rows):
                row["elapsed_s"] = 1 if i % 2 else penalty
            self.clock()
            report = self.score()
            self.assertAlmostEqual(report["median_case_speedup"], 1)
            order = report["cases"][b.WT]["speedup_by_first_arm"]
            self.assertAlmostEqual(order["reference"], penalty)
            self.assertAlmostEqual(order["candidate"], 1/penalty)
        for i, row in enumerate(self.rows):
            row["elapsed_s"] = i+1
        self.clock()
        forward = self.score()["median_case_speedup"]
        for row in self.rows:
            row["elapsed_s"] = 1 / row["elapsed_s"]
        self.clock()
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
                b.score([dict(self.rows[0], **{key: value}), *self.rows[1:]], self.data, self.checked)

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

    @patch("archive_check.verify", side_effect=lambda root, adapter: fake_check(hashlib.sha256(adapter.read_bytes()).hexdigest()))
    def test_launch_and_timeout(self, check):
        import tempfile
        import run_pairs
        from unittest.mock import patch
        import subprocess
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for k in [*self.data, *b.ARMS, "adapter"]:
                (root / (k + ".json" if k in self.data else k)).write_text(json.dumps(manifest(root,k,self.data) if k in self.data else k), encoding="utf-8")
            for f in ("adapter", *b.ARMS):
                (root / f).chmod(0o700)
            pin = run_pairs.run(root, root/"adapter", root/"unused", 1, root,
                                preflight_only=True)["preflight_sha256"]
            for error, status in ((KeyboardInterrupt(), "interrupted"),
                                  (PermissionError(), "launch_failed"),
                                  (subprocess.TimeoutExpired("x", 1), "timed_out")):
                out = root / status
                with patch("run_pairs.subprocess.run", side_effect=error), self.assertRaises(KeyboardInterrupt if status == "interrupted" else RuntimeError):
                    run_pairs.run(root, root/"adapter", out, 1, root, expected_pin=pin)
                rows = json.loads((out/"attempts.json").read_text(encoding="utf-8"))
                self.assertEqual(rows[0]["status"], status)
                self.assertIsNone(rows[1]["status"])
                with self.assertRaises(ValueError):
                    b.score(rows, self.data, b.read_json(out/"preflight.json"))

    def test_archive_required(self):
        import tempfile
        import run_pairs
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for k in [*self.data, *b.ARMS, "adapter"]:
                (root / (k + ".json" if k in self.data else k)).write_text(json.dumps(manifest(root,k,self.data) if k in self.data else k), encoding="utf-8")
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
        self.clock()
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
        lines, mapping, identity, idx = synthetic_model()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "model.cif"
            path.write_text("\n".join(lines), encoding="utf-8")
            atoms = ac.atom_rows(path)
            d, sg = ac.coordinate_metrics(atoms, mapping, self.data[b.WT])
            self.assertEqual((min(d, key=d.get), d["C3"], sg), ("C3", 4, 3))
            for before, after in [("CYS 464", "CYS 100"), ("A CYS", "Z CYS"),
                                  ("L LIG", "L XXX"), ("-0.4", "0"), ("-0.4", "0.4")]:
                with self.subTest(change=after), self.assertRaises(ValueError):
                    path.write_text("\n".join(lines).replace(before, after), encoding="utf-8")
                    ac.coordinate_metrics(ac.atom_rows(path), mapping, self.data[b.WT])
            path.write_text("\n".join(lines), encoding="utf-8")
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
            import run_pairs
            row = dict(metrics=m, model_sha256=sha,
                       mapping_sha256=run_pairs.digest(folder/"mapping.json"))
            run_pairs.validate_model(folder, case, row, identity)
            with self.assertRaises(ValueError):
                run_pairs.validate_model(folder, case, row, dict(identity, protein_chain="Z"))
            with self.assertRaises(ValueError):
                run_pairs.validate_model(folder, case, dict(row, model_sha256="0"*64), identity)
            with patch("benchmark.panel", return_value={b.WT: case}):
                self.assertIn(b.WT, ac.verify(Path(tmp), adapter)["cases"])
                model.write_bytes(model.read_bytes()+b"\n")
                with self.assertRaises(ValueError):
                    ac.verify(Path(tmp), adapter)
            idx["C2"], idx["C3"] = idx["C3"], idx["C2"]
            with self.assertRaises(ValueError):
                ac.coordinate_metrics(atoms, mapping, self.data[b.WT])
            path.write_text("\n".join(lines + [lines[-1]]), encoding="utf-8")
            with self.assertRaises(ValueError):
                ac.atom_rows(path)

    def test_provenance_conflicts(self):
        for field, bad in (("seed", 999), ("arm", "candidate"), ("case", "WRONG"),
                           ("build_sha256", "b"*64), ("input_sha256", "b"*64),
                           ("adapter_sha256", "b"*64), ("model_sha256", "b"*64),
                           ("mapping_sha256", "b"*64)):
            with self.subTest(field=field), self.assertRaises(ValueError):
                rows = [dict(self.rows[0], metrics=dict(self.rows[0]["metrics"], **{field: bad})),
                        *self.rows[1:]]
                b.score(rows, self.data, self.checked)

    def test_preflight_changes(self):
        with self.assertRaises(ValueError):
            b.score(self.rows, self.data, dict(self.checked, panel="0"*64))
        self.checked["cases"][b.WT]["metrics_sha256"] = "f"*64
        with self.assertRaises(ValueError):
            self.score()

    def test_clock_rejections(self):
        for changes in (dict(start_ns=0, end_ns=10**9), dict(timeout_s=0.01),
                        dict(timeout_s=101), dict(end_ns=0), dict(elapsed_s=0.1),
                        dict(status="timed_out", metrics=None, returncode=None)):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                rows = self.rows.copy()
                rows[1] = dict(rows[1], **changes)
                b.score(rows, self.data, self.checked)

    def test_reuse_boundaries(self):
        def reuse(index, sha):
            self.rows[index]["model_sha256"] = sha
            self.rows[index]["metrics"]["model_sha256"] = sha
        sha = self.rows[0]["model_sha256"]
        reuse(1, sha)
        self.assertEqual(self.score()["cases"][b.WT]["paired_identity_seeds"], [101])
        reuse(2, sha)
        with self.assertRaises(ValueError):
            self.score()
        reuse(2, self.checked["cases"][b.WT]["model_sha256"])
        with self.assertRaises(ValueError):
            self.score()

    def test_subthreshold_signed_shift(self):
        for row in self.rows:
            if row["arm"] == "candidate":
                row["metrics"]["fe_sg_A"] += 0.15
        result = self.score()
        self.assertTrue(result["review_required"])
        self.assertIsNone(result["median_case_speedup"])
        self.assertEqual(result["timing_only_speedup"], 2)
        for case in result["cases"].values():
            self.assertEqual(case["systematic_A"], {"fe_sg_A": 0.15})
            self.assertFalse(case["geometry_alerts"])

    def test_peripheral_atom(self):
        self.rows[1]["metrics"]["atom_to_Fe_A"]["C10"] += 20
        result = self.score()
        self.assertEqual(result["cases"][b.WT]["geometry_alerts"], [[101, ["C10_to_Fe_A"]]])
        self.assertTrue(result["review_required"])

    def test_c2_handedness(self):
        ids = {k: k for k in ("C2", "O1", "C1p", "C3")}
        points = {"C2": (0, 0, 0), "O1": (1, 0, 0), "C1p": (0, 1, 0)}
        for z, label in ((1, "S"), (-1, "R")):
            points["C3"] = (0, 0, z)
            self.assertEqual(ac.c2_configuration({k: (None, None, None, v)
                                                   for k, v in points.items()}, ids), label)
