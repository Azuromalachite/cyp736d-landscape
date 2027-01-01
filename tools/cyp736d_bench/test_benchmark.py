"""Synthetic paired receipts exercise the scorer without inference."""
import hashlib
import json
import math
import unittest
from unittest.mock import patch
import archive_check as ac
import pose_checks as pc
from pathlib import Path

import benchmark as b


IDENTITY = dict(protein_chain="A", heme_chain="B", ligand_chain="L", ligand_comp="LIG")

RESIDUE_ATOMS = {
    "A": ("ALA", (("N", "N"), ("C", "CA"), ("C", "C"), ("O", "O"), ("C", "CB"))),
    "G": ("GLY", (("N", "N"), ("C", "CA"), ("C", "C"), ("O", "O"))),
    "S": ("SER", (("N", "N"), ("C", "CA"), ("C", "C"), ("O", "O"), ("C", "CB"), ("O", "OG"))),
    "C": ("CYS", (("N", "N"), ("C", "CA"), ("C", "C"), ("O", "O"), ("C", "CB"), ("S", "SG"))),
    "V": ("VAL", (("N", "N"), ("C", "CA"), ("C", "C"), ("O", "O"), ("C", "CB"), ("C", "CG1"), ("C", "CG2"))),
    "D": ("ASP", (("N", "N"), ("C", "CA"), ("C", "C"), ("O", "O"), ("C", "CB"), ("C", "CG"), ("O", "OD1"), ("O", "OD2"))),
    "L": ("LEU", (("N", "N"), ("C", "CA"), ("C", "C"), ("O", "O"), ("C", "CB"), ("C", "CG"), ("C", "CD1"), ("C", "CD2"))),
}


def synthetic_sequences(data=None):
    """Build deterministic 470-aa synthetic sequences honoring panel construct invariants."""
    wt = ["A"] * 470
    wt[321] = "D"
    wt[325] = "V"
    wt[390] = "L"
    wt[463] = "C"
    wt_seq = "".join(wt)
    def replace(seq, pos, aa):
        return seq[:pos - 1] + aa + seq[pos:]
    seqs = {
        b.WT: wt_seq,
        b.WT_2R: wt_seq,
        "bcifs_l391a_hem_2s_nar": replace(wt_seq, 391, "A"),
        "bcifs_v326a_hem_2s_nar": replace(wt_seq, 326, "A"),
        "bcifs_d322a_hem_2s_nar": replace(wt_seq, 322, "A"),
        b.MT: replace(replace("A" * 470, 1, "G"), 449, "C"),
        b.GE: replace(replace("A" * 470, 1, "S"), 450, "C"),
        b.SA: replace(replace("A" * 470, 1, "V"), 439, "C"),
    }
    return seqs if data is None else {k: seqs[k] for k in data}


def synthetic_hem_atoms(fe_xyz=(1.0, 1.0, 4.0)):
    """Return 43 HEM heavy atoms (1 Fe, 4 N, 34 C, 4 O) around fe_xyz."""
    fx, fy, fz = fe_xyz
    atoms = [
        ("Fe", "FE", (fx, fy, fz)),
        ("N", "NA", (fx + 2.0, fy, fz)),
        ("N", "NB", (fx, fy + 2.0, fz)),
        ("N", "NC", (fx - 2.0, fy, fz)),
        ("N", "ND", (fx, fy - 2.0, fz)),
    ]
    for k in range(34):
        ang = 2 * math.pi * k / 34
        r = 3.2 if k % 2 == 0 else 4.2
        atoms.append(("C", f"C{k+1}", (round(fx + r * math.cos(ang), 3),
                                       round(fy + r * math.sin(ang), 3), fz)))
    for k, name in enumerate(("O1A", "O2A", "O1D", "O2D")):
        ang = math.pi / 4 + k * math.pi / 2
        atoms.append(("O", name, (round(fx + 5.0 * math.cos(ang), 3),
                                  round(fy + 5.0 * math.sin(ang), 3), fz)))
    return atoms


def fake_check(adapter_hash):
    return dict(panel=b.DIGEST, adapter_sha256=adapter_hash, cases={
        k: dict(identity=IDENTITY, coordinate_sha256=b.fingerprint([k]), model_sha256=b.fingerprint(k), mapping_sha256="c"*64,
                metrics_sha256="d"*64) for k in b.panel()})


def manifest(root, case, data):
    import run_pairs
    seqs = synthetic_sequences(data)
    construct = b.WT if case == b.WT_2R else case
    common = {
        "weights": ("weights.bin", b"synthetic-weights"),
        "settings": ("settings.json", b'{"synthetic":true}'),
        "heme": ("heme.cif", b"synthetic-heme"),
        "templates": ("templates.json", b'{"disabled":true}'),
    }
    assets = {}
    for key, (fname, payload) in common.items():
        target = root / fname
        if not target.exists():
            target.write_bytes(payload)
        assets[key] = dict(path=fname, sha256=run_pairs.digest(target))
    cip = data[case]["expected_cip"]
    lig_name = f"ligand_{cip}.sdf"
    lig_file = root / lig_name
    if not lig_file.exists():
        lig_file.write_bytes(f"synthetic-naringenin-{cip}\n".encode("utf-8"))
    assets["ligand"] = dict(path=lig_name, sha256=run_pairs.digest(lig_file))
    seq_name = f"seq_{construct}.fa"
    seq_file = root / seq_name
    if not seq_file.exists():
        seq_file.write_bytes(f">{construct}\n{seqs[case]}\n".encode("utf-8"))
    assets["sequence"] = dict(path=seq_name, sha256=run_pairs.digest(seq_file))
    msa_name = f"msa_{construct}.a3m"
    msa_file = root / msa_name
    if not msa_file.exists():
        msa_file.write_bytes(f">{construct}\n{seqs[case]}\n".encode("utf-8"))
    assets["msa"] = dict(path=msa_name, sha256=run_pairs.digest(msa_file))
    return dict(case=case, expected_cip=cip, assets=assets, identity=IDENTITY)


def synthetic_model(sequence=None, axial_cys="CYS464"):
    """Chemically-spaced synthetic naringenin + 43-atom HEM + complete protein chain."""
    if sequence is None:
        sequence = synthetic_sequences()[b.WT]
    cys_pos = int(axial_cys[3:])
    xy = {
        "C3": (1.0, 1.0), "C2": (1.0, -0.4), "O1": (-0.212, -1.1),
        "C9": (-1.424, -0.4), "C10": (-1.424, 1.0), "C4": (-0.212, 1.7),
        "C8": (-2.636, -1.1), "C7": (-3.848, -0.4), "C6": (-3.848, 1.0),
        "C5": (-2.636, 1.7), "O4": (-0.212, 3.0), "O5": (-2.636, 3.05),
        "O7": (-5.017, -1.075), "C1p": (2.212, -1.1), "C2p": (3.424, -0.4),
        "C3p": (4.636, -1.1), "C4p": (4.636, -2.5), "C5p": (3.424, -3.2),
        "C6p": (2.212, -2.5), "O4p": (5.805, -3.175),
    }
    edges = ("O1-C2 C2-C3 C3-C4 C4-C10 C10-C9 C9-O1 C10-C5 C5-C6 C6-C7 "
             "C7-C8 C8-C9 C2-C1p C1p-C2p C2p-C3p C3p-C4p C4p-C5p C5p-C6p "
             "C6p-C1p C4-O4 C5-O5 C7-O7 C4p-O4p")
    idx = {k: str(i+1) for i, k in enumerate(xy)}
    identity = dict(protein_chain="A", heme_chain="B", ligand_chain="L", ligand_comp="LIG")
    fields = "id label_asym_id label_comp_id label_seq_id type_symbol label_atom_id Cartn_x Cartn_y Cartn_z"
    lines = ["data_fixture", "loop_", *["_atom_site."+k for k in fields.split()]]
    lines += [f"{idx[k]} L LIG . {k[0]} {k} {x} {y} {-0.4 if k == 'C2' else 0}" for k, (x, y) in xy.items()]
    next_id = len(xy) + 1
    fe_id = str(next_id)
    for elem, name, (hx, hy, hz) in synthetic_hem_atoms((1.0, 1.0, 4.0)):
        lines.append(f"{next_id} B HEM . {elem} {name} {hx} {hy} {hz}")
        next_id += 1
    sg_id = None
    for pos, aa in enumerate(sequence, 1):
        comp, atom_defs = RESIDUE_ATOMS[aa]
        if pos == cys_pos:
            coords = {
                "SG": (1.0, 1.0, 7.0), "CA": (3.0, 1.0, 7.0),
                "N": (3.0, 2.4, 8.0), "C": (4.4, 1.0, 8.0),
                "O": (5.6, 1.0, 8.0), "CB": (2.2, 1.0, 8.0),
            }
            for elem, name in atom_defs:
                if name == "SG":
                    sg_id = str(next_id)
                px, py, pz = coords[name]
                lines.append(f"{next_id} A {comp} {pos} {elem} {name} {px} {py} {pz}")
                next_id += 1
        else:
            base_z = 12.0 + pos * 0.5
            for a_i, (elem, name) in enumerate(atom_defs):
                lines.append(f"{next_id} A {comp} {pos} {elem} {name} {10.0 + a_i * 1.4:.1f} 10.0 {base_z:.1f}")
                next_id += 1
    mapping = dict(identity=identity, ligand=idx, fe=fe_id, sg=sg_id,
                   bonds=[[idx[k] for k in e.split("-")] for e in edges.split()])
    return lines, mapping, identity, idx


class Audit(unittest.TestCase):
    def setUp(self):
        self.data = b.panel()
        self.seqs = synthetic_sequences(self.data)
        self.rows = list(b.plan(self.data))
        self.checked = fake_check("a"*64)
        self.checked.update(
            protocol=b.protocol(self.data), timeout_s=100,
            builds={k: hashlib.sha256(k.encode()).hexdigest() for k in b.ARMS},
            live={k: dict(identity=IDENTITY, input_sha256=hashlib.sha256(k.encode()).hexdigest(),
                          sequence_sha256=hashlib.sha256(self.seqs[k].encode("ascii")).hexdigest())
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

    def test_ci_workflow_wiring(self):
        wf = (Path(__file__).resolve().parents[2]
              / ".github/workflows/offline-regression.yml").read_text(encoding="utf-8")
        self.assertGreaterEqual(wf.count("unittest discover -s tools/cyp736d_bench -v"), 2)
        self.assertGreaterEqual(wf.count("tools/cyp736d_bench/benchmark.py"), 2)
        self.assertGreaterEqual(wf.count("tools/cyp736d_bench/baseline.json"), 2)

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

    def test_max_fe_distance_bound(self):
        m = self.rows[1]["metrics"]
        m["atom_to_Fe_A"] = dict.fromkeys(sorted(b.ATOMS), 10.0)
        m["atom_to_Fe_A"]["C3"] = 8.0
        m["atom_to_Fe_A"]["C2"] = 8.5
        m.update(closest_atom_to_Fe="C3", C3_to_Fe_A=8.0, C2_to_Fe_A=8.5)
        self.assertEqual(b.decision(m, self.data[b.WT]), "C2/C3")
        m["atom_to_Fe_A"]["C3"] = 8.001
        m["C3_to_Fe_A"] = 8.001
        self.assertEqual(b.decision(m, self.data[b.WT]), "geometry_hold")
        res = self.score()
        self.assertEqual(res["cases"][b.WT]["eligible"], 3)
        self.assertTrue(res["review_required"])
        self.assertIsNone(res["median_case_speedup"])

    def test_distal_decision_flags(self):
        m = dict(self.rows[0]["metrics"], distal_hemisphere=False)
        self.assertEqual(b.decision(m, self.data[b.WT]), "geometry_hold")
        m = dict(self.rows[0]["metrics"], centroid_height_distal_A=-0.5)
        self.assertEqual(b.decision(m, self.data[b.WT]), "geometry_hold")
        with self.assertRaises(ValueError):
            b.decision(dict(self.rows[0]["metrics"], distal_hemisphere="yes"), self.data[b.WT])
        with self.assertRaises(ValueError):
            b.decision(dict(self.rows[0]["metrics"], centroid_height_distal_A=float("nan")), self.data[b.WT])

    def test_comparator_controls_ge_and_mt(self):
        for case_key, alias in ((b.GE, "ge"), (b.MT, "mt")):
            with self.subTest(case=case_key):
                fresh = Audit()
                fresh.setUp()
                for row in fresh.rows:
                    if row["case"] == case_key:
                        m = row["metrics"]
                        m.update(closest_atom_to_Fe="C6")
                        m["atom_to_Fe_A"]["C6"] = 3.8
                result = fresh.score()
                self.assertTrue(result["all_pairs_same_class"])
                self.assertFalse(result["controls_preserved"])
                self.assertTrue(result["review_required"])
                self.assertIsNone(result["median_case_speedup"])
                self.assertEqual(result["controls"]["reference"]["101"][alias], "C6")
                self.assertFalse(result["controls"]["reference"]["101"]["preserved"])

    def test_failure(self):
        self.rows[1].update(status="oom", metrics=None, returncode=42)
        self.assertIsNone(self.score()["median_case_speedup"])
        self.assertEqual(self.score()["failures"]["candidate"], 1)
        self.assertFalse(self.score()["all_pairs_same_class"])

    def test_nonfinite(self):
        self.rows[0]["metrics"]["fe_sg_A"] = float("nan")
        with self.assertRaises(ValueError):
            self.score()

    def test_nonstandard_json_constants_rejected(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            for token in ("NaN", "Infinity", "-Infinity"):
                path = Path(tmp) / f"{token}.json"
                path.write_text(f'{{"x": {token}}}', encoding="utf-8")
                with self.subTest(token=token), self.assertRaises(ValueError):
                    b.read_json(path)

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
            def stub(folder, case, row, identity, **kwargs):
                return dict(digest=row["model_sha256"], clashes={"protein": 0, "heme": 0},
                            distal=True,
                            heme={k: (i, 0, -4) for i, k in enumerate(sorted(b.ATOMS))},
                            local={k: (i, 0, -4) for i, k in enumerate(sorted(b.ATOMS))})
            pin = run_pairs.run(root, adapter, out, 10, root, preflight_only=True)["preflight_sha256"]
            with patch("run_pairs.validate_model", side_effect=stub):
                report = run_pairs.run(root, adapter, out, 10, root, expected_pin=pin)
                (out / "0" / "metrics.json").write_text("{}", encoding="utf-8")
                with self.assertRaises(ValueError):
                    run_pairs.replay(out / "attempts.json", self.data, pin)
            with patch("run_pairs.validate_model", return_value={"digest": "f"*64, "distal": True}):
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

    @patch("archive_check.verify", side_effect=lambda root, adapter: fake_check(hashlib.sha256(adapter.read_bytes()).hexdigest()))
    def test_fast_failing_adapter_positive_elapsed_s_and_malformed_mapping(self, check):
        import tempfile
        import run_pairs
        import subprocess
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for k in [*self.data, *b.ARMS, "adapter"]:
                (root / (k + ".json" if k in self.data else k)).write_text(
                    json.dumps(manifest(root, k, self.data) if k in self.data else k), encoding="utf-8")
            for f in ("adapter", *b.ARMS):
                (root / f).chmod(0o700)
            pin = run_pairs.run(root, root/"adapter", root/"unused", 10, root,
                                preflight_only=True)["preflight_sha256"]
            # Exercise malformed mapping.json (JSON array for mapping["ligand"]) and fast-fail timing.
            slot_metrics = {r["case"]: r["metrics"] for r in self.rows}
            def fake_run(cmd, **kwargs):
                exe, src, seed, out_dir = map(Path, cmd[1:])
                if out_dir.name == "0":
                    model = out_dir / "model.cif"
                    mapping = out_dir / "mapping.json"
                    model.write_text("data_x\n", encoding="utf-8")
                    mapping.write_text(json.dumps(dict(identity=IDENTITY, ligand=[])), encoding="utf-8")
                    m = dict(slot_metrics[src.stem], case=src.stem, seed=int(seed.name), arm=exe.name,
                             input_sha256=run_pairs.digest(src), build_sha256=run_pairs.digest(exe),
                             adapter_sha256=run_pairs.digest(Path(cmd[0])),
                             model_sha256=run_pairs.digest(model), mapping_sha256=run_pairs.digest(mapping))
                    (out_dir / "metrics.json").write_text(json.dumps(m), encoding="utf-8")
                    return subprocess.CompletedProcess(cmd, 0)
                return subprocess.CompletedProcess(cmd, 1)
            out = root / "fast_fail"
            with patch("run_pairs.subprocess.run", side_effect=fake_run):
                report = run_pairs.run(root, root/"adapter", out, 10, root, expected_pin=pin)
            rows = b.read_json(out / "attempts.json")
            self.assertEqual(rows[0]["status"], "failed")
            self.assertTrue(rows[0]["invalid_metrics"])
            self.assertTrue(all(r["status"] == "failed" for r in rows))
            self.assertTrue(all(r["end_ns"] > r["start_ns"] and r["elapsed_s"] > 0 for r in rows))
            self.assertEqual(report["failures"], {"reference": 32, "candidate": 32})

    def test_freeze_cross_case_invariants(self):
        import tempfile
        import run_pairs
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            paths = {}
            for k in self.data:
                p = root / (k + ".json")
                p.write_text(json.dumps(manifest(root, k, self.data)), encoding="utf-8")
                paths[k] = p
            # Baseline manifests pass all cross-case invariants.
            assets = run_pairs.freeze(paths, self.data)
            self.assertGreater(len(assets), 10)

            def mutate(case, asset_key, new_name, payload):
                alt_root = root / f"mut_{case}_{asset_key}_{new_name}"
                alt_root.mkdir()
                alt_paths = {}
                for k in self.data:
                    m = manifest(alt_root, k, self.data)
                    if k == case:
                        f = alt_root / new_name
                        f.write_bytes(payload)
                        m["assets"][asset_key] = dict(path=new_name, sha256=run_pairs.digest(f))
                    p = alt_root / (k + ".json")
                    p.write_text(json.dumps(m), encoding="utf-8")
                    alt_paths[k] = p
                return alt_paths

            # 1. Shared templates violated.
            with self.assertRaisesRegex(ValueError, "mismatched common settings"):
                run_pairs.freeze(mutate(b.WT, "templates", "alt_tpl.json", b'{"disabled":false}'), self.data)
            # 2. WT 2S and 2R must share sequence and MSA.
            with self.assertRaisesRegex(ValueError, "share sequence"):
                run_pairs.freeze(mutate(b.WT_2R, "sequence", "alt_seq.fa",
                                        f">alt\n{self.seqs[b.WT]}\n".encode("ascii")), self.data)
            with self.assertRaisesRegex(ValueError, "share MSA"):
                run_pairs.freeze(mutate(b.WT_2R, "msa", "alt_msa.a3m", b">alt\nAAA\n"), self.data)
            # 3. Dropped mutation (L391A given WT sequence) or wrong point mutant.
            with self.assertRaisesRegex(ValueError, "distinct sequences|mutant sequence"):
                run_pairs.freeze(mutate("bcifs_l391a_hem_2s_nar", "sequence", "wt_copy.fa",
                                        f">wt_copy\n{self.seqs[b.WT]}\n".encode("ascii")), self.data)
            bad_mut = self.seqs["bcifs_l391a_hem_2s_nar"]
            bad_mut = "G" + bad_mut[1:]
            with self.assertRaisesRegex(ValueError, "mutant sequence"):
                run_pairs.freeze(mutate("bcifs_l391a_hem_2s_nar", "sequence", "bad_l391a.fa",
                                        f">bad\n{bad_mut}\n".encode("ascii")), self.data)
            # 4. Distinct (2S) vs (2R) ligand assets and shared (2S) ligand asset.
            with self.assertRaisesRegex(ValueError, "ligand assets must differ"):
                run_pairs.freeze(mutate(b.WT_2R, "ligand", "ligand_S.sdf", b"synthetic-naringenin-S\n"), self.data)
            with self.assertRaisesRegex(ValueError, "same-stereochemistry"):
                run_pairs.freeze(mutate(b.GE, "ligand", "ligand_S_alt.sdf", b"different-2S\n"), self.data)
            # 5. Distinct non-WT constructs must not collide.
            with self.assertRaisesRegex(ValueError, "distinct sequences|axial Cys"):
                run_pairs.freeze(mutate(b.GE, "sequence", "dup_mt.fa",
                                        f">dup\n{self.seqs[b.MT]}\n".encode("ascii")), self.data)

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

    def test_cif_tokenizer_primes_quotes_case_and_occupancy(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "primes.cif"
            cif = "\n".join([
                "DATA_PRIMES",
                "LOOP_",
                "_ATOM_SITE.ID",
                "_atom_site.label_asym_id",
                "_atom_site.label_comp_id",
                "_atom_site.label_seq_id",
                "_atom_site.type_symbol",
                "_atom_site.label_atom_id",
                "_atom_site.CARTN_X",
                "_atom_site.CARTN_Y",
                "_atom_site.CARTN_Z",
                "_atom_site.occupancy",
                "1 L LIG . C C1' 1.0 2.0 3.0 1.00 # inline comment",
                '2 L LIG . O "O4\'" 2.0 2.0 3.0 1.0',
                "3 L 'MY LIG' . O 'O4'' 3.0 2.0 3.0 1",
                "DATA_NEXT",
            ])
            path.write_text(cif, encoding="utf-8")
            rows = ac.atom_rows(path)
            self.assertEqual(rows["1"][2], "C1'")
            self.assertEqual(rows["2"][2], "O4'")
            self.assertEqual(rows["3"][0][1], "MY LIG")
            self.assertEqual(rows["3"][2], "O4'")
            for bad_occ in ("0.50", "0.00", "1.20", ".", "?", "nan"):
                with self.subTest(occ=bad_occ), self.assertRaises(ValueError):
                    path.write_text(cif.replace("1.00", bad_occ), encoding="utf-8")
                    ac.atom_rows(path)
            with self.assertRaises(ValueError):
                ac.tokenize_cif_row("1 L 'unterminated 1.0")

    def test_malformed_mapping_raises_value_error(self):
        import tempfile
        lines, mapping, _, _ = synthetic_model()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "model.cif"
            path.write_text("\n".join(lines), encoding="utf-8")
            atoms = ac.atom_rows(path)
        for bad_map in ([], "not-a-dict", dict(mapping, ligand=[]),
                        dict(mapping, identity=[]), dict(mapping, bonds="not-a-list")):
            with self.subTest(bad=type(bad_map).__name__), self.assertRaises(ValueError):
                ac.coordinate_metrics(atoms, bad_map, self.data[b.WT])
        for bad_map in ([], dict(mapping, ligand=[]), dict(mapping, heme_n=[]),
                        dict(mapping, heme_n="NA")):
            with self.subTest(inspect_bad=str(bad_map)[:24]), self.assertRaises(ValueError):
                pc.inspect_model(atoms, bad_map, {"clashes_lt2A": 0})

    def test_ligand_nonbonded_collision_and_protein_heme_clash(self):
        import tempfile
        lines, mapping, _, idx = synthetic_model()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "model.cif"
            path.write_text("\n".join(lines), encoding="utf-8")
            atoms = ac.atom_rows(path)
            # Non-bonded collision: move O4 close to O5 (<= 1.9 A) while keeping C4-O4 in [1.0, 1.9] A.
            o4_id = idx["O4"]
            c4_xyz = atoms[idx["C4"]][3]
            o5_xyz = atoms[idx["O5"]][3]
            mid = tuple((a + b1) / 2 for a, b1 in zip(c4_xyz, o5_xyz))
            self.assertTrue(1.0 <= math.dist(mid, c4_xyz) <= 1.9)
            self.assertTrue(1.0 <= math.dist(mid, o5_xyz) <= 1.9)
            colliding = dict(atoms)
            colliding[o4_id] = (*atoms[o4_id][:3], mid)
            with self.assertRaisesRegex(ValueError, "3D covalent connectivity"):
                ac.coordinate_metrics(colliding, mapping, self.data[b.WT])
            # Sub-1.0 A ligand atom overlap.
            overlapping = dict(atoms)
            overlapping[o4_id] = (*atoms[o4_id][:3], (c4_xyz[0], c4_xyz[1] + 0.5, c4_xyz[2]))
            with self.assertRaisesRegex(ValueError, "overlap below bond range"):
                ac.coordinate_metrics(overlapping, mapping, self.data[b.WT])
            # Non-axial protein-heme clash (< 2.0 A) rejected.
            clashing = dict(atoms)
            prot_id = next(i for i, a in atoms.items() if a[0] == ("A", "ALA", "1") and a[2] == "CB")
            o1a_id = next(i for i, a in atoms.items() if a[0][0] == "B" and a[2] == "O1A")
            ox, oy, oz = atoms[o1a_id][3]
            clashing[prot_id] = (*atoms[prot_id][:3], (ox + 1.1, oy + 1.1, oz))  # ~1.56 A from O1A only
            with self.assertRaisesRegex(ValueError, "protein-heme heavy-atom clash"):
                ac.coordinate_metrics(clashing, mapping, self.data[b.WT])
            with self.assertRaisesRegex(ValueError, "protein-heme heavy-atom clash"):
                pc.inspect_model(clashing, mapping, {"clashes_lt2A": 0})
            # Explicit covalent link exempts that declared pair.
            linked = dict(mapping, covalent_links=[[prot_id, o1a_id]])
            ac.coordinate_metrics(clashing, linked, self.data[b.WT])
            # Axial Fe-SG at 1.9 A (< 2.0 A, inside SG_RANGE) is excluded from protein-heme clashes.
            close_sg = dict(atoms)
            sg_id = mapping["sg"]
            close_sg[sg_id] = (*atoms[sg_id][:3], (1.0, 1.0, 5.9))
            _, sg_d = ac.coordinate_metrics(close_sg, mapping, self.data[b.WT])
            self.assertAlmostEqual(sg_d, 1.9)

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
                                  ("L LIG", "L XXX"),
                                  ("C2 1.0 -0.4 -0.4", "C2 1.0 -0.4 0"),
                                  ("C2 1.0 -0.4 -0.4", "C2 1.0 -0.4 0.4")]:
                with self.subTest(change=after), self.assertRaises(ValueError):
                    path.write_text("\n".join(lines).replace(before, after, 1), encoding="utf-8")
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
            run_pairs.validate_model(folder, case, row, identity,
                                     expected_sequence=self.seqs[b.WT])
            # Dropped L391A mutation (WT model checked against L391A sequence) is rejected.
            with self.assertRaisesRegex(ValueError, "protein sequence mismatch"):
                run_pairs.validate_model(folder, case, row, identity,
                                         expected_sequence=self.seqs["bcifs_l391a_hem_2s_nar"])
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
