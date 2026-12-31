"""Small offline RCA replay and failure controls."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("rca", ROOT / "tools/heme_rca.py")
rca = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rca)


class TestHeme(unittest.TestCase):
    def test_replay(self):
        r = rca.report()
        self.assertEqual(r, json.loads((ROOT / "docs/heme_rca.json").read_text(encoding="utf-8")))
        self.assertEqual(r["RCA01"]["conditional_lower_A"], 2.98375)
        self.assertEqual(r["RCA05"]["E1_best_per_uniprot_excluding_8E83"]["median"], 2.342)
        self.assertEqual(r["RCA05"]["M2_Boltz"]["median"], 3.035)
        self.assertEqual(r["RCA08"]["gate"], "HOLD")
        self.assertEqual(r["RCA04"]["archived_remeasurement"], "unavailable")
        self.assertEqual(r["RCA03"]["unknown_in_summary_by_field"]["use_potentials"], 11)

    def test_pins(self):
        with tempfile.TemporaryDirectory() as tmp:
            fake = Path(tmp) / "src/boltz/data"
            fake.mkdir(parents=True)
            (fake / "const.py").write_bytes(b"vdw_radii=[]")
            with self.assertRaisesRegex(ValueError, "source drift"):
                rca.source_check(Path(tmp))

    def test_membership(self):
        for fk in (False, True):
            for guidance in (False, True):
                self.assertEqual(rca.eligible(fk, guidance, 43, 1500), fk or guidance)
                for flag in ("padded", "connected", "same"):
                    self.assertFalse(rca.eligible(fk, guidance, 43, 1500, **{flag: True}))
                self.assertFalse(rca.eligible(fk, guidance, 1, 1500))

    def test_conflict(self):
        a, b = [rca.parse((ROOT / p).read_bytes()) for p in rca.FILES[:2]]
        b["ternary_panel"][0]["fe_sg_A"] += 0.01
        with self.assertRaisesRegex(ValueError, "overlap"):
            rca.models(a, b)

    def test_metadata(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for k in ("request", "response"):
                (root / f"id.{k}.json").write_bytes(b"{}")
            meta = dict(prediction_id="id", model="boltz-2.1", fk_steering=False,
                        request_sha256=rca.sha(b"{}"), response_sha256=rca.sha(b"{}"))
            (root / "id.metadata.json").write_text(json.dumps(meta), encoding="utf-8")
            records = {"id": ("test", {})}
            row = rca.receipts(root, records)["test"]
            self.assertIs(row["fk_steering"], False)
            self.assertEqual(row["physical_guidance_update"], "unknown")
            (root / "id.response.json").write_bytes(b"[]")
            with self.assertRaisesRegex(ValueError, "receipt mismatch"):
                rca.receipts(root, records)

    def test_archive(self):
        cif = """data_fixture
loop_
_atom_site.group_PDB
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.label_comp_id
_atom_site.label_atom_id
_atom_site.type_symbol
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
ATOM A 464 CYS SG S 1 2 3 1
HETATM B . HEM FE Fe 2 4 5 1
#
"""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "id.cif"
            def run(data):
                path.write_text(data, encoding="utf-8")
                return rca.archives(path.parent, {"id": ("WT", dict(cys="CYS464", fe_sg_A=3))})
            self.assertEqual(run(cif)["WT"]["measured_A"], 3)
            for bad in ("2 4 6 1", "2 4 5 0.5", "2 4 nan 1"):
                with self.assertRaises(ValueError):
                    run(cif.replace("2 4 5 1", bad))
            with self.assertRaises(ValueError):
                run(cif.replace("464", "463"))

    def test_sensitivity(self):
        self.assertFalse(rca.sensitivity(4.18, 4.27, 0.1))
        self.assertTrue(rca.sensitivity(5.06, 4.333, 0.2))
        self.assertFalse(rca.sensitivity(5.06, 4.333, 0.4))
        r = rca.report()["RCA06"]
        self.assertTrue(all(x > 0 for x in r["wt_axial_c2_minus_c3_A"].values()))
        self.assertEqual(sum(x["guaranteed_order"]["0.2"] for x in r["fixed_ligand"].values()), 6)

    def test_density(self):
        chains = rca.report()["RCA07"]
        self.assertEqual(chains["2VE3/A"]["role"], "holdout_sensitivity_chain")
        self.assertEqual(chains["2VE3/B"]["role"], "holdout_candidate")
        self.assertEqual(chains["8X3E/A"]["role"], "stress_only")

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            rca.parse('{"x":1,"x":2}')
        for v in (0, -1, "nan", "inf"):
            with self.assertRaises(ValueError):
                rca.distance(v)
