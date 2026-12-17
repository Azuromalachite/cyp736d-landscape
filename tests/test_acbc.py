"""Offline regression, README reconciliation, and planted-defect tests for ACBC."""
from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

REPO_ROOT = Path(__file__).resolve().parents[1]
ACBC_DIR = REPO_ROOT / "ACBC"
if str(ACBC_DIR) not in sys.path:
    sys.path.insert(0, str(ACBC_DIR))

import audit_atlas as aa  # noqa: E402


class TestAcbcAtlasOffline(unittest.TestCase):
    def test_variation_excludes_8e83_and_matches_readme(self):
        rows = aa.atlas()
        within, between = aa.variation(rows)
        self.assertTrue(all(r[1] != "8E83" for r in within))
        self.assertTrue(all(r[0] != "Q49BZ0" for r in between))

        vs = aa.variation_summary(within, between)
        wt = vs["within_entry"]["heme_tilt_vs_5ylw_deg"]
        wf = vs["within_entry"]["fe_shift_vs_5ylw_A"]
        bt = vs["between_entries"]["heme_tilt_vs_5ylw_deg"]
        bf = vs["between_entries"]["fe_shift_vs_5ylw_A"]

        self.assertEqual(wt["n_groups"], 120)
        self.assertAlmostEqual(wt["median"], 1.12, delta=0.0051)
        self.assertAlmostEqual(wt["max"], 7.13, delta=0.0051)
        self.assertAlmostEqual(wf["median"], 0.062, delta=0.00051)
        self.assertAlmostEqual(wf["max"], 0.350, delta=0.00051)

        self.assertEqual(bt["n_groups"], 27)
        self.assertAlmostEqual(bt["median"], 1.625, delta=0.0051)
        self.assertAlmostEqual(bt["max"], 13.49, delta=0.0051)
        self.assertAlmostEqual(bf["median"], 0.1565, delta=0.00051)
        self.assertAlmostEqual(bf["max"], 0.538, delta=0.00051)

    def test_sulfate_pairs_clean_negative_arm(self):
        rows = aa.atlas()
        sp = aa.sulfate_pairs(rows)
        ss = aa.sulfate_pair_summary(sp)

        prox_t = ss["proximal"]["heme_tilt_vs_5ylw_deg"]
        prox_f = ss["proximal"]["fe_shift_vs_5ylw_A"]
        prox_sg = ss["proximal"]["fe_sg_A"]
        self.assertEqual(prox_t["n_enzymes"], 11)
        self.assertAlmostEqual(prox_t["min"], -2.19, delta=0.0051)
        self.assertAlmostEqual(prox_t["max"], 2.335, delta=0.0051)
        self.assertAlmostEqual(prox_t["max_abs"], 2.335, delta=0.0051)
        self.assertAlmostEqual(prox_f["min"], -0.0785, delta=0.00051)
        self.assertAlmostEqual(prox_f["max"], 0.167, delta=0.00051)
        self.assertAlmostEqual(prox_sg["min"], -0.102, delta=0.00051)
        self.assertAlmostEqual(prox_sg["max"], 0.086, delta=0.00051)

        ap_t = ss["atlas_anchor_proxy"]["heme_tilt_vs_5ylw_deg"]
        ap_f = ss["atlas_anchor_proxy"]["fe_shift_vs_5ylw_A"]
        ap_sg = ss["atlas_anchor_proxy"]["fe_sg_A"]
        self.assertEqual(ap_t["n_enzymes"], 4)
        self.assertAlmostEqual(ap_t["min"], 0.167, delta=0.0051)
        self.assertAlmostEqual(ap_t["max"], 1.08, delta=0.0051)
        self.assertAlmostEqual(ap_f["min"], -0.061, delta=0.00051)
        self.assertAlmostEqual(ap_f["max"], 0.1415, delta=0.00051)
        self.assertAlmostEqual(ap_f["max_abs"], 0.1415, delta=0.00051)
        self.assertAlmostEqual(ap_sg["min"], -0.155, delta=0.00051)
        self.assertAlmostEqual(ap_sg["max"], 0.086, delta=0.00051)

    def test_representatives_tie_breaking_is_order_independent(self):
        rows = aa.atlas()
        baseline = [(r["cyp_uniprot"], r["pdb_id"], r["chain"]) for r in aa.representatives(rows)]
        shuffled = list(rows)
        random.Random(20261215).shuffle(shuffled)
        recomputed = [(r["cyp_uniprot"], r["pdb_id"], r["chain"]) for r in aa.representatives(shuffled)]
        self.assertEqual(baseline, recomputed)

    def test_cli_replay_and_readme_reconciliation(self):
        with tempfile.TemporaryDirectory(prefix="acbc_test_") as td:
            out_dir = Path(td)
            subprocess.run(
                [sys.executable, str(ACBC_DIR / "audit_atlas.py"), "--out-dir", str(out_dir)],
                check=True,
                capture_output=True,
                text=True,
                encoding="utf-8",
            )
            summary = json.loads((out_dir / "atlas_summary.json").read_text(encoding="utf-8"))
            self.assertEqual(summary["evidence_tier"], "E1")
            strata = summary["strata"]

            readme = (ACBC_DIR / "README.md").read_text(encoding="utf-8")
            # Reconcile ACBC-R07 background filter table against live atlas_summary.json
            filter_map = {
                "All": "all",
                "Resolution ≤2.0 Å": "resolution_le_2A",
                "Distal water": "distal_water",
                "Atlas Eukaryote": "atlas_eukaryote",
                "Atlas Eukaryote, ≤2.0 Å, distal water": "joint_eukaryote_le_2A_water",
                "Explicit Fe–Sγ link": "explicit_fe_sg_link",
            }
            seen = set()
            for line in readme.splitlines():
                if not line.startswith("|"):
                    continue
                parts = [p.strip() for p in line.strip("|").split("|")]
                if len(parts) == 4 and parts[0] in filter_map:
                    key = filter_map[parts[0]]
                    seen.add(key)
                    st = strata[key]
                    self.assertEqual(int(parts[1]), st["uniprot_enzymes"], f"R07 n_enzymes drift on {key}")
                    self.assertAlmostEqual(
                        float(parts[2].rstrip("°")),
                        st["enzyme_representative_ranges"]["heme_tilt_vs_5ylw_deg"]["max"],
                        delta=0.0051,
                        msg=f"R07 max tilt drift on {key}",
                    )
                    self.assertAlmostEqual(
                        float(parts[3].rstrip(" Å")),
                        st["enzyme_representative_ranges"]["fe_shift_vs_5ylw_A"]["max"],
                        delta=0.00051,
                        msg=f"R07 max Fe-shift drift on {key}",
                    )
            self.assertEqual(len(seen), 6)

            # Reconcile ACBC-R06 variation table & paired sulfate summary bounds (half-ULP numeric checks)
            import re
            vs = summary["variation_summary"]
            self.assertIn(f"| Within an entry and enzyme | {vs['within_entry']['heme_tilt_vs_5ylw_deg']['n_groups']} |", readme)
            self.assertIn(f"| Across entry medians within an enzyme | {vs['between_entries']['heme_tilt_vs_5ylw_deg']['n_groups']} |", readme)
            ss = summary["sulfate_pair_summary"]
            m_prox = re.search(r"11 proximal-sulfate paired enzymes:.*?max abs `([0-9.]+)°`.*?max abs `([0-9.]+) Å`", readme)
            self.assertIsNotNone(m_prox)
            self.assertAlmostEqual(float(m_prox.group(1)), ss["proximal"]["heme_tilt_vs_5ylw_deg"]["max_abs"], delta=0.0051)
            self.assertAlmostEqual(float(m_prox.group(2)), ss["proximal"]["fe_shift_vs_5ylw_A"]["max_abs"], delta=0.00051)
            m_ap = re.search(r"4 anchor-proxy paired enzymes.*?max abs `([0-9.]+)°`.*?max abs `([0-9.]+) Å`", readme)
            self.assertIsNotNone(m_ap)
            self.assertAlmostEqual(float(m_ap.group(1)), ss["atlas_anchor_proxy"]["heme_tilt_vs_5ylw_deg"]["max_abs"], delta=0.0051)
            self.assertAlmostEqual(float(m_ap.group(2)), ss["atlas_anchor_proxy"]["fe_shift_vs_5ylw_A"]["max_abs"], delta=0.00051)

    def test_planted_defects(self):
        # 1. Duplicate (pdb_id, chain) key in atlas must raise ValueError
        raw = aa.ATLAS.read_text(encoding="utf-8").splitlines()
        with tempfile.TemporaryDirectory(prefix="acbc_dup_") as td:
            dup_path = Path(td) / "dup.csv"
            dup_path.write_text("\n".join(raw + [raw[1]]) + "\n", encoding="utf-8", newline="\n")
            with self.assertRaises(ValueError):
                aa.atlas(dup_path)

        # 2. Coordinate manifest has 279 unique valid 64-hex SHA-256 digests and LF-only endings
        man_path = ACBC_DIR / "coordinate_manifest.tsv"
        self.assertNotIn(b"\r\n", man_path.read_bytes())
        lines = man_path.read_text(encoding="utf-8").splitlines()
        self.assertEqual(lines[0], "pdb\tsha256_cif_gz")
        self.assertEqual(len(lines), 280)
        seen_pdb = set()
        for ln in lines[1:]:
            pdb, sha = ln.split("\t")
            seen_pdb.add(pdb)
            self.assertEqual(len(sha), 64)
            int(sha, 16)
        self.assertEqual(len(seen_pdb), 279)

        # 3. Strict LF hygiene on all committed ACBC files
        for rel in (
            "README.md",
            "audit_atlas.py",
            "audit_coordinates.py",
            "audit_packing_background.py",
            "coordinate_manifest.tsv",
            "packing_background_511.tsv",
            "packing_background_summary.json",
        ):
            self.assertNotIn(b"\r\n", (ACBC_DIR / rel).read_bytes(), f"CRLF found in ACBC/{rel}")


@unittest.skipUnless(
    importlib.util.find_spec("numpy") is not None and importlib.util.find_spec("gemmi") is not None,
    "numpy and gemmi required for coordinate-geometry unit tests",
)
class TestAcbcCoordinatesSynthetic(unittest.TestCase):
    def test_kabsch_reflection_guard_and_angle(self):
        import numpy as np
        import audit_coordinates as ac

        with self.assertRaises(ValueError):
            ac.angle(np.zeros(3), np.array([1.0, 0.0, 0.0]))
        self.assertAlmostEqual(ac.angle(np.array([1.0, 0.0, 0.0]), np.array([-1.0, 0.0, 0.0]), unsigned=False), 180.0, places=9)
        self.assertAlmostEqual(ac.angle(np.array([1.0, 0.0, 0.0]), np.array([-1.0, 0.0, 0.0]), unsigned=True), 0.0, places=9)

        # Reflection input must still produce a proper rotation det(R) = +1
        pts_ref = {0: np.array([0.0, 0.0, 0.0]), 1: np.array([1.0, 0.0, 0.0]), 2: np.array([0.0, 2.0, 0.0]), 3: np.array([0.0, 0.0, 3.0])}
        pts_mir = {k: np.array([v[0], v[1], -v[2]]) for k, v in pts_ref.items()}
        rot, _, _ = ac.alignment((None, None, 0, None, None, pts_mir), (None, None, 0, None, None, pts_ref), [0, 1, 2, 3])
        self.assertAlmostEqual(float(np.linalg.det(rot)), 1.0, places=12)

        with self.assertRaises(ValueError):
            ac.alignment((None, None, 0, None, None, pts_ref), (None, None, 0, None, None, pts_ref), [0, 1])

    def test_packing_matches_explicit_symmetry_and_host_chain_exclusion(self):
        import gemmi
        import audit_coordinates as ac

        st = gemmi.Structure()
        st.cell = gemmi.UnitCell(20.0, 20.0, 20.0, 90.0, 90.0, 90.0)
        st.spacegroup_hm = "P 1"
        model = gemmi.Model("1")
        ch_a = gemmi.Chain("A")
        res_cys = gemmi.Residue()
        res_cys.name = "CYS"
        res_cys.seqid = gemmi.SeqId("10")
        res_cys.entity_type = gemmi.EntityType.Polymer
        a_sg = gemmi.Atom()
        a_sg.name = "SG"
        a_sg.element = gemmi.Element("S")
        a_sg.pos = gemmi.Position(1.0, 10.0, 10.0)
        res_cys.add_atom(a_sg)
        ch_a.add_residue(res_cys)

        # Partner residue near x=19.0 -> translated copy (1_455) at x=-1.0 is 2.0 A from x=1.0!
        res_gln = gemmi.Residue()
        res_gln.name = "GLN"
        res_gln.seqid = gemmi.SeqId("50")
        res_gln.entity_type = gemmi.EntityType.Polymer
        a_o = gemmi.Atom()
        a_o.name = "O"
        a_o.element = gemmi.Element("O")
        a_o.pos = gemmi.Position(19.0, 10.0, 10.0)
        res_gln.add_atom(a_o)
        ch_a.add_residue(res_gln)

        # Separate heterogen chain H for HEM to test source_chain == cys_chain fix
        ch_h = gemmi.Chain("H")
        res_hem = gemmi.Residue()
        res_hem.name = "HEM"
        res_hem.seqid = gemmi.SeqId("600")
        res_hem.entity_type = gemmi.EntityType.NonPolymer
        a_o1d = gemmi.Atom()
        a_o1d.name = "O1D"
        a_o1d.element = gemmi.Element("O")
        a_o1d.pos = gemmi.Position(1.5, 10.0, 10.0)  # 0.5 A from host chain A CYS10 SG (same ASU -> MUST be excluded!)
        res_hem.add_atom(a_o1d)
        ch_h.add_residue(res_hem)

        model.add_chain(ch_a)
        model.add_chain(ch_h)
        st.add_model(model)

        row = {"chain": "H", "cys_chain": "A"}
        frame = (res_hem, {"O1D": a_o1d}, 10, None, None, {})
        p_ns = ac.packing(st, row, frame, [])
        p_ex = ac.packing_explicit_symmetry(st, row, frame, [])
        self.assertEqual({r[:7] for r in p_ns}, {r[:7] for r in p_ex})
        # Same-ASU contact between H:HEM600 O1D and host chain A:CYS10 SG must NOT appear as asu_other_chain!
        self.assertTrue(all(r[5] == "symmetry_mate" for r in p_ns))
        self.assertTrue(any(r[0] == "loop" and r[3] == "A:GLN50" and r[6] == "1_455" for r in p_ns))
        self.assertTrue(any(r[0] == "propionate" and r[1] == "H:HEM600" and r[3] == "A:GLN50" and r[6] == "1_455" for r in p_ns))

    def test_ncs_operator_cleared_in_packing_and_matches_fast_oracle(self):
        import gemmi
        import audit_coordinates as ac
        import audit_packing_background as apb

        st = gemmi.Structure()
        st.cell = gemmi.UnitCell(40.0, 40.0, 40.0, 90.0, 90.0, 90.0)
        st.spacegroup_hm = "P 1"
        model = gemmi.Model("1")
        ch_a = gemmi.Chain("A")
        res_cys = gemmi.Residue()
        res_cys.name = "CYS"
        res_cys.seqid = gemmi.SeqId("10")
        res_cys.entity_type = gemmi.EntityType.Polymer
        a_sg = gemmi.Atom()
        a_sg.name = "SG"
        a_sg.element = gemmi.Element("S")
        a_sg.pos = gemmi.Position(10.0, 10.0, 10.0)
        res_cys.add_atom(a_sg)
        ch_a.add_residue(res_cys)

        res_arg = gemmi.Residue()
        res_arg.name = "ARG"
        res_arg.seqid = gemmi.SeqId("100")
        res_arg.entity_type = gemmi.EntityType.Polymer
        a_o = gemmi.Atom()
        a_o.name = "O"
        a_o.element = gemmi.Element("O")
        a_o.pos = gemmi.Position(20.0, 10.0, 10.0)  # 10 A away in ASU and >= 30 A across P1 cell
        res_arg.add_atom(a_o)
        ch_a.add_residue(res_arg)
        model.add_chain(ch_a)
        st.add_model(model)

        # Inject a non-crystallographic symmetry operator translating x by -8.5 A (so ARG100 O lands 1.5 A from CYS10 SG)
        ncs_op = gemmi.NcsOp()
        ncs_op.id = "1"
        ncs_op.given = False
        ncs_op.tr.vec.x = -8.5
        st.ncs.append(ncs_op)
        st.setup_cell_images()
        self.assertGreater(len(st.cell.images), 0)

        row = {"chain": "A", "cys_chain": "A"}
        res_hem = gemmi.Residue()
        res_hem.name = "HEM"
        res_hem.seqid = gemmi.SeqId("600")
        frame = (res_hem, {}, 10, None, None, {})

        # ac.packing() must strip NCS images without mutating caller's structure and report 0 false-positive contacts
        p_ns = ac.packing(st, row, frame, [])
        p_ex = ac.packing_explicit_symmetry(st, row, frame, [])
        p_fast = apb.packing_explicit_symmetry_fast(st, row, frame, [])
        self.assertEqual(p_ns, [])
        self.assertEqual(p_ex, [])
        self.assertEqual(p_fast, [])
        self.assertEqual(len(st.ncs), 1)

    def test_water_bridge_two_op_pbc_composition(self):
        import gemmi
        import audit_packing_background as apb

        st = gemmi.Structure()
        st.cell = gemmi.UnitCell(20.0, 20.0, 20.0, 90.0, 90.0, 90.0)
        st.spacegroup_hm = "P 1"
        model = gemmi.Model("1")
        ch_a = gemmi.Chain("A")

        # Source polar atom on Chain A at x=1.0
        res_src = gemmi.Residue()
        res_src.name = "PHE"
        res_src.seqid = gemmi.SeqId("10")
        res_src.entity_type = gemmi.EntityType.Polymer
        a_src = gemmi.Atom()
        a_src.name = "O"
        a_src.element = gemmi.Element("O")
        a_src.pos = gemmi.Position(1.0, 10.0, 10.0)
        res_src.add_atom(a_src)
        ch_a.add_residue(res_src)

        # Polymer partner on Chain A at x=17.0 -> its 1_455 image is at x=-3.0 (2.0 A from 1_455 water at x=-1.0!)
        res_part = gemmi.Residue()
        res_part.name = "GLY"
        res_part.seqid = gemmi.SeqId("50")
        res_part.entity_type = gemmi.EntityType.Polymer
        a_part = gemmi.Atom()
        a_part.name = "O"
        a_part.element = gemmi.Element("O")
        a_part.pos = gemmi.Position(17.0, 10.0, 10.0)
        res_part.add_atom(a_part)
        ch_a.add_residue(res_part)

        # ASU water at x=19.0 -> its 1_455 copy sits at x=-1.0 (2.0 A from source at x=1.0 AND 2.0 A from 1_455 partner at x=-3.0!)
        res_hoh = gemmi.Residue()
        res_hoh.name = "HOH"
        res_hoh.seqid = gemmi.SeqId("801")
        res_hoh.entity_type = gemmi.EntityType.Water
        a_hoh = gemmi.Atom()
        a_hoh.name = "O"
        a_hoh.element = gemmi.Element("O")
        a_hoh.pos = gemmi.Position(19.0, 10.0, 10.0)
        res_hoh.add_atom(a_hoh)
        ch_a.add_residue(res_hoh)

        # Same-ASU internal polymer atom at x=2.5 (1.5 A from source, 3.5 A from water copy -> must NOT be counted as external bridge!)
        res_self = gemmi.Residue()
        res_self.name = "ALA"
        res_self.seqid = gemmi.SeqId("11")
        res_self.entity_type = gemmi.EntityType.Polymer
        a_self = gemmi.Atom()
        a_self.name = "N"
        a_self.element = gemmi.Element("N")
        a_self.pos = gemmi.Position(2.0, 10.0, 10.0)
        res_self.add_atom(a_self)
        ch_a.add_residue(res_self)

        model.add_chain(ch_a)
        st.add_model(model)

        bridges = apb.find_polymer_water_bridges(st, "A", [("pre_loop(-15..-6)", -7, "A:PHE10", a_src)], cutoff_A=3.5)
        self.assertEqual(len(bridges), 1)
        self.assertEqual(bridges[0]["partner_res"], "A:GLY50")
        self.assertEqual(bridges[0]["w_sym"], "1_455")
        self.assertEqual(bridges[0]["partner_category"], "symmetry_mate")
        self.assertEqual(bridges[0]["partner_sym_in_src_frame"], "1_455")


if __name__ == "__main__":
    unittest.main()
