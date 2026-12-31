"""Offline stdlib unit, oracle, replay, and invariant tests for Phase V covariation & null pilot."""

from __future__ import annotations

import csv
import importlib.util
import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from cyp_landscape.provenance import verify_file_digests
from cyp_landscape.sequence import read_fasta

REPO_ROOT = Path(__file__).resolve().parents[1]
PILOT_SCRIPT = REPO_ROOT / "PHASE-V" / "audit_landmark_covariation_pilot.py"
COMMITTED_JSON = REPO_ROOT / "PHASE-V" / "ml_expanded" / "landmark_covariation_and_null_pilot.json"
COMMITTED_MI_TSV = REPO_ROOT / "NEXT-E" / "results" / "functional_group_cyp736_4site_mi.tsv"
COMMITTED_FASTA = REPO_ROOT / "PHASE-V" / "ml_expanded" / "expanded_combined.fasta"
COMMITTED_TREE = REPO_ROOT / "PHASE-V" / "ml_expanded" / "ml_expanded.treefile"


def _load_pilot_module():
    spec = importlib.util.spec_from_file_location("audit_landmark_covariation_pilot", PILOT_SCRIPT)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


PILOT = _load_pilot_module()


class NewickAndDipeptideUnitTests(unittest.TestCase):
    def test_newick_patristic_distances_exact_4tip_oracle(self) -> None:
        nwk = "((A:0.1,B:0.2)N1/95/100:0.3,(C:0.4,D:0.5)N2/88/99:0.6);"
        tips, mat, total_len = PILOT.parse_newick_patristic_distances(nwk)
        self.assertEqual(tips, ["A", "B", "C", "D"])
        self.assertAlmostEqual(total_len, 2.1, places=12)

        idx = {t: i for i, t in enumerate(tips)}
        expected_pairs = {
            ("A", "A"): 0.0,
            ("A", "B"): 0.3,
            ("A", "C"): 1.4,
            ("A", "D"): 1.5,
            ("B", "C"): 1.5,
            ("B", "D"): 1.6,
            ("C", "D"): 0.9,
        }
        for (a, b), want in expected_pairs.items():
            ia, ib = idx[a], idx[b]
            self.assertAlmostEqual(mat[ia][ib], want, places=12)
            self.assertEqual(mat[ia][ib], mat[ib][ia])

    def test_newick_unrooted_trifurcation_and_quoted_labels(self) -> None:
        nwk = "(( 'tip A' : 0.5 , B : 1.25 )Node1:0.75, C:2.0, D:0.25);\n"
        tips, mat, total_len = PILOT.parse_newick_patristic_distances(nwk)
        self.assertEqual(tips, ["tip A", "B", "C", "D"])
        self.assertAlmostEqual(total_len, 4.75, places=12)
        idx = {t: i for i, t in enumerate(tips)}
        self.assertAlmostEqual(mat[idx["tip A"]][idx["B"]], 1.75, places=12)
        self.assertAlmostEqual(mat[idx["tip A"]][idx["C"]], 3.25, places=12)
        self.assertAlmostEqual(mat[idx["B"]][idx["D"]], 2.25, places=12)
        self.assertAlmostEqual(mat[idx["C"]][idx["D"]], 2.25, places=12)

    def test_newick_rejects_malformed_inputs(self) -> None:
        bad_trees = [
            "",
            "(A:0.1,B:0.2)",  # missing semicolon
            "(A:-0.1,B:0.2);",  # negative branch length
            "(A:0.1,B);",  # missing non-root branch length
            "(A:0.1,A:0.2);",  # duplicate tip label
            "(A:0.1,B:0.2));",  # unbalanced parens
            "(A:0.1);",  # fewer than 2 tips
            "(:0.1,B:0.2);",  # empty tip label
        ]
        for bad in bad_trees:
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    PILOT.parse_newick_patristic_distances(bad)

    def test_dipeptide_frequency_vector_normalization(self) -> None:
        vec, n_valid, n_skipped = PILOT.dipeptide_frequency_vector("ACDEAC")
        self.assertEqual(len(vec), 400)
        self.assertEqual(n_valid, 5)
        self.assertEqual(n_skipped, 0)
        self.assertAlmostEqual(math.fsum(vec), 1.0, places=12)
        aa_idx = PILOT.AA20_INDEX
        self.assertAlmostEqual(vec[aa_idx["A"] * 20 + aa_idx["C"]], 2.0 / 5.0, places=12)
        self.assertAlmostEqual(vec[aa_idx["C"] * 20 + aa_idx["D"]], 1.0 / 5.0, places=12)
        self.assertAlmostEqual(vec[aa_idx["D"] * 20 + aa_idx["E"]], 1.0 / 5.0, places=12)
        self.assertAlmostEqual(vec[aa_idx["E"] * 20 + aa_idx["A"]], 1.0 / 5.0, places=12)

        # Non-standard residues skip only adjacent dipeptides and still normalize to 1.0
        vec_x, n_valid_x, n_skip_x = PILOT.dipeptide_frequency_vector("axcdef")
        self.assertEqual(n_valid_x, 3)
        self.assertEqual(n_skip_x, 2)
        self.assertAlmostEqual(math.fsum(vec_x), 1.0, places=12)

        for bad_seq in ("", "A", "XXX", "A-C-D"):
            with self.subTest(bad_seq=bad_seq):
                with self.assertRaises(ValueError):
                    PILOT.dipeptide_frequency_vector(bad_seq)


class LandmarkCovariationPilotReplayAndInvariantTests(unittest.TestCase):
    def test_offline_byte_identical_replay(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            out_json = Path(td) / "landmark_covariation_and_null_pilot.json"
            proc = subprocess.run(
                [
                    sys.executable,
                    str(PILOT_SCRIPT),
                    "--repo-root",
                    str(REPO_ROOT),
                    "--out-json",
                    str(out_json),
                ],
                capture_output=True,
                text=True,
                encoding="utf-8",
                check=False,
            )
            self.assertEqual(proc.returncode, 0, f"pilot script failed: {proc.stderr}")

            got_bytes = out_json.read_bytes()
            want_bytes = COMMITTED_JSON.read_bytes()
            self.assertNotIn(b"\r", got_bytes)
            self.assertNotIn(b"\r", want_bytes)
            self.assertEqual(got_bytes, want_bytes)

            # Verify no Python patch-version string is baked into deterministic JSON
            text = want_bytes.decode("utf-8")
            self.assertNotIn("python_version", text.lower())
            self.assertNotIn(sys.version.split()[0], text)

    def test_parts_a_b_c_scientific_invariants(self) -> None:
        payload = json.loads(COMMITTED_JSON.read_text(encoding="utf-8"))
        self.assertEqual(payload["schema_version"], 1)
        self.assertEqual(payload["evidence_tier"], "H")
        verify_file_digests(REPO_ROOT, payload["input_files_sha256"])

        # Part A: NEXT-E 4-site 6-pair MI cross-check
        part_a = payload["part_a_next_e_4site_mi_reaudit"]
        self.assertEqual(part_a["n_sequences"], 221)
        self.assertEqual(part_a["n_distinct_combos"], 34)
        self.assertAlmostEqual(part_a["cluster90_weight_sum"], 130.0, places=9)
        self.assertTrue(part_a["all_6_pairs_match_committed_mi_tsv_within_1e_4"])
        self.assertLessEqual(part_a["max_abs_diff_vs_committed_mi_tsv"], 1e-4)
        self.assertEqual(len(part_a["pairs"]), 6)

        with COMMITTED_MI_TSV.open(encoding="utf-8", newline="") as fh:
            ref_mi = {r["pair"]: r for r in csv.DictReader(fh, delimiter="\t")}
        self.assertEqual({p["pair"] for p in part_a["pairs"]}, set(ref_mi.keys()))
        for entry in part_a["pairs"]:
            ref = ref_mi[entry["pair"]]
            self.assertAlmostEqual(entry["unweighted"]["kish_n_eff"], 221.0, places=9)
            self.assertAlmostEqual(entry["unweighted"]["mi"], float(ref["MI_raw_bits"]), delta=1e-4)
            self.assertAlmostEqual(entry["unweighted"]["nmi"], float(ref["NMI_min_raw"]), delta=1e-4)
            self.assertAlmostEqual(entry["cluster90_weighted"]["mi"], float(ref["MI_wt_bits"]), delta=1e-4)
            self.assertAlmostEqual(entry["cluster90_weighted"]["nmi"], float(ref["NMI_min_wt"]), delta=1e-4)

        # Part B: 261 tips match 261 FASTA IDs & background null invariants
        part_b = payload["part_b_dipeptide_background_null"]
        tips, _, total_len = PILOT.parse_newick_patristic_distances(
            COMMITTED_TREE.read_text(encoding="utf-8")
        )
        fasta_ids = [rec_id for rec_id, _ in read_fasta(COMMITTED_FASTA)]
        self.assertEqual(len(tips), 261)
        self.assertEqual(len(fasta_ids), 261)
        self.assertEqual(set(tips), set(fasta_ids))
        self.assertEqual(part_b["n_tree_tips"], 261)
        self.assertEqual(part_b["n_fasta_sequences"], 261)
        self.assertTrue(part_b["tips_match_fasta_ids"])
        self.assertAlmostEqual(part_b["total_tree_length"], total_len, places=9)
        self.assertAlmostEqual(part_b["total_tree_length"], 74.0603, places=4)
        self.assertEqual(part_b["nonstandard_dipeptides_skipped"], 0)

        full_slice = part_b["slices"]["full_261_panel"]
        clean_slice = part_b["slices"]["clean_sequence_qc_254_slice"]
        self.assertEqual(full_slice["n_background_taxa"], 258)
        self.assertEqual(full_slice["n_background_pairs"], math.comb(258, 2))
        self.assertEqual(clean_slice["n_background_taxa"], 251)
        self.assertEqual(clean_slice["n_background_pairs"], math.comb(251, 2))

        for sl in (full_slice, clean_slice):
            for pair_key in ("BcIFS_vs_GeCYP93C2", "BcIFS_vs_MtCYP93C20"):
                tgt = sl["targets"][pair_key]
                self.assertGreater(tgt["target_distance"], 0.0)
                self.assertGreater(tgt["target_tree_distance"], 0.0)
                for tol_key in ("tree_rel_tol_0.05", "tree_rel_tol_0.10"):
                    res = tgt["tolerances"][tol_key]
                    self.assertGreater(res["n_matched"], 0)
                    self.assertGreaterEqual(res["n_le"], 0)
                    self.assertLessEqual(res["n_le"], res["n_matched"])
                    self.assertAlmostEqual(res["fraction_le"], res["n_le"] / res["n_matched"], places=12)
                    self.assertGreater(res["median"], 0.0)
                    self.assertGreater(res["iqr"], 0.0)

        # Part C: Clade-collinear check fails closed & Wilson intervals well-formed
        part_c = payload["part_c_clade_confounding_and_wilson"]
        self.assertEqual(part_c["n_rows"], 14)
        perm = part_c["step2_vs_other_clades_match_of_12_lineage_blocked_test"]
        self.assertEqual(perm["n_total"], 14)
        self.assertEqual(perm["n_pos"], 4)
        self.assertEqual(perm["n_neg"], 10)
        self.assertEqual(perm["n_blocks"], 7)
        self.assertEqual(perm["informative_blocks"], 0)
        self.assertIsNone(perm["p_two_sided"])
        self.assertIsNone(perm["p_greater"])
        self.assertIsNone(perm["p_less"])
        self.assertAlmostEqual(perm["observed_diff"], 5.2, places=12)
        self.assertAlmostEqual(perm["null_expected_diff"], 5.2, places=12)

        wilson_by_id = {w["id"]: w for w in part_c["wilson_95_intervals"]}
        self.assertIn("step2_iris_cyp736d_12_of_12_conservation", wilson_by_id)
        for w in part_c["wilson_95_intervals"]:
            self.assertLessEqual(0.0, w["wilson_95_lower"])
            self.assertLessEqual(w["wilson_95_lower"], w["proportion"])
            self.assertLessEqual(w["proportion"], w["wilson_95_upper"])
            self.assertLessEqual(w["wilson_95_upper"], 1.0)


if __name__ == "__main__":
    unittest.main()
