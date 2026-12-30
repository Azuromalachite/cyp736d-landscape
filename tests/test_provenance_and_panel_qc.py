"""Offline stdlib unit, oracle, replay, and crosswalk tests for provenance & Phase V panel QC."""

from __future__ import annotations

import csv
import hashlib
import itertools
import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from cyp_landscape.provenance import (
    exact_rarefaction,
    label_diversity,
    sha256_bytes,
    sha256_file,
    verify_file_digests,
    write_json_lf,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
AUDIT_SCRIPT = REPO_ROOT / "PHASE-V" / "audit_expanded_panel_provenance.py"
COMMITTED_TSV = REPO_ROOT / "PHASE-V" / "ml_expanded" / "expanded_panel_provenance.tsv"
COMMITTED_JSON = REPO_ROOT / "PHASE-V" / "ml_expanded" / "expanded_panel_provenance_summary.json"


def _brute_force_rarefaction(counts: list[int], n: int) -> tuple[float, float]:
    """Exact combinatorial oracle over all C(N, n) uniform samples without replacement."""
    population: list[int] = []
    for cat_id, count in enumerate(counts):
        population.extend([cat_id] * count)
    distinct_counts = [len(set(sample)) for sample in itertools.combinations(population, n)]
    m = len(distinct_counts)
    mean = sum(distinct_counts) / m
    var = sum((x - mean) ** 2 for x in distinct_counts) / m
    return mean, var


class ProvenanceUnitTests(unittest.TestCase):
    def test_sha256_and_write_json_lf(self) -> None:
        self.assertEqual(
            sha256_bytes(b"abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
        )
        with self.assertRaises(TypeError):
            sha256_bytes("abc")  # type: ignore[arg-type]

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            out_path = root / "sub" / "payload.json"
            payload = {"z": 1, "a": "café", "m": [True, None, 2.5]}
            digest = write_json_lf(out_path, payload)
            raw = out_path.read_bytes()
            self.assertNotIn(b"\r", raw)
            self.assertTrue(raw.endswith(b"\n"))
            self.assertEqual(digest, hashlib.sha256(raw).hexdigest())
            self.assertEqual(digest, sha256_file(out_path))
            # Verify keys are sorted and non-ASCII preserved cleanly in UTF-8
            decoded = raw.decode("utf-8")
            self.assertLess(decoded.index('"a"'), decoded.index('"m"'))
            self.assertLess(decoded.index('"m"'), decoded.index('"z"'))
            self.assertIn("café", decoded)

            # Reject NaN/Infinity fail-closed
            with self.assertRaises(ValueError):
                write_json_lf(root / "nan.json", {"bad": float("nan")})

            # Missing file raises ValueError
            with self.assertRaises(ValueError):
                sha256_file(root / "missing.json")

    def test_verify_file_digests_fail_closed(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            f1 = root / "a.txt"
            f2 = root / "nested" / "b.txt"
            f2.parent.mkdir(parents=True, exist_ok=True)
            f1.write_bytes(b"hello\n")
            f2.write_bytes(b"world\n")

            digests = {
                "a.txt": sha256_file(f1),
                "nested/b.txt": sha256_file(f2),
            }
            verify_file_digests(root, digests)

            # Missing file fails
            with self.assertRaises(ValueError):
                verify_file_digests(root, {**digests, "ghost.txt": "0" * 64})

            # Tampered content fails
            f1.write_bytes(b"hello!\n")
            with self.assertRaises(ValueError):
                verify_file_digests(root, digests)

            # Malformed digest fails
            with self.assertRaises(ValueError):
                verify_file_digests(root, {"nested/b.txt": "not-a-hex-digest"})

    def test_exact_rarefaction_matches_combinatorial_oracle(self) -> None:
        populations = [
            [1],
            [4],
            [1, 1, 1, 1, 1],
            [3, 2, 1, 1],
            [4, 2, 2, 1, 1],
            [5, 3, 2, 2],
        ]
        for counts in populations:
            total = sum(counts)
            for n in range(0, total + 1):
                with self.subTest(counts=counts, n=n):
                    got_mean, got_var = exact_rarefaction(counts, n)
                    want_mean, want_var = _brute_force_rarefaction(counts, n)
                    self.assertAlmostEqual(got_mean, want_mean, places=12)
                    self.assertAlmostEqual(got_var, want_var, places=12)
                    self.assertGreaterEqual(got_var, 0.0)

        self.assertEqual(exact_rarefaction([], 0), (0.0, 0.0))

    def test_exact_rarefaction_rejects_invalid_inputs(self) -> None:
        bad_calls = [
            ([True, 2], 1),
            ([False, 2], 1),
            ([2, 3], True),
            ([2, 3], False),
            ([0, 3], 1),
            ([-1, 3], 1),
            ([2.5, 3], 1),
            ([2, 3], -1),
            ([2, 3], 6),
            ([2, 3], 1.5),
            ([], 1),
        ]
        for counts, n in bad_calls:
            with self.subTest(counts=counts, n=n):
                with self.assertRaises(ValueError):
                    exact_rarefaction(counts, n)  # type: ignore[arg-type]

    def test_label_diversity_and_tie_breaking(self) -> None:
        self.assertIsNone(label_diversity([]))

        single = label_diversity(["A", "A", "A"], draw_sizes=(1, 2, 3, 10))
        assert single is not None
        self.assertEqual(single["n"], 3)
        self.assertEqual(single["distinct"], 1)
        self.assertAlmostEqual(single["hhi"], 1.0, places=12)
        self.assertAlmostEqual(single["inverse_simpson"], 1.0, places=12)
        self.assertEqual(sorted(single["rarefaction"].keys()), ["1", "2", "3"])
        self.assertEqual(single["tied_at_sixth"], [])

        # Construct a 7-label distribution with an explicit 3-way tie spanning rank 6
        labels = (
            ["Zeta"] * 6
            + ["Eta"] * 5
            + ["Delta"] * 4
            + ["Gamma"] * 4
            + ["Beta"] * 3
            + ["Prunus"] * 2
            + ["Momordica"] * 2
            + ["Aloe"] * 2
        )
        div = label_diversity(labels, draw_sizes=(5, 10, 50))
        assert div is not None
        self.assertEqual(div["n"], len(labels))
        self.assertEqual(div["distinct"], 8)
        # Alphabetical tie-breaking puts Delta before Gamma, and Aloe before Momordica/Prunus
        self.assertEqual(
            [row["label"] for row in div["largest_six"]],
            ["Zeta", "Eta", "Delta", "Gamma", "Beta", "Aloe"],
        )
        self.assertEqual(div["tied_at_sixth"], ["Aloe", "Momordica", "Prunus"])
        self.assertEqual(set(div["rarefaction"].keys()), {"5", "10"})
        for k_str, entry in div["rarefaction"].items():
            self.assertAlmostEqual(entry["sd"], math.sqrt(entry["variance"]), places=12)


class PhaseVExpandedPanelProvenanceTests(unittest.TestCase):
    def test_offline_byte_identical_replay(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            out_tsv = td_path / "expanded_panel_provenance.tsv"
            out_json = td_path / "expanded_panel_provenance_summary.json"
            proc = subprocess.run(
                [
                    sys.executable,
                    str(AUDIT_SCRIPT),
                    "--repo-root",
                    str(REPO_ROOT),
                    "--out-tsv",
                    str(out_tsv),
                    "--out-json",
                    str(out_json),
                ],
                capture_output=True,
                text=True,
                encoding="utf-8",
                check=False,
            )
            self.assertEqual(proc.returncode, 0, f"audit script failed: {proc.stderr}")

            got_tsv = out_tsv.read_bytes()
            got_json = out_json.read_bytes()
            self.assertNotIn(b"\r", got_tsv)
            self.assertNotIn(b"\r", got_json)
            self.assertEqual(got_tsv, COMMITTED_TSV.read_bytes())
            self.assertEqual(got_json, COMMITTED_JSON.read_bytes())

    def test_crosswalk_qc_and_diversity_invariants(self) -> None:
        with COMMITTED_TSV.open(encoding="utf-8", newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        summary = json.loads(COMMITTED_JSON.read_text(encoding="utf-8"))

        # Ensure no Python patch-version string is baked into deterministic JSON
        json_text = COMMITTED_JSON.read_text(encoding="utf-8")
        self.assertNotIn("python_version", json_text.lower())
        self.assertNotIn(sys.version.split()[0], json_text)

        # Verify TSV SHA-256 receipt inside summary matches committed TSV
        self.assertEqual(summary["output_tsv_sha256"], sha256_file(COMMITTED_TSV))
        verify_file_digests(REPO_ROOT, summary["input_files_sha256"])

        # Core partition: 261 = 219 + 42
        self.assertEqual(len(rows), 261)
        nb_rows = [r for r in rows if r["in_neighborhood_219"] == "1"]
        add_rows = [r for r in rows if r["in_neighborhood_219"] == "0"]
        self.assertEqual(len(nb_rows), 219)
        self.assertEqual(len(add_rows), 42)
        self.assertEqual(
            summary["panel_counts"]["by_cohort"],
            {
                "iris_tsa": 7,
                "neighborhood": 219,
                "orth_3way_asparagus": 2,
                "reference": 22,
                "wave2_iridaceae_wgs": 11,
            },
        )
        self.assertEqual(
            summary["panel_counts"]["by_verification_mode"],
            {
                "exact_sha256": 252,
                "exact_sha256_12": 8,
                "suffix_offset_35_sha256_12_match": 1,
            },
        )

        # Symmetric len_lt_450 check across all 261 rows
        lt450_nb = [r["seq_id"] for r in nb_rows if int(r["aa_len"]) < 450]
        lt450_add = [r["seq_id"] for r in add_rows if int(r["aa_len"]) < 450]
        self.assertEqual(lt450_nb, [])
        self.assertEqual(
            lt450_add,
            [
                "XP_020270790.1",
                "TSA_GKZS01012360.1",
                "WGS_GCA_056904815.1_09_Tigridia_tuitensis",
                "WGS_GCA_056904815.1_17_Tigridia_tuitensis",
            ],
        )
        for r in rows:
            has_flag = "len_lt_450" in r["qc_flags"].split(";")
            self.assertEqual(has_flag, int(r["aa_len"]) < 450, f"len_lt_450 mismatch on {r['seq_id']}")

        by_id = {r["seq_id"]: r for r in rows}

        # GIQU01019354.1 offset-35 dispute explicitly separated from exact matches
        giqu = by_id["TSA_GIQU01019354.1"]
        self.assertEqual(int(giqu["aa_len"]), 552)
        self.assertEqual(int(giqu["source_aa_len"]), 517)
        self.assertEqual(int(giqu["offset_aa"]), 35)
        self.assertEqual(giqu["verified_exact"], "0")
        self.assertEqual(giqu["verification_mode"], "suffix_offset_35_sha256_12_match")
        self.assertIn("processing_offset_35_dispute", giqu["qc_flags"].split(";"))
        self.assertEqual(giqu["source_sha256_recorded"], "f5e6ef1b89af")
        self.assertEqual(len(summary["processing_disputes"]), 1)
        self.assertEqual(summary["processing_disputes"][0]["suffix_sha256_12"], "f5e6ef1b89af")

        # Source-recorded frameshift, internal stop, and TSA partial flags
        self.assertIn(
            "frameshift_source",
            by_id["WGS_GCA_036927545.1_03_Iris_macrosiphon"]["qc_flags"].split(";"),
        )
        self.assertIn(
            "internal_stop_source",
            by_id["WGS_GCA_036927545.1_12_Iris_macrosiphon"]["qc_flags"].split(";"),
        )
        self.assertEqual(
            set(by_id["TSA_GKZS01012360.1"]["qc_flags"].split(";")),
            {"len_lt_450", "tsa_partial"},
        )

        # AAG44132.1 taxonomy synonym & 60 vs 59 genus sensitivity
        aag = by_id["AAG44132.1"]
        self.assertIn("taxonomy_synonym_pisum_lathyrus", aag["qc_flags"].split(";"))
        self.assertEqual(aag["organism"], "Lathyrus oleraceus")
        sens = summary["taxonomy_synonym_sensitivity"]
        self.assertEqual(sens["raw_distinct_genera_261"], 60)
        self.assertEqual(sens["relabeled_pisum_distinct_genera_261"], 60)
        self.assertEqual(sens["other_pisum_rows_in_panel"], 0)
        self.assertEqual(sens["other_lathyrus_rows_in_panel"], 0)
        self.assertEqual(sens["excluding_synonym_row_distinct_genera_260"], 59)
        self.assertEqual(sens["len_ge_450_distinct_genera_257"], 59)
        self.assertEqual(sens["clean_sequence_qc_distinct_genera_254"], 59)
        self.assertEqual(sens["genera_dropped_by_clean_sequence_qc"], ["Tigridia"])

        # Diversity & alphabetical 6th-place tie check
        div = summary["diversity"]
        self.assertEqual(div["neighborhood_219_genus"]["distinct"], 44)
        self.assertEqual(div["neighborhood_219_genus"]["tied_at_sixth"], ["Momordica", "Prunus"])
        self.assertEqual(div["expanded_261_genus_raw"]["distinct"], 60)
        self.assertEqual(div["expanded_261_genus_raw"]["tied_at_sixth"], [])
        self.assertEqual(
            div["expanded_261_genus_raw"]["hhi"],
            div["expanded_261_genus_pisum_relabeled"]["hhi"],
        )


if __name__ == "__main__":
    unittest.main()
