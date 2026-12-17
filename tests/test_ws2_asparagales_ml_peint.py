"""Offline stdlib verification tests for WS2 Wave 1, Wave 2, 261-taxon ML/ASR, and PEINT results."""

from __future__ import annotations

import csv
import hashlib
import json
import pathlib
import unittest

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
WAVE1_DIR = REPO_ROOT / "MIN-R02" / "genome_pilot" / "wave1_asparagales"
WAVE2_DIR = REPO_ROOT / "MIN-R02" / "genome_pilot" / "wave2_iridaceae_wgs"
ML_DIR = REPO_ROOT / "PHASE-V" / "ml_expanded"
PEINT_DIR = REPO_ROOT / "PHASE-V" / "peint_epistasis"


class TestWS2AsparagalesMLPeint(unittest.TestCase):
    def test_bundle_sha256_receipts(self) -> None:
        sums_path = ML_DIR / "WS2_BUNDLE_SHA256SUMS.txt"
        lines = [ln.strip() for ln in sums_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
        self.assertGreaterEqual(len(lines), 18)
        for line in lines:
            expected_hex, rel_path = line.split(None, 1)
            target = REPO_ROOT / rel_path
            self.assertTrue(target.is_file(), f"Missing receipt target: {rel_path}")
            raw = target.read_bytes()
            self.assertNotIn(b"\r\n", raw, f"CRLF detected in {rel_path}")
            actual_hex = hashlib.sha256(raw).hexdigest()
            self.assertEqual(actual_hex, expected_hex, f"SHA-256 mismatch for {rel_path}")

    def test_wave1_asparagales_manifest(self) -> None:
        with (WAVE1_DIR / "asparagales_wave1_manifest.tsv").open(encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(rows), 16)
        self.assertTrue(all(r["http_status"] == "200" for r in rows))
        by_tsa = {r["tsa_project"]: r for r in rows}
        self.assertIn("AS|DT|SLF|SCT", by_tsa["GFBB01"]["top_hit"])
        self.assertIn("SLF|SCT", by_tsa["GFHP01"]["top_hit"])
        self.assertIn("AS|DT|SLF", by_tsa["GFQR01"]["top_hit"])

    def test_wave2_iridaceae_wgs_candidates(self) -> None:
        with (WAVE2_DIR / "iridaceae_wgs_manifest.tsv").open(encoding="utf-8") as fh:
            mrows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(mrows), 8)
        with (WAVE2_DIR / "iridaceae_wgs_cyp736_candidates.tsv").open(encoding="utf-8") as fh:
            crows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(crows), 18)
        by_id = {r["locus_id"]: r for r in crows}
        self.assertEqual(by_id["WGS_GCA_051016665.1_12"]["motif"], "AS|DT|SLF|SCT")
        self.assertAlmostEqual(float(by_id["WGS_GCA_051016665.1_12"]["slf_pid"]), 85.22, places=2)
        self.assertEqual(by_id["WGS_GCA_056523705.1_07"]["motif"], "AS|DT|SLF|SCT")
        self.assertEqual(by_id["WGS_GCA_051253715.1_02"]["motif"], "AS|DT|SLF|TCT")
        self.assertEqual(by_id["WGS_GCA_966184185.1_26"]["motif"], "AS|DP|SLF|PCT")
        self.assertEqual(by_id["WGS_GCA_036927545.1_03"]["motif"], "AS|DT|SLF|SCT")
        self.assertEqual(by_id["WGS_GCA_036927545.1_12"]["motif"], "VF|DT|LVI|YCT")
        self.assertEqual(by_id["WGS_GCA_036927545.1_13"]["motif"], "VF|DT|LVI|YCT")
        self.assertAlmostEqual(float(by_id["WGS_GCA_036927545.1_12"]["bc_pid"]), 82.09, places=2)

    def test_expanded_ml_asr_and_12landmarks(self) -> None:
        fasta_headers = [
            ln for ln in (ML_DIR / "expanded_combined.fasta").read_text(encoding="utf-8").splitlines()
            if ln.startswith(">")
        ]
        self.assertEqual(len(fasta_headers), 261)

        iq = (ML_DIR / "ml_expanded.iqtree").read_text(encoding="utf-8")
        self.assertIn("Model of substitution: Q.PLANT+I+R7", iq)
        self.assertIn("Log-likelihood of the tree: -95260.0051", iq)

        tree = (ML_DIR / "ml_expanded.treefile").read_text(encoding="utf-8")
        for tok in ("Node6/100/100", "Node259/99.7/100", "Node251/99.7/100", "Node252/97.9/100", "Node257/99.9/100", "Node249/90.3/100"):
            self.assertIn(tok, tree)

        # Verify focal ASR posteriors
        asr = {}
        with (ML_DIR / "ml_expanded_focal_asr.tsv").open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                asr[(r["node_id"], int(r["bcifs_site"]))] = (r["map_state"], float(r["map_pp"]))
        self.assertEqual(asr[("Node6", 222)][0], "M")
        self.assertGreater(asr[("Node6", 222)][1], 0.96)
        self.assertEqual(asr[("Node6", 456)][0], "S")
        self.assertGreater(asr[("Node6", 456)][1], 0.98)
        self.assertEqual(asr[("Node251", 456)][0], "S")
        self.assertGreater(asr[("Node251", 456)][1], 0.99)
        self.assertEqual(asr[("Node5", 222)][0], "L")
        self.assertGreater(asr[("Node5", 222)][1], 0.98)
        self.assertEqual(asr[("Node5", 456)][0], "S")
        self.assertEqual(asr[("Node259", 456)][0], "Y")
        self.assertGreater(asr[("Node259", 456)][1], 0.999)

        # Recompute match_of_12 directly from committed residue columns
        sites = [222, 322, 326, 327, 329, 330, 391, 394, 395, 456, 464, 507]
        with (ML_DIR / "ml_expanded_12landmarks.tsv").open(encoding="utf-8") as fh:
            lrows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(lrows), 14)
        bc_row = next(r for r in lrows if r["label"] == "BcIFS_I_domestica")
        bc_ref = [bc_row[f"Bc_{s}"] for s in sites]
        for r in lrows:
            recomputed = sum(1 for s, ref_aa in zip(sites, bc_ref) if r[f"Bc_{s}"] == ref_aa)
            self.assertEqual(recomputed, int(r["match_of_12"]), f"Match mismatch for {r['label']}")

    def test_peint_and_esm2_summary(self) -> None:
        data = json.loads((PEINT_DIR / "peint_epistasis_summary.json").read_text(encoding="utf-8"))
        for ckpt in ("peint.ckpt", "vep.ckpt"):
            for t_str in ("0.1", "0.3", "0.5", "1.0"):
                dd = data["epistasis_2x2"][ckpt][t_str]["dd_epistasis_S_minus_P"]
                self.assertLessEqual(abs(dd), 0.0003)

        esm = data["site456_scan"]["esm2_150m_masked_marginal"]
        for sp in ("BcIFS_WT", "Imac_Step2_Y", "Eleuth_Step1_S", "Crocus_P456"):
            deltas = esm[sp]["deltas"]
            y_vs_p = deltas["Y"] - deltas["P"]
            self.assertLessEqual(y_vs_p, -7.5)
            self.assertGreaterEqual(y_vs_p, -8.8)


if __name__ == "__main__":
    unittest.main()
