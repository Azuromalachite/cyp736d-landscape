"""Offline scientific verification for Wave 3A, Wave 3B, and 64-fold local Boltz-2 ablation."""
from __future__ import annotations

import csv
import json
import pathlib
import statistics
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3A_DIR = ROOT / "MIN-R02" / "genome_pilot" / "wave3a_iridaceae_wgs"
W3B_DIR = ROOT / "MIN-R02" / "genome_pilot" / "wave3b_1kp_logan"
B2_DIR = ROOT / "COFOLD" / "local_boltz2_paired64"


class TestWave3AndLocalBoltz2(unittest.TestCase):
    def test_wave3a_positive_control_and_chromosome_discoveries(self) -> None:
        with (W3A_DIR / "wave3a_manifest.tsv").open("r", encoding="utf-8") as fh:
            mrows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(mrows), 3)
        by_acc = {r["accession"]: r for r in mrows}
        self.assertEqual(set(by_acc), {"GCA_029216955.1", "GCA_061082515.1", "GCA_964204905.1"})
        for r in mrows:
            self.assertEqual(len(r["fna_gz_sha256"]), 64)
        self.assertIn("KAJ6813203.1(e50d8d3d7739)", by_acc["GCA_029216955.1"]["controls_recovered"])

        with (W3A_DIR / "wave3a_cyp736_candidates.tsv").open("r", encoding="utf-8") as fh:
            crows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(crows), 11)
        for r in crows:
            self.assertEqual(r["evidence_tier"], "H")
            self.assertEqual(r["stops"], "0")
            self.assertEqual(r["frameshifts"], "0")

        # I. potaninii Pseudoregelia intact 12/12 BcIFS-type Step-2 locus
        pot = [r for r in crows if r["accession"] == "GCA_061082515.1" and r["motif"] == "VF|DT|LVI|SCT"]
        self.assertEqual(len(pot), 1)
        self.assertGreater(float(pot[0]["bc_pid"]), 90.0)

        # I. foetidissima Limniris 89 kb tandem Y456 + S456 Step-2 paralogs on OZ123571.1
        foet_y = [r for r in crows if r["accession"] == "GCA_964204905.1" and r["motif"] == "VF|DT|LVI|YCT"]
        foet_s = [r for r in crows if r["accession"] == "GCA_964204905.1" and r["motif"] == "VF|DT|LLV|SCT"]
        self.assertEqual(len(foet_y), 1)
        self.assertEqual(len(foet_s), 1)
        self.assertEqual(foet_y[0]["contig"], "OZ123571.1")
        self.assertEqual(foet_s[0]["contig"], "OZ123571.1")
        dist_bp = abs(int(foet_s[0]["start"]) - int(foet_y[0]["end"]))
        self.assertLess(dist_bp, 95_000)
        self.assertGreater(dist_bp, 80_000)

    def test_wave3b_decoy_calibration_and_competitive_hits(self) -> None:
        summary = json.loads((W3B_DIR / "wave3b_summary.json").read_text(encoding="utf-8"))
        with (W3B_DIR / "wave3b_run_manifest.tsv").open("r", encoding="utf-8") as fh:
            mrows = list(csv.DictReader(fh, delimiter="\t"))
        with (W3B_DIR / "wave3b_competitive_hits.tsv").open("r", encoding="utf-8") as fh:
            hrows = list(csv.DictReader(fh, delimiter="\t"))

        self.assertEqual(len(mrows), 25)
        self.assertEqual(summary["n_runs_scanned"], len(mrows))
        self.assertEqual(summary["total_orfs_ge120"], sum(int(r["n_orfs_ge120"]) for r in mrows))
        self.assertEqual(summary["total_decoy_hits_e1e6"], 0)
        self.assertEqual(summary["global_max_decoy_bits"], 0.0)
        self.assertEqual(summary["n_strong_cyp736_hits"], len(hrows))
        self.assertEqual(len(hrows), 28)

        # Verify Aloe vera full-length Step-1 SLF+T456 hit and Sisyrinchium SLF+S456 hit
        by_id = {r["hit_id"]: r for r in hrows}
        aloe = by_id["W3B_3b13424bbafee327"]
        self.assertEqual(aloe["organisms"], "Aloe vera")
        self.assertEqual(int(aloe["aa_len"]), 524)
        self.assertGreater(float(aloe["delta_bits"]), 210.0)
        self.assertEqual((aloe["Bc_391"], aloe["Bc_394"], aloe["Bc_395"], aloe["Bc_456"]), ("S", "L", "F", "T"))

        sis = by_id["W3B_9769a0b43c2094cd"]
        self.assertEqual(sis["organisms"], "Sisyrinchium angustifolium")
        self.assertEqual((sis["Bc_391"], sis["Bc_394"], sis["Bc_395"], sis["Bc_456"]), ("S", "L", "F", "S"))

    def test_local_boltz2_paired64_metrics_and_opsec(self) -> None:
        raw_text = (B2_DIR / "summary_64fold.json").read_text(encoding="utf-8")
        for forbidden in ("/home/", "austintw", "WS2", "foldometry"):
            self.assertNotIn(forbidden, raw_text)
        data = json.loads(raw_text)
        self.assertEqual(data["evidence_tier"], "M2")
        rows = data["rows"]
        self.assertEqual(len(rows), 64)
        ref = [r for r in rows if r["arm"] == "ref"]
        cand = [r for r in rows if r["arm"] == "cand"]
        self.assertEqual(len(ref), 32)
        self.assertEqual(len(cand), 32)

        agg = data["aggregate"]
        self.assertAlmostEqual(agg["fe_sg_ref_median_A"], round(statistics.median(r["fe_sg_A"] for r in ref), 3), places=3)
        self.assertAlmostEqual(agg["fe_sg_cand_median_A"], round(statistics.median(r["fe_sg_A"] for r in cand), 3), places=3)
        self.assertAlmostEqual(agg["fe_sg_ref_median_A"], 2.351, places=3)
        self.assertAlmostEqual(agg["fe_sg_cand_median_A"], 2.359, places=3)
        self.assertEqual(agg["cip_match_ref"], 18)
        self.assertEqual(agg["cip_match_cand"], 18)
        self.assertEqual(agg["cip_match_total"], 36)
        self.assertEqual(agg["distal_total"], 64)
        self.assertEqual(agg["clashes_lt2A_total"], 7)
        self.assertGreater(agg["speedup_total_ms_median_of_cases"], 1.35)


if __name__ == "__main__":
    unittest.main()
