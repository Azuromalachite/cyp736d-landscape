"""Offline stdlib-only verification, README reconciliation, and planted-defect tests for:
1. ACBC-R04b (511-chain crystal-packing background rate + 8E83 Chain-B extended lattice)
2. GENOME-R02 Stage 2 (Freesia GIYA01 Crocoideae TSA scan + 5-species Iris pre-heme codon audit)
3. RICE-R02 (385/385 Oryza sativa UP000059680 PF00067 pyfamsa MSA denominator closure)
"""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import re
import sys
import unittest
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from ACBC.audit_packing_background import (  # noqa: E402
    exact_wilcoxon_signed_rank,
    mann_whitney_u_normal_approx,
    summarize_packing_rows,
)


def _load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _check_acbc_8e83_readme_order(readme_text: str, rows_511: list[dict]) -> None:
    """Assert ACBC/README.md preserves exact 8E83 Chain A vs Chain B displacement order."""
    by_ch = {r["chain"]: r for r in rows_511 if r["pdb_id"] == "8E83"}
    a_tilt, a_fe = float(by_ch["A"]["heme_tilt_deg"]), float(by_ch["A"]["fe_shift_A"])
    b_tilt, b_fe = float(by_ch["B"]["heme_tilt_deg"]), float(by_ch["B"]["fe_shift_A"])
    if not (a_tilt > b_tilt and a_fe > b_fe):
        raise AssertionError("8E83 Chain A expected > Chain B in TSV")
    expected_r02 = f"`{a_tilt:.2f}°` / `{a_fe:.3f} Å` for A and `{b_tilt:.2f}°` / `{b_fe:.3f} Å` for B"
    if expected_r02 not in readme_text:
        raise AssertionError(f"Missing exact 8E83 A/B order in ACBC-R02: {expected_r02}")
    expected_r04b = f"Chain B retains virtually the same extreme displacement (`{b_tilt:.2f}°` / `{b_fe:.3f} Å`"
    if expected_r04b not in readme_text:
        raise AssertionError(f"Missing exact 8E83 Chain B values in ACBC-R04b: {expected_r04b}")


class AetherLocalTrioTests(unittest.TestCase):
    def test_rank_statistics_exact_and_edge_cases(self):
        # Empty split must return (None, None) (never NaN -> JSON-safe)
        self.assertEqual(mann_whitney_u_normal_approx([], [1.0, 2.0]), (None, None))
        self.assertEqual(mann_whitney_u_normal_approx([1.0], []), (None, None))

        # Exact hand-checked tie-corrected Mann-Whitney U normal approx:
        # x = [1, 2, 2, 3], y = [4, 5, 5, 6] -> U_x = 0, mu = 8, tie_term = (8-2)+(8-2) = 12,
        # var = (16/12)*(9 - 12/56) = 11.7142857, z = (8 - 0.5)/sqrt(var) = 2.191294, p = erfc(z/sqrt(2)) = 0.0284305
        u, p = mann_whitney_u_normal_approx([1.0, 2.0, 2.0, 3.0], [4.0, 5.0, 5.0, 6.0])
        self.assertEqual(u, 0.0)
        self.assertAlmostEqual(p, 0.02843, places=4)

        # Identical distributions -> p = 1.0
        _, p_same = mann_whitney_u_normal_approx([2.0, 2.0, 2.0], [2.0, 2.0, 2.0])
        self.assertEqual(p_same, 1.0)

        # Wilcoxon signed-rank exact small-N (N=7 all positive -> W=0, p = 2 / 2^7 = 1/64 = 0.015625)
        w7, p7 = exact_wilcoxon_signed_rank([1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0])
        self.assertEqual(w7, 0.0)
        self.assertAlmostEqual(p7, 1.0 / 64.0, places=9)

        # Zero differences dropped cleanly; all-zero -> (0.0, 1.0)
        self.assertEqual(exact_wilcoxon_signed_rank([0.0, 0.0, 0.0]), (0.0, 1.0))
        w_z, p_z = exact_wilcoxon_signed_rank([0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0])
        self.assertEqual((w_z, p_z), (w7, p7))

        # Wilcoxon N > 20 normal-approx branch (N=25 all positive -> W=0, mu=162.5, sd=sqrt(5525/4))
        w25, p25 = exact_wilcoxon_signed_rank([float(i) for i in range(1, 26)])
        self.assertEqual(w25, 0.0)
        self.assertAlmostEqual(p25, 1.3070605e-5, places=9)

    def test_acbc_packing_background_reconciles_tsv_summary_and_readme(self):
        tsv_path = REPO / "ACBC" / "packing_background_511.tsv"
        json_path = REPO / "ACBC" / "packing_background_summary.json"
        readme_text = (REPO / "ACBC" / "README.md").read_text(encoding="utf-8")

        rows = list(csv.DictReader(tsv_path.read_text(encoding="utf-8").splitlines(), delimiter="\t"))
        committed = json.loads(json_path.read_text(encoding="utf-8"))
        recomputed = summarize_packing_rows(rows)

        self.assertEqual(len(rows), 511)
        self.assertEqual(committed["evidence_tier"], "E1")
        self.assertTrue(committed["manifest_verified"])
        self.assertEqual(committed["manifest_entries_checked"], 279)
        self.assertEqual(committed["oracle_checked_chains"], 509)
        self.assertEqual(committed["oracle_mismatches"], 0)
        self.assertEqual(committed["bg_chains_crystal_aligned"], 506)
        self.assertEqual(committed["n_non_crystal_excluded"], 2)
        self.assertEqual(committed["non_crystal_excluded_chains"], ["9WUK:A", "9WUK:B"])
        self.assertEqual(committed["n_unaligned_excluded"], 1)
        self.assertEqual(committed["unaligned_excluded_chains"], ["5NCB:A"])
        self.assertEqual(committed["n_blank_uniprot_crystal_chains"], 8)
        self.assertEqual(committed["n_crystal_uniprot_enzymes"], 157)

        for key in (
            "total_chains",
            "bg_chains_total",
            "bg_chains_crystal_aligned",
            "n_non_crystal_excluded",
            "n_unaligned_excluded",
            "n_blank_uniprot_crystal_chains",
            "n_crystal_uniprot_enzymes",
            "chain_level",
            "enzyme_rep_crystal",
            "within_enzyme_paired_any_packing",
            "within_enzyme_paired_cysloop_arg_packing",
        ):
            self.assertEqual(recomputed[key], committed[key], f"Mismatch on {key}")

        # Extended 8E83 Chain A vs Chain B checks
        ext = committed["extended_8e83"]
        self.assertEqual(ext["ncs_restraint_metadata"]["refine_ls_restr_ncs_rows"], 0)
        self.assertEqual(ext["A"]["ext_contacts_4_0A_count"], 55)
        self.assertEqual(ext["A"]["ext_contacts_5_0A_count"], 233)
        self.assertEqual(ext["A"]["water_bridges_3_5A_polymer_count"], 2)
        self.assertEqual(ext["B"]["ext_contacts_4_0A_count"], 0)
        self.assertEqual(ext["B"]["ext_contacts_5_0A_count"], 0)
        self.assertEqual(ext["B"]["water_bridges_3_5A_polymer_count"], 0)
        self.assertEqual(ext["B"]["closest_symmetry_mate"]["dist_A"], 7.768)
        self.assertEqual(ext["B"]["closest_asu_other_chain"]["dist_A"], 8.874)

        # Reconcile ACBC/README.md 8E83 A/B ordering and key table cells
        _check_acbc_8e83_readme_order(readme_text, rows)
        self.assertIn("`196 / 506` (`38.74%`)", readme_text)
        self.assertIn("`64 / 157` (`40.76%`)", readme_text)
        self.assertIn("`11 / 157` (`7.01%`)", readme_text)
        self.assertIn("`509/509` crystal chains", readme_text)

        # Planted-defect 1: swapping 8E83 A and B in README must fail reconciliation guard
        swapped = readme_text.replace("`41.58°` / `3.557 Å` for A and `41.26°` / `3.459 Å` for B", "`41.26°` / `3.459 Å` for A and `41.58°` / `3.557 Å` for B")
        with self.assertRaises(AssertionError):
            _check_acbc_8e83_readme_order(swapped, rows)

        # Planted-defect 2: marking cryo-EM 9WUK as is_crystal=1 must alter bg_chains_crystal_aligned & n_non_crystal_excluded
        mutated = [dict(r) for r in rows]
        for r in mutated:
            if r["pdb_id"] == "9WUK":
                r["is_crystal"] = "1"
        mut_sum = summarize_packing_rows(mutated)
        self.assertEqual(mut_sum["bg_chains_crystal_aligned"], 508)
        self.assertEqual(mut_sum["n_non_crystal_excluded"], 0)
        self.assertNotEqual(mut_sum["bg_chains_crystal_aligned"], committed["bg_chains_crystal_aligned"])

    def test_freesia_giya01_and_iris_codon_audit_reconcile(self):
        gp = REPO / "MIN-R02" / "genome_pilot"
        man = list(csv.DictReader((gp / "freesia_giya01_scan_manifest.tsv").read_text(encoding="utf-8").splitlines(), delimiter="\t"))
        cands = list(csv.DictReader((gp / "freesia_giya01_cyp736_candidates_msa.tsv").read_text(encoding="utf-8").splitlines(), delimiter="\t"))
        codons = list(csv.DictReader((gp / "iris_preheme_codon_audit.tsv").read_text(encoding="utf-8").splitlines(), delimiter="\t"))
        readme_text = (gp / "README.md").read_text(encoding="utf-8")

        self.assertEqual(len(man), 1)
        m = man[0]
        self.assertEqual(m["tsa_project"], "GIYA01")
        self.assertEqual(m["http_status"], "200")
        self.assertEqual(m["fetch_source"], "live_download")
        self.assertEqual(int(m["n_transcripts"]), 43697)
        self.assertEqual(int(m["n_orfs_ge120aa"]), 27926)
        self.assertEqual(float(m["bitscore_floor"]), 160.0)
        self.assertEqual(int(m["n_union_ge_bitscore_floor"]), 31)
        self.assertEqual(int(m["n_hits_ge55pct_BcIFS"]), 0)
        self.assertEqual(int(m["n_msa_verified_S456_EXXR_C464"]), 0)
        self.assertEqual(int(m["n_audit_candidates"]), len(cands))
        self.assertEqual(len(cands), 2)
        for r in cands:
            self.assertEqual(r["evidence_tier"], "H")
            self.assertLess(float(r["blosum62_pct_id_BcIFS"]), 55.0)
            self.assertEqual(int(r["msa_s456_verified"]), 0)
            self.assertEqual(r["msa_S456"], "P")

        # 5-species Iris pre-heme codon audit reconciliation
        self.assertEqual(len(codons), 7)
        self.assertTrue(all(r["http_status"] == "200" for r in codons))
        by_acc = {r["accession"]: r for r in codons}
        for s456_acc in ("GGPC01011939.1", "GKDR01011500.1", "GKDS01005134.1", "GJFB01046870.1", "GIQU01046142.1"):
            self.assertEqual(by_acc[s456_acc]["preheme_codon"], "TCC")
            self.assertEqual(by_acc[s456_acc]["preheme_aa"], "S")
        self.assertEqual(by_acc["GKZS01012359.1"]["preheme_codon"], "NA")
        self.assertIn("TRINITY_DN21936_c0_g1", by_acc["GKZS01012359.1"]["fasta_header"])
        self.assertEqual(by_acc["GKZS01012360.1"]["preheme_codon"], "TAT")
        self.assertEqual(by_acc["GKZS01012360.1"]["preheme_aa"], "Y")
        self.assertIn("TRINITY_DN21936_c0_g2", by_acc["GKZS01012360.1"]["fasta_header"])

        # README reconciliation
        self.assertIn("2-nucleotide codon difference (`TCC` vs. `TAT`)", readme_text)
        self.assertIn("`47.34%` id / `60.08%` qcov", readme_text)
        self.assertIn("`45.58%` id / `42.56%` qcov", readme_text)

        # Unit test + negative control on audit_iris_preheme_codons.extract_heme_codon_window
        mod = _load_module(gp / "audit_iris_preheme_codons.py", "audit_iris_preheme_codons")
        fwd = mod.extract_heme_codon_window("AAATCCTTCGGCTCCGGCAGGAGGATCTGCATAGGGTTT")
        self.assertEqual((fwd["strand_frame"], fwd["preheme_codon"], fwd["preheme_aa"]), ("+1", "TCC", "S"))
        rc_nt = "AAATCCTTCGGCTCCGGCAGGAGGATCTGCATAGGGTTT".translate(mod.REVCOMP)[::-1]
        rev = mod.extract_heme_codon_window(rc_nt)
        self.assertEqual((rev["strand_frame"][0], rev["preheme_codon"], rev["preheme_aa"]), ("-", "TCC", "S"))
        none_res = mod.extract_heme_codon_window("ATG" * 30)
        self.assertEqual(none_res["preheme_codon"], "NA")

    def test_rice_385_msa_audit_reconciles_denominators_and_cross_tables(self):
        pv = REPO / "PHASE-V"
        audit_path = pv / "rice_385_msa_audit.tsv"
        man_path = pv / "rice_385_retrieval_manifest.tsv"
        lvt_path = pv / "rice-lvt-audit.tsv"
        screen_path = REPO / "NEXT-E" / "results" / "rice_cypome_anchor_screen.tsv"
        readme_text = (pv / "rice-audit.md").read_text(encoding="utf-8")

        rows = list(csv.DictReader(audit_path.read_text(encoding="utf-8").splitlines(), delimiter="\t"))
        man = list(csv.DictReader(man_path.read_text(encoding="utf-8").splitlines(), delimiter="\t"))
        lvt_rows = list(csv.DictReader(lvt_path.read_text(encoding="utf-8").splitlines(), delimiter="\t"))
        screen_rows = list(csv.DictReader(screen_path.read_text(encoding="utf-8").splitlines(), delimiter="\t"))

        self.assertEqual(len(man), 1)
        m = man[0]
        self.assertEqual(m["uniprot_http_status"], "200")
        self.assertEqual(m["rcsb_5ylw_http_status"], "200")
        self.assertEqual(int(m["bcifs_T507_equals_5ylw_A480"]), 1)
        self.assertEqual(m["stability_204_exxr8_matches"], "204/204")
        # Cryptographic SHA-256 reconciliation of output TSV against manifest
        actual_sha12 = hashlib.sha256(audit_path.read_bytes()).hexdigest()[:12]
        self.assertEqual(actual_sha12, m["output_tsv_sha256_12"])

        self.assertEqual(len(rows), 385)
        in_204 = [r for r in rows if int(r["in_next_e_204"]) == 1]
        excl_181 = [r for r in rows if int(r["in_next_e_204"]) == 0]
        self.assertEqual(len(in_204), 204)
        self.assertEqual(len(excl_181), 181)
        # Exact accession set parity against NEXT-E/results/rice_cypome_anchor_screen.tsv
        self.assertEqual({r["accession"] for r in in_204}, {r["accession"] for r in screen_rows})
        # Exclusion reason partition invariant
        self.assertTrue(all(r["exclusion_reason"] == "" for r in in_204))
        self.assertTrue(all(r["exclusion_reason"] != "" for r in excl_181))

        # Denominator & motif counts
        self.assertEqual(sum(int(r["msa_exxr_verified"]) for r in rows), 314)
        self.assertEqual(sum(int(r["msa_exxr_verified"]) for r in in_204), 202)
        self.assertEqual(sum(int(r["msa_exxr_verified"]) for r in excl_181), 112)
        self.assertEqual(sum(int(r["triad_evaluable"]) for r in rows), 293)
        self.assertEqual(sum(int(r["triad_evaluable"]) for r in in_204), 198)
        self.assertEqual(sum(int(r["triad_evaluable"]) for r in excl_181), 95)
        self.assertEqual(sum(int(r["verified_LVT_triad"]) for r in rows), 0)
        self.assertEqual(sum(int(r["verified_exxr_plus8_L"]) for r in rows), 18)
        self.assertEqual(sum(int(r["verified_exxr_plus8_L"]) for r in in_204), 10)
        self.assertEqual(sum(int(r["verified_exxr_plus8_L"]) for r in excl_181), 8)

        # Unique locus count (16 unique loci across the 18 EXXR+8=L accessions; 9 in 204)
        def _locus(r):
            mm = re.search(r"Os\d+g\d+", r["gene_names"])
            return mm.group(0) if mm else r["accession"]

        l_rows = [r for r in rows if int(r["verified_exxr_plus8_L"]) == 1]
        self.assertEqual(len({_locus(r) for r in l_rows}), 16)
        self.assertEqual(len({_locus(r) for r in l_rows if int(r["in_next_e_204"]) == 1}), 9)

        # Pre-heme S456 breakdown (EXXR+C464=C vs any C464=C)
        c464_exxr = Counter(r["msa_preheme_S456"] for r in rows if int(r["msa_exxr_verified"]) == 1 and r["msa_axial_C464"] == "C")
        self.assertEqual(sum(c464_exxr.values()), 301)
        self.assertEqual((c464_exxr["P"], c464_exxr["A"], c464_exxr["S"], c464_exxr["V"]), (217, 35, 24, 16))
        self.assertEqual(sum(int(r["verified_preheme_S456"]) for r in rows), 24)
        self.assertEqual(sum(int(r["c464_preheme_S456_any"]) for r in rows), 25)
        no_exxr_s456 = [r["accession"] for r in rows if int(r["c464_preheme_S456_any"]) == 1 and int(r["verified_preheme_S456"]) == 0]
        self.assertEqual(no_exxr_s456, ["Q0DRM0"])

        # Cross-table parity with PHASE-V/rice-lvt-audit.tsv (all 8 EXXR-verified hits present; A0A0N7KM29 unverified)
        by_acc = {r["accession"]: r for r in rows}
        for lr in lvt_rows:
            acc = lr["accession"]
            if acc == "A0A0N7KM29":
                self.assertEqual(int(by_acc[acc]["msa_exxr_verified"]), 0)
            else:
                self.assertEqual(int(by_acc[acc]["verified_exxr_plus8_L"]), 1)
                self.assertEqual(by_acc[acc]["msa_k_exxr"], lr["msa_khelix_exxr"])
        # Documented A0A0P0V5J5 direct pyfamsa SRS6 = Q (vs pairwise L in rice-lvt-audit.tsv)
        self.assertEqual(by_acc["A0A0P0V5J5"]["msa_srs6_T507"], "Q")

        # Reconcile PHASE-V/rice-audit.md prose
        self.assertIn("`0/293` evaluable (`198` in `204` + `95` in `181`) and `0/385` total", readme_text)
        self.assertIn("`18/385` entries (`16` unique loci)", readme_text)
        self.assertIn("`24` `S`", readme_text)
        self.assertIn("`Q0DRM0`", readme_text)

        # Planted-defect negative control: mutating 1 byte of audit TSV breaks SHA-256 manifest match
        tampered = audit_path.read_bytes().replace(b"\t0\tH\n", b"\t1\tH\n", 1)
        self.assertNotEqual(hashlib.sha256(tampered).hexdigest()[:12], m["output_tsv_sha256_12"])


if __name__ == "__main__":
    unittest.main()
