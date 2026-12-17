"""Offline stdlib verification tests for WS2 Wave 1, Wave 2, 261-taxon ML/ASR, and PEINT results."""

from __future__ import annotations

import csv
import hashlib
import json
import pathlib
import re
import unittest

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
WAVE1_DIR = REPO_ROOT / "MIN-R02" / "genome_pilot" / "wave1_asparagales"
WAVE2_DIR = REPO_ROOT / "MIN-R02" / "genome_pilot" / "wave2_iridaceae_wgs"
ML_DIR = REPO_ROOT / "PHASE-V" / "ml_expanded"
PEINT_DIR = REPO_ROOT / "PHASE-V" / "peint_epistasis"


def _parse_newick_bipartitions(nwk: str) -> tuple[set[str], dict[frozenset[str], tuple[str, float | None]]]:
    s = nwk.strip().rstrip(";")
    pos = 0

    def parse_node() -> dict:
        nonlocal pos
        children = []
        if pos < len(s) and s[pos] == "(":
            pos += 1
            while True:
                children.append(parse_node())
                if pos < len(s) and s[pos] == ",":
                    pos += 1
                elif pos < len(s) and s[pos] == ")":
                    pos += 1
                    break
                else:
                    raise ValueError(f"Malformed Newick at {pos}: {s[pos:pos + 20]!r}")
        m = re.match(r"[^,:();\s]*", s[pos:])
        label = m.group(0) if m else ""
        pos += len(label)
        bl = None
        if pos < len(s) and s[pos] == ":":
            pos += 1
            m2 = re.match(r"[^,:();\s]*", s[pos:])
            tok = m2.group(0) if m2 else ""
            bl = float(tok) if tok else None
            pos += len(tok)
        return {"label": label, "bl": bl, "children": children}

    root = parse_node()
    all_tips: set[str] = set()
    splits: dict[frozenset[str], tuple[str, float | None]] = {}

    def collect(node: dict) -> frozenset[str]:
        if not node["children"]:
            all_tips.add(node["label"])
            return frozenset([node["label"]])
        tips: set[str] = set()
        for ch in node["children"]:
            tips |= collect(ch)
        fs = frozenset(tips)
        splits[fs] = (node["label"], node["bl"])
        return fs

    collect(root)
    return all_tips, splits


class TestWS2AsparagalesMLPeint(unittest.TestCase):
    def test_bundle_sha256_receipts_complete_and_valid(self) -> None:
        sums_path = ML_DIR / "WS2_BUNDLE_SHA256SUMS.txt"
        lines = [ln.strip() for ln in sums_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
        recorded: dict[str, str] = {}
        for line in lines:
            expected_hex, rel_path = line.split(None, 1)
            recorded[rel_path] = expected_hex

        # Verify completeness across all 4 WS2 directories
        actual_files = set()
        for d in (WAVE1_DIR, WAVE2_DIR, ML_DIR, PEINT_DIR):
            for p in d.iterdir():
                if p.is_file() and p.name != "WS2_BUNDLE_SHA256SUMS.txt":
                    actual_files.add(p.relative_to(REPO_ROOT).as_posix())
        self.assertEqual(set(recorded.keys()), actual_files)

        for rel_path, expected_hex in recorded.items():
            raw = (REPO_ROOT / rel_path).read_bytes()
            self.assertNotIn(b"\r\n", raw, f"CRLF detected in {rel_path}")
            self.assertEqual(hashlib.sha256(raw).hexdigest(), expected_hex, f"SHA-256 mismatch for {rel_path}")

    def test_wave1_asparagales_manifest_candidates_and_fasta(self) -> None:
        with (WAVE1_DIR / "asparagales_wave1_manifest.tsv").open(encoding="utf-8") as fh:
            mrows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(mrows), 16)
        self.assertEqual(len({r["species"].split(" (")[0] for r in mrows}), 15)
        self.assertTrue(all(r["http_status"] == "200" for r in mrows))

        with (WAVE1_DIR / "asparagales_wave1_candidates.tsv").open(encoding="utf-8") as fh:
            crows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(crows), 25)
        self.assertTrue(all(r["evidence_tier"] == "H" for r in crows))
        by_acc = {r["transcript_acc"]: r for r in crows}
        self.assertEqual(by_acc["gb|GFBB01022026.1|"]["motif_IH_SRS5_Heme_S6"], "AS|DT|SLF|SCT")
        self.assertEqual(by_acc["GFOB01102989.1"]["motif_IH_SRS5_Heme_S6"], "AS|DT|SLF|TCT")
        self.assertEqual(by_acc["GFHP01031893.1"]["msa_exxr_ok"], "0")
        self.assertEqual(by_acc["GFHQ01000906.1"]["motif_IH_SRS5_Heme_S6"], "AS|DT|ALF|---")

        faa_headers = [
            ln for ln in (WAVE1_DIR / "asparagales_wave1_s456_and_top.fasta").read_text(encoding="utf-8").splitlines()
            if ln.startswith(">")
        ]
        self.assertEqual(len(faa_headers), 22)

    def test_wave2_iridaceae_wgs_reconciliation(self) -> None:
        with (WAVE2_DIR / "iridaceae_wgs_manifest.tsv").open(encoding="utf-8") as fh:
            mrows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(mrows), 8)

        with (WAVE2_DIR / "iridaceae_wgs_cyp736_candidates.tsv").open(encoding="utf-8") as fh:
            crows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(crows), 18)
        self.assertTrue(all(r["evidence_tier"] == "H" for r in crows))

        # Reconcile per-assembly counts between manifest and candidates TSV
        for mr in mrows:
            acc = mr["accession"]
            sub = [r for r in crows if r["accession"] == acc]
            self.assertEqual(len(sub), int(mr["cyp736_loci"]))
            self.assertEqual(sum(1 for r in sub if r["S456"] == "S"), int(mr["s456_loci"]))
            self.assertEqual(sum(1 for r in sub if r["V326"] == "V" and r["F327"] == "F"), int(mr["vf_loci"]))
            self.assertEqual(sum(1 for r in sub if r["L391"] == "L" and r["V394"] == "V" and r["I395"] == "I"), int(mr["lvi_loci"]))

        by_id = {r["locus_id"]: r for r in crows}
        self.assertEqual(by_id["WGS_GCA_051016665.1_12"]["motif"], "AS|DT|SLF|SCT")
        self.assertAlmostEqual(float(by_id["WGS_GCA_051016665.1_12"]["slf_pid"]), 85.22, places=2)
        self.assertEqual(by_id["WGS_GCA_056523705.1_07"]["motif"], "AS|DT|SLF|SCT")
        self.assertEqual(by_id["WGS_GCA_051253715.1_02"]["motif"], "AS|DT|SLF|TCT")
        self.assertEqual(by_id["WGS_GCA_966184185.1_26"]["motif"], "AS|DP|SLF|PCT")
        self.assertEqual(by_id["WGS_GCA_036927545.1_03"]["frameshifts"], "1")
        self.assertEqual(by_id["WGS_GCA_036927545.1_12"]["motif"], "VF|DT|LVI|YCT")
        self.assertEqual(by_id["WGS_GCA_036927545.1_13"]["motif"], "VF|DT|LVI|YCT")

        faa_ids = [
            ln[1:].split()[0]
            for ln in (WAVE2_DIR / "iridaceae_wgs_cyp736_candidates.faa").read_text(encoding="utf-8").splitlines()
            if ln.startswith(">")
        ]
        self.assertEqual(faa_ids, [r["locus_id"] for r in crows])

    def test_expanded_ml_unrooted_bipartitions_asr_and_svg(self) -> None:
        fasta_headers = [
            ln for ln in (ML_DIR / "expanded_combined.fasta").read_text(encoding="utf-8").splitlines()
            if ln.startswith(">")
        ]
        self.assertEqual(len(fasta_headers), 261)

        iq = (ML_DIR / "ml_expanded.iqtree").read_text(encoding="utf-8")
        self.assertIn("IQ-TREE 3.1.4", iq)
        self.assertIn("Model of substitution: Q.PLANT+I+R7", iq)
        self.assertIn("Log-likelihood of the tree: -95260.0051", iq)

        # Verify exact unrooted bipartition supports directly (immune to rerooting label-shift bugs)
        all_tips, splits = _parse_newick_bipartitions((ML_DIR / "ml_expanded.treefile").read_text(encoding="utf-8"))
        self.assertEqual(len(all_tips), 261)
        self.assertTrue((ML_DIR / "ml_expanded.contree").read_text(encoding="utf-8").strip().endswith(";"))

        def split_label(clade: set[str]) -> str:
            t = frozenset(clade)
            comp = frozenset(all_tips - t)
            if t in splits:
                return splits[t][0]
            if comp in splits:
                return splits[comp][0]
            self.fail(f"Clade of size {len(clade)} is not monophyletic in ml_expanded.treefile")

        c_iris_d = {x for x in all_tips if x in {"WYV92565.1", "A0AAX6DNM9", "A0AAX6DNI0", "TSA_GIQU01046142.1", "TSA_GKZS01012360.1", "TSA_GJFB01046870.1"} or "036927545.1_12" in x}
        c_limniris = {x for x in all_tips if x == "TSA_GKZS01012360.1" or "036927545.1_12" in x}
        c_iris_slf = {x for x in all_tips if x in {"TSA_GGPC01006300.1", "TSA_GJFB01010591.1", "TSA_GJFB01043336.1", "TSA_GIQU01019354.1"} or "036927545.1_03" in x}
        c_tig_slf = {x for x in all_tips if any(k in x for k in ("Eleutherine", "Nemastylis", "Herbertia"))}
        c_crocus = {x for x in all_tips if "Crocus" in x}
        c_asp = {"ONK66679.1", "XP_020270790.1"}

        self.assertEqual(split_label(c_iris_d | c_iris_slf | c_tig_slf | c_crocus | c_asp), "Node7/98.4/100")
        self.assertEqual(split_label(c_iris_d), "Node6/100/100")
        self.assertEqual(split_label(c_iris_d - c_limniris), "Node5/67.6/99")
        self.assertEqual(split_label({"WYV92565.1", "TSA_GJFB01046870.1"}), "Node2/94.5/100")
        self.assertEqual(split_label(c_limniris), "Node259/99.7/100")
        self.assertEqual(split_label(c_asp | c_iris_slf | c_tig_slf | c_crocus), "Node249/90.3/100")
        self.assertEqual(split_label(c_iris_slf | c_tig_slf | c_crocus), "Node251/99.7/100")
        self.assertEqual(split_label(c_iris_slf | c_tig_slf), "Node252/97.9/100")
        self.assertEqual(split_label(c_tig_slf), "Node257/99.9/100")
        self.assertEqual(split_label({"Q43147", "Q05047"}), "Node29/99.5/100")

        # Verify focal ASR table (9 nodes x 12 sites = 108 rows)
        asr = {}
        with (ML_DIR / "ml_expanded_focal_asr.tsv").open(encoding="utf-8") as fh:
            asr_rows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(asr_rows), 108)
        self.assertTrue(all(r["evidence_tier"] == "H" for r in asr_rows))
        for r in asr_rows:
            asr[(r["node_id"], int(r["bcifs_site"]))] = (r["map_state"], float(r["map_pp"]))
        self.assertEqual(asr[("Node6", 222)][0], "M")
        self.assertAlmostEqual(asr[("Node6", 456)][1], 0.989, places=3)
        self.assertEqual(asr[("Node6", 395)][0], "I")
        self.assertLess(asr[("Node6", 395)][1], 0.50)
        self.assertEqual(asr[("Node251", 456)][0], "S")
        self.assertGreater(asr[("Node251", 456)][1], 0.99)
        self.assertEqual(asr[("Node5", 222)][0], "L")
        self.assertEqual(asr[("Node5", 456)][0], "S")
        self.assertEqual(asr[("Node259", 456)][0], "Y")
        self.assertGreater(asr[("Node259", 456)][1], 0.999)

        # Recompute match_of_12 directly from committed residue columns
        sites = [222, 322, 326, 327, 329, 330, 391, 394, 395, 456, 464, 507]
        with (ML_DIR / "ml_expanded_12landmarks.tsv").open(encoding="utf-8") as fh:
            lrows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(lrows), 14)
        self.assertTrue(all(r["evidence_tier"] == "H" for r in lrows))
        bc_row = next(r for r in lrows if r["label"] == "BcIFS_I_domestica")
        bc_ref = [bc_row[f"Bc_{s}"] for s in sites]
        for r in lrows:
            recomputed = sum(1 for s, ref_aa in zip(sites, bc_ref) if r[f"Bc_{s}"] == ref_aa)
            self.assertEqual(recomputed, int(r["match_of_12"]), f"Match mismatch for {r['label']}")

        # Verify deterministic SVG output
        svg_txt = (ML_DIR / "bcifs_12landmark_matrix.svg").read_text(encoding="utf-8")
        self.assertNotIn("<dc:date>", svg_txt)
        self.assertIn("-7.6 to -8.6 nats vs. P456", svg_txt)

    def test_peint_and_esm2_summary(self) -> None:
        data = json.loads((PEINT_DIR / "peint_epistasis_summary.json").read_text(encoding="utf-8"))
        for ckpt in ("peint.ckpt", "vep.ckpt"):
            for t_str in ("0.1", "0.3", "0.5", "1.0"):
                dd = data["epistasis_2x2"][ckpt][t_str]["dd_epistasis_S_minus_P"]
                self.assertGreaterEqual(dd, 0.0001)
                self.assertLessEqual(dd, 0.0002)

        # Verify directed cycle asymmetry documented in PHASE-V/README.md
        p_t01 = data["epistasis_2x2"]["peint.ckpt"]["0.1"]
        self.assertAlmostEqual(p_t01["d_PtoS_on_step2"] - p_t01["d_PtoS_on_anc"], 0.0008, places=4)
        v_t05 = data["epistasis_2x2"]["vep.ckpt"]["0.5"]
        self.assertAlmostEqual(v_t05["d_PtoS_on_step2"] - v_t05["d_PtoS_on_anc"], -0.0007, places=4)

        # Verify ESM-2 150M ranks and deltas vs P456
        esm = data["site456_scan"]["esm2_150m_masked_marginal"]
        for sp in ("BcIFS_WT", "Imac_Step2_Y", "Eleuth_Step1_S", "Crocus_P456"):
            deltas = esm[sp]["deltas"]
            ranked = [aa for aa, _ in sorted(deltas.items(), key=lambda kv: kv[1], reverse=True)]
            self.assertEqual(ranked[0], "P")
            self.assertIn(ranked.index("Y") + 1, (15, 16))
            y_vs_p = deltas["Y"] - deltas["P"]
            self.assertLessEqual(y_vs_p, -7.60)
            self.assertGreaterEqual(y_vs_p, -8.70)

        # Verify PEINT/VEP WT-retention contrast on Imac_Step2_Y
        self.assertEqual(data["site456_scan"]["peint.ckpt"]["Imac_Step2_Y"]["top6"][0][0], "Y")
        self.assertEqual(data["site456_scan"]["vep.ckpt"]["Imac_Step2_Y"]["top6"][1][0], "Y")


if __name__ == "__main__":
    unittest.main()
