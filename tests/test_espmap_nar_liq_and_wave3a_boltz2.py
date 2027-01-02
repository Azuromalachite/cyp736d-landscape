"""Offline verification for ACT espmap (2S)-naringenin vs (2S)-liquiritigenin and COFOLD Wave 3A 32-fold Boltz-2."""
from __future__ import annotations

import json
import pathlib
import statistics
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
ACT_NAR_LIQ = ROOT / "ACT" / "espmap_nar_vs_liq"
COF_W3A = ROOT / "COFOLD" / "wave3a_boltz2_32fold"
FORBIDDEN = ("/home/", "austintw", "WS2", "foldometry", "C:\\Users")


class TestEspmapNarLiqAndWave3ABoltz2(unittest.TestCase):
    def test_act_espmap_nar_vs_liq_and_opsec(self) -> None:
        files = [
            ACT_NAR_LIQ / "compare_sites.json",
            ACT_NAR_LIQ / "2S_naringenin_ensemble.json",
            ACT_NAR_LIQ / "2S_liquiritigenin_ensemble.json",
            ACT_NAR_LIQ / "nar_vs_liq_compare.json",
        ]
        for fp in files:
            raw = fp.read_text(encoding="utf-8")
            for bad in FORBIDDEN:
                self.assertNotIn(bad, raw, f"OPSEC leak {bad!r} in {fp.name}")

        nar = json.loads((ACT_NAR_LIQ / "2S_naringenin_ensemble.json").read_text(encoding="utf-8"))
        liq = json.loads((ACT_NAR_LIQ / "2S_liquiritigenin_ensemble.json").read_text(encoding="utf-8"))
        cmp_rec = json.loads((ACT_NAR_LIQ / "nar_vs_liq_compare.json").read_text(encoding="utf-8"))

        for ens, expected_sub in ((nar, "2S_naringenin"), (liq, "2S_liquiritigenin")):
            self.assertEqual(ens["schema"], "espmap.ensemble/1")
            self.assertEqual(ens["subject"], expected_sub)
            self.assertEqual(ens["k_obtained"], 3)
            self.assertEqual(len(ens["excluded"]), 0)
            self.assertTrue(ens["validity"]["members"])
            self.assertTrue(ens["validity"]["unbiased"])

        self.assertEqual(cmp_rec["schema"], "espmap.compare/1")
        self.assertIn("NOT_CONVERGED", cmp_rec["flags"])

        vmin = cmp_rec["global_extrema"]["V_min_kcal_mol"]
        self.assertLess(vmin["delta_mean"], -8.0)
        self.assertAlmostEqual(vmin["sign_consistency"], 1.0, places=6)

        sites = {s["name"]: s for s in cmp_rec["sites"]}
        self.assertEqual(len(sites), 11)

        # Conformer-invariant shifts exceeding U (|delta| > U, sign_consistency == 1.0)
        for nm in ("C4_carbonyl_O", "C4_carbonyl", "C3_methylene"):
            nn = sites[nm]["by_rule"]["nearest_nucleus"]
            self.assertGreater(abs(nn["delta_mean"]), nn["U"], nm)
            self.assertAlmostEqual(nn["sign_consistency"], 1.0, places=6)
            self.assertLess(nn["delta_mean"], 0.0)

        # Migrating B-ring and C4'-OH stay within uncertainty
        for nm in ("B_ring_aromatic", "C4p_phenol_OH"):
            nn = sites[nm]["by_rule"]["nearest_nucleus"]
            self.assertLess(abs(nn["delta_mean"]), nn["U"], nm)

        # C7-OH rotamer spread on liquiritigenin C6/C8
        self.assertGreater(sites["C6_Ar_CH"]["by_rule"]["nearest_nucleus"]["conformational"]["B"]["sd"], 5.0)
        self.assertGreater(sites["C8_Ar_CH"]["by_rule"]["nearest_nucleus"]["conformational"]["B"]["sd"], 5.0)

    def test_cofold_wave3a_boltz2_32fold_and_opsec(self) -> None:
        # COFOLD must remain 0 Python scripts per contracts/studies.json
        self.assertEqual(list(COF_W3A.glob("*.py")), [])

        raw = (COF_W3A / "summary_32fold.json").read_text(encoding="utf-8")
        for bad in FORBIDDEN:
            self.assertNotIn(bad, raw, f"OPSEC leak {bad!r} in summary_32fold.json")

        data = json.loads(raw)
        self.assertEqual(data["evidence_tier"], "M2")
        self.assertEqual(data["n_folds"], 32)
        recs = data["records"]
        self.assertEqual(len(recs), 32)

        # All 32 folds recover canonical Fe-Sgamma and canonical heme-L-helix angle
        for r in recs:
            self.assertGreaterEqual(r["fe_sg_A"], 2.30)
            self.assertLessEqual(r["fe_sg_A"], 2.42)
            self.assertGreaterEqual(r["ang_hem_lhelix_deg"], 65.0)
            self.assertLessEqual(r["ang_hem_lhelix_deg"], 75.0)

        # TYR444 (ifoet_yct) swings outward > 14 A from SG vs SER456/449/430 < 11 A
        yct = [r for r in recs if r["protein"] == "ifoet_yct"]
        sers = [r for r in recs if r["protein"] in ("bcifs_wt", "ipot_sct", "ifoet_sct")]
        self.assertEqual(len(yct), 8)
        self.assertEqual(len(sers), 24)
        self.assertGreater(statistics.median(r["sy456_o_to_sg_A"] for r in yct), 14.5)
        self.assertLess(statistics.median(r["sy456_o_to_sg_A"] for r in sers), 10.7)

        # Holo CIP and regioselectivity coupling: all 10/10 (2S) folds keep Fe-C3 < Fe-C6
        holo = [r for r in recs if r["state"] == "holo_2s_nar"]
        self.assertEqual(len(holo), 16)
        faithful_2s = [r for r in holo if r["c2_cip"] == "S"]
        self.assertEqual(len(faithful_2s), 10)
        for r in faithful_2s:
            self.assertLess(r["fe_c3_A"], r["fe_c6_A"], r["job"])


if __name__ == "__main__":
    unittest.main()
