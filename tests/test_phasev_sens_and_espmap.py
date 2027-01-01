"""Offline scientific verification for PHASE-V 7-regime sensitivity and ACT espmap DFT panel."""
from __future__ import annotations

import json
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
SENS_DIR = ROOT / "PHASE-V" / "ml_expanded" / "sensitivity"
ESP_DIR = ROOT / "ACT" / "espmap_cyp736d_panel"


class TestPhaseVSensitivityAndEspmapPanel(unittest.TestCase):
    def test_phasev_7regime_sensitivity_and_opsec(self) -> None:
        raw_sum = (SENS_DIR / "sensitivity_summary.json").read_text(encoding="utf-8")
        raw_asr = (SENS_DIR / "s456_asr_sensitivity.json").read_text(encoding="utf-8")
        for forbidden in ("/home/", "austintw", "WS2", "foldometry"):
            self.assertNotIn(forbidden, raw_sum)
            self.assertNotIn(forbidden, raw_asr)

        summary = json.loads(raw_sum)
        rows = json.loads(raw_asr)
        self.assertEqual(len(summary["runs"]), 7)
        self.assertEqual(len(rows), 7)

        by_run = {r["run"]: r for r in rows}
        self.assertEqual(
            set(by_run),
            {"trim_catcore", "trim_catcore_mfp", "trim_gap30", "clust_90", "clust_70", "clust_50", "clust_40"},
        )
        self.assertEqual(by_run["trim_catcore_mfp"]["model"], "Q.PLANT+I+R6")

        for r in rows:
            asp = r["Asparagales_CYP736_MRCA"]
            iris = r["Iris_CYP736D_MRCA"]
            lim = r["Iris_Limniris_Y456_MRCA"]
            self.assertEqual(asp["support"], "100/100")
            self.assertEqual(asp["map_state"], "S")
            self.assertGreater(asp["p_S"], 0.93)
            self.assertEqual(iris["map_state"], "S")
            self.assertGreater(iris["p_S"], 0.985)
            self.assertEqual(lim["map_state"], "Y")
            self.assertGreater(lim["p_Y"], 0.999)

        for trim_run in ("trim_catcore", "trim_catcore_mfp", "trim_gap30"):
            self.assertGreater(by_run[trim_run]["Asparagales_CYP736_MRCA"]["p_S"], 0.989)

    def test_act_espmap_5ligand_dft_panel_and_opsec(self) -> None:
        raw = (ESP_DIR / "espmap_cyp736d_summary.json").read_text(encoding="utf-8")
        for forbidden in ("/home/", "austintw", "WS2", "foldometry"):
            self.assertNotIn(forbidden, raw)

        data = json.loads(raw)
        self.assertEqual(data["evidence_tier"], "M2")
        ligs = {x["slug"]: x for x in data["ligands"]}
        self.assertEqual(
            set(ligs),
            {"2S_naringenin", "2R_naringenin", "2_hydroxyisoflavanone", "genistein", "6_hydroxynaringenin"},
        )
        for rec in ligs.values():
            r = rec["results"]
            self.assertTrue(r["surface_valid"])
            self.assertTrue(r["surface_closed"])
            self.assertEqual(r["surface_genus"], 0)
            self.assertEqual(r["open_edges"], 0)
            self.assertEqual(r["nonmanifold_edges"], 0)
            self.assertEqual(rec["settings"]["basis"], "def2-tzvp")
            self.assertEqual(rec["settings"]["iso"], 0.002)

        # Enantiomer symmetry calibration: (2S) vs (2R)-naringenin
        s2 = ligs["2S_naringenin"]["results"]
        r2 = ligs["2R_naringenin"]["results"]
        self.assertLess(abs(s2["e_tot_Ha"] - r2["e_tot_Ha"]) * 627.509, 0.02)
        self.assertAlmostEqual(s2["dipole_D"], r2["dipole_D"], places=3)
        self.assertAlmostEqual(s2["area_A2"], r2["area_A2"], places=2)

        # Physical contrasts: 2-hydroxyisoflavanone deepest V_min & highest sigma2_tot;
        # genistein lowest dipole; 6-hydroxynaringenin flattest sigma2_tot & highest HOMO
        hi = ligs["2_hydroxyisoflavanone"]["results"]
        gen = ligs["genistein"]["results"]
        oh6 = ligs["6_hydroxynaringenin"]["results"]
        self.assertLess(hi["V_min_kcal_mol"], s2["V_min_kcal_mol"])
        self.assertGreater(hi["sigma2_tot_kcal2_mol2"], s2["sigma2_tot_kcal2_mol2"])
        self.assertLess(gen["dipole_D"], 1.5)
        self.assertLess(oh6["sigma2_tot_kcal2_mol2"], s2["sigma2_tot_kcal2_mol2"])
        self.assertGreater(oh6["homo_eV"], s2["homo_eV"])


if __name__ == "__main__":
    unittest.main()
