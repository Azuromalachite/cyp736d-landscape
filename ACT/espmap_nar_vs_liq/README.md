# Multi-Conformer `espmap 0.3.2` Comparison: `(2S)`-Naringenin vs. `(2S)`-Liquiritigenin (`M2`)

## Plain Summary

Comparing `(2S)`-naringenin (`5,7,4'-trihydroxyflavanone`) against `(2S)`-liquiritigenin (`7,4'-dihydroxyflavanone`, lacking `C5–OH`) using **`espmap 0.3.2`** native conformer ensembles (`B3LYP/def2-TZVP --density-fit`, `ρ = 0.002`, `ETKDGv3`/`MMFF94s` deduplicated at `0.35 Å`, `k = 3` distinct conformers obtained per molecule out of `100` embedded, `0` excluded, `unbiased: true`) separates **conformer-invariant electrostatic shifts** from **rotamer-confounded artefacts**:

- **Global `V_min` deepens by `−8.26 kcal/mol` when `C5–OH` is removed:** `(2S)`-naringenin `−35.11 ± 0.15 kcal/mol` vs. `(2S)`-liquiritigenin `−43.37 ± 0.62 kcal/mol` (`U = 1.28 kcal/mol`, `100%` sign consistency across all `9/9` conformer pairs), reflecting loss of the intramolecular `C5–OH···O=C4` hydrogen bond.
- **Conformer-invariant site contrasts (`|Δ| > U` and `sign_consistency = 1.00`, `Δ = Liquiritigenin − Naringenin`):**
  - `C4_carbonyl_O`: `−20.73 ± 0.26` → `−31.11 ± 0.11 kcal/mol` (**`Δ = −10.38`**, `U = 1.64`)
  - `C4_carbonyl`: `−15.89 ± 1.32` → `−26.54 ± 1.02 kcal/mol` (**`Δ = −10.65`**, `U = 3.79`)
  - `C3_methylene` *(IFS H-abstraction site)*: `+15.66 ± 1.22` → `+11.69 ± 1.43 kcal/mol` (**`Δ = −3.97`**, `U = 3.84`)
- **Migrating B-ring invariance:** `B_ring_aromatic` (`Δ = −0.88`, `U = 2.64`) and `C4p_phenol_OH` (`Δ = −0.62`, `U = 1.45`) stay electrostatically invariant across both substrates and conformers.
- **A-ring `C6`/`C8` rotamer trap caught by multi-conformer uncertainty:** In `(2S)`-liquiritigenin, `C7–OH` rotamer flips drive `sd` to `6.01 kcal/mol` at `C6_Ar_CH` (`U = 12.79`) and `5.29 kcal/mol` at `C8_Ar_CH` (`U = 10.83`), showing that single-conformer ESP comparisons at `C6`/`C8` are unreliable.

> **Evidence Governance (`M2`):** Vacuum gas-phase DFT (`B3LYP/def2-TZVP`, density fitting) on MMFF94s conformer geometries (`evidence_tier = M2`). `espmap compare` flags `NOT_CONVERGED` under `espmap-0.3-provisional` because only `k = 3` distinct conformers survive `0.35 Å` deduplication and the `C7–OH` rotamer shifts `C6`/`C8` on member `conf_02`; therefore all sites carry `resolved: false` under the strict formal convergence gate while reporting exact per-member values, `U`, and pair sign consistency in [`nar_vs_liq_compare.json`](nar_vs_liq_compare.json).

## Site-by-Site Summary (`nearest_nucleus`, `kcal/mol`)

| Site | `(2S)`-Naringenin (`A`, `n = 3`) | `(2S)`-Liquiritigenin (`B`, `n = 3`) | `Δ (B − A)` | `|partition|` | `U` | Sign | `|Δ| > U` |
|---|---:|---:|---:|---:|---:|---:|:---:|
| `C4_carbonyl_O` | `−20.73 ± 0.26` | `−31.11 ± 0.11` | **`−10.38`** | `1.07` | `1.64` | `1.00` | Yes |
| `C4_carbonyl` | `−15.89 ± 1.32` | `−26.54 ± 1.02` | **`−10.65`** | `0.45` | `3.79` | `1.00` | Yes |
| `C3_methylene` | `+15.66 ± 1.22` | `+11.69 ± 1.43` | **`−3.97`** | `0.07` | `3.84` | `1.00` | Yes |
| `C2_chiral` | `+17.73 ± 0.66` | `+16.05 ± 0.77` | `−1.68` | `0.11` | `2.14` | `1.00` | No |
| `B_ring_aromatic` | `+6.56 ± 0.96` | `+5.67 ± 0.90` | `−0.88` | `0.00` | `2.64` | `0.78` | No |
| `C4p_phenol_OH` | `+7.77 ± 0.60` | `+7.16 ± 0.37` | `−0.62` | `0.04` | `1.45` | `0.78` | No |
| `O1_pyranone` | `−11.95 ± 1.29` | `−11.43 ± 2.50` | `+0.52` | `0.09` | `5.71` | `0.67` | No |
| `C7_phenol_OH` | `+8.26 ± 0.38` | `+9.39 ± 0.61` | `+1.12` | `0.05` | `1.48` | `1.00` | No |
| `C6_Ar_CH` | `+6.42 ± 0.68` | `+5.55 ± 6.01` | `−0.87` | `0.69` | `12.79` | `0.67` | No |
| `C8_Ar_CH` | `−0.04 ± 0.39` | `+8.01 ± 5.29` | `+8.05` | `0.22` | `10.83` | `1.00` | No |
| `C5_carbon` | `−2.58 ± 1.05` | `−6.76 ± 1.31` | `−4.18` | `3.65` | `7.00` | `1.00` | No |

## Files

- [`compare_sites.json`](compare_sites.json): 11-site homologous atom-map correspondence specification.
- [`2S_naringenin_ensemble.json`](2S_naringenin_ensemble.json): `espmap.ensemble/1` record (`k = 3`, `B3LYP/def2-TZVP`, `ρ = 0.002`).
- [`2S_liquiritigenin_ensemble.json`](2S_liquiritigenin_ensemble.json): `espmap.ensemble/1` record (`k = 3`, `B3LYP/def2-TZVP`, `ρ = 0.002`).
- [`nar_vs_liq_compare.json`](nar_vs_liq_compare.json): `espmap.compare/1` paired comparison record.
