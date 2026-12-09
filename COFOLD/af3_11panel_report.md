# AlphaFold 3 Server 11-Structure Holo-Panel (`+ CCD_HEM`) — Global-Core & Pocket Audit (`M2`)

> **Evidence Disclosure & Alignment Frame Crosswalk (`M2`):**
> - All 11 AlphaFold 3 Server models (`+ CCD_HEM`, PDB Chemical Component Dictionary heme b) are **`M2` computational models** benchmarked against experimental crystal references `PDB 5YLW` Chain A (canonical plant P450, `E1`) and `PDB 8E83` Chain A (`MtCYP93C20` displaced-heme outlier, `E1`).
> - **Frame difference vs. [`STR-R03/README.md`](../STR-R03/README.md):** Table 1 below reports **`model_0` values** under a **trimmed global catalytic-core Cα superposition** (`108–164` Cα atoms, `gemmi.calculate_superposition` with 3 trim cycles at `2.0 Å`) and the **4-atom porphyrin `N₄` plane** (`fe_oop_A` distal-positive). For the **canonical 55-model (`11 × 5`) 5-model medians** under `STR-R02`'s **16-residue local proximal core (`Cys-2..Cys+13`)** and **24-atom porphyrin macrocycle plane**, see [`STR-R03/af3_heme_panel_metrics.csv`](../STR-R03/af3_heme_panel_metrics.csv) and [`STR-R03/README.md`](../STR-R03/README.md).
> - **Template caveat ([`STR-R03/template_manifest.tsv`](../STR-R03/template_manifest.tsv)):** All 11 AF3 Server jobs retrieved **`5YLW`, `6VBY`, and `6B82`** as templates 1–3 (and **zero** retrieved `8E83`), so AF3's canonical fold is **not template-free**.
> - **Species key:** `Bc` = *Iris domestica*, `Mt` = *Medicago truncatula*, `Ge` = *Glycyrrhiza echinata*, `Cs` = *Camellia sinensis*, `Vr` = *Vitis riparia*, `Pg` = *Picea glauca* (white spruce), `Sa` = *Sorbus aucuparia*, `Aa` = *Artemisia annua*; `B4H` = biphenyl-4-hydroxylase; `IFS` = isoflavone synthase.

---

## 1. Global-Core Alignment & Disorder Summary (`model_0`, Global Cα Fit, `M2`)

| # | Job (`+ CCD_HEM`) | Len | `ipTM` | `pTM` (`m0` / 5-mod med.) | Disordered (`m0`) | `Fe–Sγ` (`m0` / med., Å) | Tilt vs `5YLW` (°) | Prox. Loop vs `5YLW` (Å) | Tilt vs `8E83` (°) | Prox. Loop vs `8E83` (Å) | Core Cα vs `BcIFS` WT (Å) |
| ---: | --- | ---: | ---: | :---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: |
| 1 | `bcifs_wyv92565_hem` (full WT) | 531 | 0.93 | 0.85 / 0.85 | 0.11 | 2.18 / 2.21 | 4.55 | 1.18 | 52.68 | 11.84 | 0.000 |
| 2 | `bcifs_43_525_hem` (`ΔN42/ΔC6`) | 483 | 0.92 | 0.91 / 0.91 | 0.01 | 2.23 / 2.22 | 5.65 | 1.44 | 53.72 | 11.91 | 0.501 |
| 3 | `bcifs_43_525_deltaloop279_289_hem` | 472 | 0.92 | 0.93 / 0.92 | 0.00 | 2.33 / 2.33 | 5.34 | 1.48 | 54.53 | 11.92 | 0.747 |
| 4 | `bcifs_s456p_i465p_hem` (motif reversion) | 531 | 0.93 | 0.85 / 0.84 | 0.11 | 2.17 / 2.14 | 4.97 | 1.16 | 51.02 | 11.57 | 0.499 |
| 5 | `mtcyp93c20_a0a072umr6_hem` (`A0A072UMR6`, 99.8% core id to `8E83`) | 522 | 0.96 | 0.90 / 0.90 | 0.02 | 2.21 / 2.22 | 4.54 | 0.78 | 46.51 | 11.49 | 1.059 |
| 6 | `gecyp93c2_q9sxs3_hem` (legume IFS) | 523 | 0.96 | 0.90 / 0.89 | 0.02 | 2.20 / 2.21 | 5.82 | 0.84 | 45.86 | 11.46 | 1.061 |
| 7 | `cscyp736_a0a4s4e4q8_hem` (`49.3%` global id to `BcIFS`) | 503 | 0.96 | 0.90 / 0.90 | 0.04 | 2.24 / 2.21 | 6.07 | 0.59 | 51.01 | 12.08 | 0.896 |
| 8 | `vrcyp736_upi00155a06c3_hem` (`XP_034690251`, top UniParc hit) | 498 | 0.96 | 0.91 / 0.91 | 0.02 | 2.26 / 2.21 | 5.09 | 0.49 | 53.39 | 11.83 | 0.835 |
| 9 | `pgcyp736b6_a0a0g7zp13_hem` (*Picea glauca*; `Ser435` = `BcIFS Ser456` equiv.) | 512 | 0.96 | 0.88 / 0.88 | 0.03 | 2.22 / 2.22 | 4.77 | 0.89 | 48.68 | 11.62 | 0.904 |
| 10 | `sacyp736a107_ahn09742_hem` (biphenyl-4-hydroxylase) | 499 | 0.95 | 0.90 / 0.91 | 0.04 | 2.25 / 2.24 | 6.97 | 0.65 | 48.05 | 11.80 | 0.876 |
| 11 | `aacyp71av1_q1ps23_hem` (`CYP71AV1` amorphadiene oxidase) | 495 | 0.96 | 0.89 / 0.89 | 0.07 | 2.23 / 2.22 | 6.06 | 0.60 | 52.30 | 11.90 | 1.226 |

---

## 2. Key Structural Audit Findings (`M2`)

1. **Holo-AF3 (`+ HEM`) retains canonical `5YLW`-like heme geometry (template-guided, `M2`):**
   - Across all 11 holo-AF3 jobs, `model_0` global-core alignments yield `4.54°–6.97°` tilt and `0.49–1.48 Å` proximal-loop RMSD to `5YLW` (vs. `45.86°–54.53°` tilt and `11.46–12.08 Å` proximal-loop RMSD to `8E83`; see [`STR-R03/README.md`](../STR-R03/README.md) for the matched `STR-R02` 16-residue 5-model medians `2.13°–9.09°` vs `5YLW` and `35.19°–45.73°` vs `8E83`).
   - Full-length `MtCYP93C20` (`A0A072UMR6`, `522 aa`; `99.80%` catalytic-core identity to `8E83`'s `503-aa` engineered crystal construct with `D265E` and native N-terminus; [`STR-R03/cyp93c20_8e83_crosswalk.tsv`](../STR-R03/cyp93c20_8e83_crosswalk.tsv)) and `GeCYP93C2` both adopt canonical `5YLW`-like folds. Because all 11 AF3 Server jobs included `5YLW`/`6VBY`/`6B82` templates and excluded `8E83`, template-free modeling (`STR-R03-FU02`) remains required to test template sensitivity.
2. **In silico motif reversion (`BcIFS_S456P_I465P_HEM`) predicts minimal proximal-loop shift (`M2`):**
   - Reverting `SFGSGRRICIG → PFGSGRRICPG` on the matched `531-aa` construct (identical length and 4 templates `5YLW/6VBY/6B82/4I8V` as `BcIFS_WYV92565_HEM`) yields a non-self all-pairs proximal Cys-loop RMSD median of **`0.36 Å`** (`STR-R03` F04, showing no `8E83`-like proximal distortion), while shifting 5-model median `Fe–Sγ` by `-0.076 Å` (`2.213 → 2.137 Å`; `model_0` `2.175 → 2.167 Å`) and all-pairs core / I-helix RMSD to `1.28 Å` / `1.01 Å` (multi-seed follow-up in `STR-R03-FU03`).
3. **Construct disorder reduction (`ΔN42/ΔC6` and `Δ279–289`):**
   - Trimming the N-terminal ER anchor/linker (`1–42`) and C-terminal `PPTPTA` tail (`526–531`) lifts AF3 `pTM` from `0.85 → 0.91` and cuts `fraction_disordered` from `0.11 → 0.01`.
   - Also excising the internal acidic IDR loop (`279–289`, `EEEEEEGSVVD`) reduces `fraction_disordered` to **`0.00`** (`pTM` 5-model median `0.92`, `model_0 = 0.93`; `STR-R03` core RMSD `0.274 Å` vs `BcIFS_43_525`), accompanied by a `+0.113 Å` median `Fe–Sγ` increase (`2.218 → 2.331 Å`) and `9.09°` `STR-R02` tilt. This defines a candidate construct for experimental solubility and activity screening (`STR-R03-FU12`).
4. **Convergent and family-specific active-site motifs (`BcIFS` vs. legume IFSs vs. non-IFS `CYP736`s):**
   - **Sequence- and structure-anchored `SRS5` (`ExxR + 8`):** Monocot `BcIFS` (`Leu391`, `3.43 Å` from the B-ring in Boltz-2.1) and both legume IFSs (`MtCYP93C20 Leu369` [`0.81 Å` Cα match], `GeCYP93C2 Leu371` [`0.85 Å` Cα match] — the Sawada et al. aryl-migration residue; `0.61–1.25 Å` Cα match across the full panel) share `Leu`, whereas 0/4 non-IFS `CYP736` comparators (`CsCYP736 A369`, `VrCYP736 A364`, `PgCYP736B6 G365`, `SaCYP736A107 V365`) carry `Leu`. *(Caveat: `AaCYP71AV1` also carries `Leu365`, so `Leu` is a shared hydrophobic pocket motif across several CYP families rather than globally exclusive to IFSs.)*
   - **I-helix catalytic groove (anchored on universal `[DE][TS]`):** Legume `CYP93C` IFSs substitute the catalytic alcohol (`GeCYP93C2 D309–S310`, `MtCYP93C20 D307–S308`), whereas `BcIFS` retains canonical `Asp329–Thr330` and substitutes `Val326–Phe327` (`EVFM`) where the other panel enzymes carry `Ala`/`Gly`/`Ser`. In the Boltz-2.1 ternary pose, **`Val326`** (`3.17 Å`) directly contacts the flavanone A-ring, whereas `Phe327` faces away (`6.37 Å` from naringenin, `8.19 Å` from `Fe`).
