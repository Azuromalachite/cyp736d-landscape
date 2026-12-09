# STR-R03 — AF3 Server Heme-Only Comparative Panel (55 Models, 11 Unique Jobs)

- **Date:** 2026-12-08 (updated 2026-12-10 with full-length `BcIFS` WT, matched `STR-R02` `5YLW`/`8E83` experimental alignments, `8E83` construct crosswalk, verified `A0A0G7ZP13` taxonomy, parameterized CLI scripts, and verified `propionate_contacts.py`).
- **Evidence tier:** **`M2` computational models** (`AlphaFold 3 Server`, `+ CCD_HEM`, 11 unique jobs × 5 samples = **55 models**, 1 seed per job), compared quantitatively against experimental `E1` crystal structures (`5YLW` Chain A and `8E83` Chain A). Not experimental structures; no substrate is present (see PR #8 `COFOLD/` for Boltz-2.1 substrate-bound ternary complexes and `STR-R01/wwpdb_density_summary.md` for `8E83` wwPDB real-space density).

---

## Findings (5-Model Medians per Job)

| Job | Len | pTM | ipTM | CA pLDDT | HEM pLDDT | `Fe–Sγ` (Å) | Rel. Tilt vs `BcIFS_43_525` (°) | `STR-R02` Tilt vs `5YLW` (°) | `STR-R02` Fe Shift vs `5YLW` (Å) | `STR-R02` Tilt vs `8E83` (°) | `STR-R02` Prox11 RMSD vs `8E83` (Å) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `BcIFS_WYV92565_HEM` *(full WT)* | 531 | 0.85 | 0.92 | 88.529 | 84.290 | 2.213 | 0.753 | 8.324 | 0.593 | 41.106 | 6.089 |
| `BcIFS_43_525_HEM` *(ΔN42/ΔC6)* | 483 | 0.91 | 0.92 | 93.278 | 85.896 | 2.218 | 0.773 | 8.623 | 0.610 | 41.524 | 6.105 |
| `BcIFS_43_525_deltaLoop279_289_HEM` | 472 | 0.92 | 0.92 | 94.588 | 87.495 | 2.331 | 1.227 | 9.089 | 0.726 | 41.756 | 6.061 |
| `BcIFS_S456P_I465P_HEM` *(531 aa)* | 531 | 0.84 | 0.93 | 87.629 | 85.705 | 2.137 | 1.757 | 5.380 | 0.346 | 40.158 | 6.131 |
| `MtCYP93C20_A0A072UMR6_HEM` | 522 | 0.90 | 0.96 | 91.122 | 92.922 | 2.221 | 6.240 | 8.356 | 0.791 | 36.358 | 6.092 |
| `GeCYP93C2_Q9SXS3_HEM` | 523 | 0.89 | 0.96 | 90.227 | 92.123 | 2.207 | 7.531 | 8.601 | 0.780 | 35.193 | 6.082 |
| `CsCYP736_A0A4S4E4Q8_HEM` | 503 | 0.90 | 0.96 | 92.073 | 93.061 | 2.211 | 4.562 | 2.134 | 0.344 | 42.075 | 6.189 |
| `PgCYP736B6_A0A0G7ZP13_HEM` *(*Picea glauca*)* | 512 | 0.88 | 0.96 | 92.408 | 93.395 | 2.217 | 6.062 | 4.007 | 0.344 | 43.289 | 6.178 |
| `SaCYP736A107_AHN09742_HEM` | 499 | 0.91 | 0.95 | 93.667 | 91.713 | 2.243 | 6.756 | 2.945 | 0.358 | 37.882 | 6.147 |
| `VrCYP736_UPI00155A06C3_HEM` | 498 | 0.91 | 0.96 | 93.667 | 94.395 | 2.212 | 0.373 | 5.320 | 0.485 | 44.509 | 6.181 |
| `AaCYP71AV1_Q1PS23_HEM` | 495 | 0.89 | 0.96 | 91.024 | 92.791 | 2.218 | 1.536 | 5.046 | 0.672 | 45.733 | 6.199 |

All 55 models have AF3 `has_clash = 0.0` (not full chemical validation). Model samples characterize single-seed prediction variability, not independent biological replicates.

### F01 — `Fe–Sγ` Distribution (`n = 55`)
Across all 55 models, median `Fe–Sγ` is **`2.21791 Å`**, with **25/55** predictions below the corrected `STR-R02` non-redundant background `p05 = 2.215 Å` (median `2.342 Å`, `p95 = 2.511 Å`) and **0/55** above `p95`. This is descriptive rather than a matched experimental bias test (see `STR-R03-FU11`).

### F02 — Matched `STR-R02` Experimental Alignments (`5YLW` & `8E83`) & Template Caveat
- Using the exact `STR-R02` 16-residue proximal core (`Cys-2 .. Cys+13`) and 24-atom porphyrin plane, all 11 jobs (55 models) align closely to canonical plant P450 **`5YLW` Chain A** (median heme tilt **`2.13°–9.09°`**, Fe shift **`0.34–0.79 Å`** — squarely inside the `STR-R02` eukaryotic background max `11.8°` / `1.24 Å`).
- Against **`8E83` Chain A**, all 11 jobs (including `MtCYP93C20` itself: `36.36°` tilt, `6.09 Å` local proximal-11 RMSD; `11.49 Å` on global core fit) remain strongly separated from `8E83`'s displaced heme conformation.
- **Critical template caveat (`template_manifest.tsv`):** All 11 AF3 Server jobs retrieved **`5YLW`, `6VBY`, and `6B82`** as their top 3 templates (and **zero** retrieved `8E83`), with `template_4` = `4R20` or `4I8V`. Thus AF3's convergence on canonical `5YLW`-like geometry is **not template-free** and should be complemented by template-ablation runs (`STR-R03-FU02`).

### F03 — Internal Acidic Loop Deletion (`279–289`, `EEEEEEGSVVD`)
Removing residues `279–289` from `BcIFS_43_525` (`483 → 472 aa`, identical boundaries and identical 4 templates `5YLW/6VBY/6B82/4R20`) preserves the predicted core (median RMSD `0.274 Å`, proximal RMSD `0.152 Å`, I-helix RMSD `0.171 Å`), lifts `pTM` (`0.91 → 0.92`, `model_0 = 0.93`, `0%` disorder), and increases median `Fe–Sγ` by `+0.113 Å` (`2.218 → 2.331 Å`).

### F04 — Matched Full-Length `BcIFS` WT (`531 aa`) vs. `BcIFS_S456P_I465P` (`531 aa`)
Adding full-length `BcIFS_WYV92565_HEM` (`531 aa`) eliminates **both** the construct-length confound and the `template_4` confound (`BcIFS_WYV92565_HEM` and `BcIFS_S456P_I465P_HEM` share identical length `531 aa` and identical 4 templates `5YLW`, `6VBY`, `6B82`, `4I8V`):
- **Core & I-helix geometry are unchanged within WT ensemble spread:** `vs_full_wt_core_rmsd_A` median = **`0.564 Å`** (WT internal 5-model median `0.719 Å`); `vs_full_wt_ihelix_rmsd_A` = **`0.533 Å`** (WT internal `0.661 Å`); `vs_full_wt_proximal_rmsd_A` = **`0.319 Å`** (WT internal `0.194 Å`).
- **Modest local shifts:** `Fe–Sγ` median shifts `-0.076 Å` (`2.213 → 2.137 Å`), `ihelix_plddt` `90.579 → 85.909`, and `STR-R02` tilt vs. `5YLW` decreases slightly (`8.32° → 5.38°`), falsifying a large `8E83`-like proximal-loop distortion from `Ser456`/`Ile465`.

### F05 — Heme Propionate Contact Screen (Verified Execution)
`STR-R03/propionate_contacts.py` was executed directly against `fold_bcifs_43_525_hem.zip` (`--offset 42`), reproducing all 19 rows of `STR-R03/bcifs_propionate_contacts.tsv` byte-for-byte (`His396.NE2–O2A/O1A` 5/5, `Arg111.NH2–O2D` 4/5, `Trp136.NE1–O1D` 4/5, `Arg140.NH1–O1D` 3/5). Running `--offset 0` on full-length `BcIFS_WYV92565_HEM` recovers the same core propionate quartet at 5/5 occupancy (`Arg140.NH1–O1D` `2.60 Å`, `Arg111.NH2–O2D` `2.67 Å`, `His396.NE2–O1A/O2A` `2.78/2.87 Å`, `Arg462.NH1–O2D` `2.84 Å`, `Trp136.NE1–O1D` `2.97 Å`). These are Euclidean `≤ 3.5 Å` distance candidates, not experimentally verified H-bonds.

### F06 — Resolved Provenance & `8E83` Construct Crosswalk (`cyp93c20_8e83_crosswalk.tsv`)
- **`A0A0G7ZP13` taxonomy resolved:** Verified from `MIN-R01/uniprot_cyp736_all.json` as ***Picea glauca* (white spruce) `cytochrome P450 CYP736B6`** (NOT *Panax ginseng*; the `Pg` prefix in the job name reflects *Picea glauca*).
- **`MtCYP93C20` (`A0A072UMR6`, `522 aa`) vs. `PDB 8E83` (`503 aa` deposited entity) resolved:** `8E83` replaces native N-terminal residues `1–34` with an engineered 10-aa bovine solubility tag (`MAKKTSSKGK`) plus a C-terminal `HHHH` tag (`523–526`), and differs from `A0A072UMR6` at **only one residue across the entire `488`-aa catalytic core `35..522` (`D265E`, `99.80%` core identity)**; Chains A/B model `463`/`460` Cα atoms (`S30/K31..L520`).
- **`BcIFS` `Leu222`:** Confirmed `Leu222` in GenBank `OP413819` / `WYV92565.1` (discrepancy with published `Lys222` remains flagged for clone/alignment verification).

---

## Reproduction

All scripts accept portable CLI arguments (no hardcoded `/mnt/data/` paths) and declare PEP 723 dependencies (`biopython`, `numpy`, `pandas`):

```bash
# 1. Run 55-model AF3 heme panel audit with matched STR-R02 5YLW/8E83 experimental alignments
uv run STR-R03/af3_heme_panel_audit.py \
  --zip-dir /path/to/af3_zips \
  --out-csv STR-R03/af3_heme_panel_metrics.csv \
  --ref-5ylw STR-R01/structures/pdb_00005ylw.cif \
  --ref-8e83 STR-R01/structures/pdb_00008e83.cif \
  --out-manifest STR-R03/archive_manifest.tsv \
  --out-templates STR-R03/template_manifest.tsv

# 2. Verify BcIFS heme propionate contacts (offset=42 for BcIFS_43_525; offset=0 for full-length)
uv run STR-R03/propionate_contacts.py /path/to/fold_bcifs_43_525_hem.zip --offset 42
```

- **Sign convention note:** `af3_heme_panel_metrics.csv` explicitly provides both `fe_plane_distal_A` (positive toward distal face, opposite Cys) and `fe_plane_proximal_A` (positive toward proximal Cys, matching `STR-R02`).
- Raw `.zip` and `.cif` archives are intentionally excluded from Git; verify local archive integrity against `STR-R03/archive_manifest.tsv`.
