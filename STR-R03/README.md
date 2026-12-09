# STR-R03 — AF3 Server Heme-Only Comparative Panel (55 Models, 11 Unique Jobs)

- **Date:** 2026-12-08 (updated 2026-12-10: added full-length `BcIFS` WT for 55 total models, matched `STR-R02` `5YLW`/`8E83` alignments, all-pairs `F04` analysis, `8E83` construct crosswalk, verified `A0A0G7ZP13` taxonomy, portable CLI flags, and UTF-8 LF verified `bcifs_propionate_contacts.tsv`).
- **Evidence tier:** **`M2` computational models** (`AlphaFold 3 Server`, `+ CCD_HEM` [PDB Chemical Component Dictionary heme b], 11 unique jobs × 5 samples = **55 models**, 1 seed per job), compared against experimental **`E1`** crystal structures (`PDB 5YLW` Chain A and `PDB 8E83` Chain A). No substrate is present; model samples reflect single-seed sampling variability, not independent biological replicates.
- **Species & shorthand key:** `Bc` = *Iris domestica* (formerly *Belamcanda chinensis*), `Mt` = *Medicago truncatula*, `Ge` = *Glycyrrhiza echinata*, `Cs` = *Camellia sinensis*, `Pg` = *Picea glauca* (white spruce), `Sa` = *Sorbus aucuparia*, `Vr` = *Vitis riparia*, `Aa` = *Artemisia annua*; `IFS` = isoflavone synthase; `pLDDT` = predicted local distance difference test (`0–100`).

---

## Findings (5-Model Medians per Job)

| Job | Len | pTM | ipTM | CA pLDDT | HEM pLDDT | `Fe–Sγ` (Å) | Rel. Tilt vs `BcIFS_43_525` `m0` (°) | `STR-R02` Tilt vs `5YLW` (°) | `STR-R02` Fe Shift vs `5YLW` (Å) | `STR-R02` Tilt vs `8E83` (°) | `STR-R02` Prox11 RMSD vs `8E83` (Å) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `BcIFS_WYV92565_HEM` (full WT) | 531 | 0.85 | 0.92 | 88.5 | 84.3 | 2.213 | 0.75 | 8.32 | 0.59 | 41.11 | 6.09 |
| `BcIFS_43_525_HEM` (ΔN42/ΔC6) | 483 | 0.91 | 0.92 | 93.3 | 85.9 | 2.218 | 0.80* | 8.62 | 0.61 | 41.52 | 6.11 |
| `BcIFS_43_525_deltaLoop279_289_HEM` | 472 | 0.92 | 0.92 | 94.6 | 87.5 | 2.331 | 1.23 | 9.09 | 0.73 | 41.76 | 6.06 |
| `BcIFS_S456P_I465P_HEM` (531 aa) | 531 | 0.84 | 0.93 | 87.6 | 85.7 | 2.137 | 1.76 | 5.38 | 0.35 | 40.16 | 6.13 |
| `MtCYP93C20_A0A072UMR6_HEM` | 522 | 0.90 | 0.96 | 91.1 | 92.9 | 2.221 | 6.24 | 8.36 | 0.79 | 36.36 | 6.09 |
| `GeCYP93C2_Q9SXS3_HEM` | 523 | 0.89 | 0.96 | 90.2 | 92.1 | 2.207 | 7.53 | 8.60 | 0.78 | 35.19 | 6.08 |
| `CsCYP736_A0A4S4E4Q8_HEM` | 503 | 0.90 | 0.96 | 92.1 | 93.1 | 2.211 | 4.56 | 2.13 | 0.34 | 42.08 | 6.19 |
| `PgCYP736B6_A0A0G7ZP13_HEM` (*Picea glauca*) | 512 | 0.88 | 0.96 | 92.4 | 93.4 | 2.217 | 6.06 | 4.01 | 0.34 | 43.29 | 6.18 |
| `SaCYP736A107_AHN09742_HEM` | 499 | 0.91 | 0.95 | 93.7 | 91.7 | 2.243 | 6.76 | 2.95 | 0.36 | 37.88 | 6.15 |
| `VrCYP736_UPI00155A06C3_HEM` | 498 | 0.91 | 0.96 | 93.7 | 94.4 | 2.212 | 0.37 | 5.32 | 0.49 | 44.51 | 6.18 |
| `AaCYP71AV1_Q1PS23_HEM` | 495 | 0.89 | 0.96 | 91.0 | 92.8 | 2.218 | 1.54 | 5.05 | 0.67 | 45.73 | 6.20 |

*\*`BcIFS_43_525_HEM` non-self 4-model median (`models 1–4` vs `model_0`, excluding `0.00` self-comparison; 5-model median including self = `0.77°`). All 55 models have AF3 `has_clash = 0.0` (not full chemical validation).*

### F01 — `Fe–Sγ` Distribution (`n = 55` Pooled & `n = 8` Unique WT Enzymes)
- **Pooled (`n = 55`, note 20/55 are `BcIFS` variants):** median `Fe–Sγ` = **`2.218 Å`**; **25/55** below the corrected [`STR-R02`](../STR-R02/str_r02_summary.md) non-redundant background `p05 = 2.215 Å` (median `2.342 Å`, `p95 = 2.511 Å`), **0/55** above `p95`.
- **Per-unique-WT-enzyme (`n = 8`, deduplicating `BcIFS` variants to `BcIFS_WYV92565_HEM`):** **4/8** unique WT enzymes have 5-model median `Fe–Sγ < 2.215 Å` (`BcIFS` `2.213 Å`, `CsCYP736` `2.211 Å`, `GeCYP93C2` `2.207 Å`, `VrCYP736` `2.212 Å`). Descriptive only; see `STR-R03-FU11` in [`follow-up-experiments.tsv`](follow-up-experiments.tsv) for a matched experimental bias test.

### F02 — Matched `STR-R02` Experimental Alignments (`5YLW` & `8E83`) and Template Caveat
- Using the exact `STR-R02` **16-residue proximal core (`Cys-2 .. Cys+13`)** and **24-atom porphyrin macrocycle plane**, all 11 jobs (55 models) align closely to canonical plant P450 **`5YLW` Chain A** (median heme tilt **`2.13°–9.09°`**, Fe shift **`0.34–0.79 Å`** — within the `STR-R02` eukaryotic background max `11.8°` / `1.24 Å`).
- Against **`8E83` Chain A**, all 11 jobs diverge sharply (median tilt **`35.19°–45.73°`**, local 11-residue proximal-loop RMSD **`6.06–6.20 Å`** under the local `Cys-2..Cys+13` fit; note `core16` overlaps 5 of 11 `prox11` residues, so global-core fits yield larger ~`11.5–12.1 Å` proximal-loop RMSDs).
- **Critical template caveat ([`template_manifest.tsv`](template_manifest.tsv)):** All 11 AF3 Server jobs retrieved **`5YLW`, `6VBY`, and `6B82`** as templates 1–3 (and **zero** retrieved `8E83`), with `template_4` = `4R20` or `4I8V`. AF3's canonical orientation is **not template-free** and requires template-ablation testing (`STR-R03-FU02`).

### F03 — Internal Acidic Loop Deletion (`279–289`, `EEEEEEGSVVD`)
Removing residues `279–289` from `BcIFS_43_525` (`483 → 472 aa`, identical boundaries and identical 4 templates `5YLW/6VBY/6B82/4R20`) preserves the predicted core (median RMSD `0.274 Å`, proximal RMSD `0.152 Å`, I-helix RMSD `0.171 Å` vs `BcIFS_43_525` `model_0`), lifts median `pTM` (`0.91 → 0.92`, `model_0 = 0.93`, `fraction_disordered = 0.00`), and increases median `Fe–Sγ` by `+0.113 Å` (`2.218 → 2.331 Å`, the largest shift in the panel). Construct stability and activity require wet-lab testing (`STR-R03-FU12`).

### F04 — Matched Full-Length `BcIFS` WT (`531 aa`) vs. `BcIFS_S456P_I465P` (`531 aa`, All-Pairs)
Adding full-length `BcIFS_WYV92565_HEM` (`531 aa`) matches both construct length and all 4 AF3 templates (`5YLW`, `6VBY`, `6B82`, `4I8V`) against `BcIFS_S456P_I465P_HEM`. Computing strictly non-self **all-pairs RMSDs** (`10` unique WT–WT pairs, `10` mutant–mutant pairs, `25` WT–mutant cross-pairs) removes `model_0` reference-outlier distortion:
- **Proximal Cys-loop (`456–466`) & heme plane show no `8E83`-like distortion under template-guided AF3 modeling:** WT–Mut proximal-loop RMSD median = **`0.361 Å`** (`0.301–0.543 Å`, vs WT–WT `0.175 Å`), and heme tilt median = **`2.36°`** (`0.70°–5.98°`, vs WT–WT `1.54°`); `STR-R02` tilt vs `5YLW` decreases slightly (`8.32° → 5.38°`).
- **Subtle global/I-helix & `Fe–Sγ` shift warrants multi-seed follow-up (`STR-R03-FU03`):** Across the 25 cross-pairs, median core RMSD is **`1.276 Å`** (`0.509–1.494 Å`, vs WT–WT `0.220 Å`, range `0.178–0.759 Å`), I-helix (`326–335`) RMSD is **`1.013 Å`** (`0.491–1.250 Å`, vs WT–WT `0.247 Å`), `ihelix_plddt` drops `90.58 → 85.91`, and 5-model median `Fe–Sγ` decreases `-0.076 Å` (`2.213 → 2.137 Å`, non-overlapping across models 1–4). Because each job used a single AF3 seed, multi-seed matched WT/single/double mutant replicates remain necessary to separate mutation effects from single-seed conformational sampling.

### F05 — Heme Propionate Contact Screen (Verified Execution)
[`propionate_contacts.py`](propionate_contacts.py) executed against `fold_bcifs_43_525_hem.zip` (`--offset 42 --out STR-R03/bcifs_propionate_contacts.tsv`) reproduces all 19 contact rows in UTF-8 LF format (`His396.NE2–O2A/O1A` 5/5, `Arg111.NH2–O2D` 4/5, `Trp136.NE1–O1D` 4/5, `Arg140.NH1–O1D` 3/5). Running `--offset 0` on full-length `BcIFS_WYV92565_HEM` recovers the same propionate quartet at 5/5 occupancy (`Arg140.NH1–O1D` `2.60 Å`, `Arg111.NH2–O2D` `2.67 Å`, `His396.NE2–O1A/O2A` `2.78/2.87 Å`, `Arg462.NH1–O2D` `2.84 Å`, `Trp136.NE1–O1D` `2.97 Å`). These are Euclidean `≤ 3.5 Å` distance candidates, not verified H-bonds.

### F06 — Resolved Provenance & `8E83` Construct Crosswalk ([`cyp93c20_8e83_crosswalk.tsv`](cyp93c20_8e83_crosswalk.tsv))
- **`A0A0G7ZP13` taxonomy resolved:** Verified from [`MIN-R01/uniprot_cyp736_all.json`](../MIN-R01/min_r01_seed_manifest.csv) as *Picea glauca* (white spruce) cytochrome P450 CYP736B6 (not *Panax ginseng*).
- **`MtCYP93C20` (`A0A072UMR6`, `522 aa`) vs. `PDB 8E83` (`503 aa` deposited entity) resolved:** `8E83` replaces native N-terminal residues `1–34` with an engineered **11-aa** N-terminal solubility tag/linker (`MAKKTSSKGKL`, comprising the 10-aa bovine tag `MAKKTSSKGK` plus `L` replacing `N34`) and adds C-terminal `HHHH` (`11 + 488 + 4 = 503 aa`). Across the `488`-aa catalytic core (`35..522`), `8E83` differs from `A0A072UMR6` at **1 residue (`D265E`, `99.80%` core identity)**; Chains A/B resolve `463`/`460` Cα atoms (`S30/K31..L520`), with unmodeled internal loops including `422–430` and `435–437` immediately upstream of the `441–451` Cys-loop.
- **`BcIFS` `Leu222`:** Confirmed `Leu222` in GenBank `OP413819` / `WYV92565.1` (vs. `Lys222` cited in Zhao et al. Suppl. Fig. 72; source clone alignment remains open in `STR-R03-FU09`).

---

## Residue Numbering & Sign Conventions

- **Canonical numbering:** Full-length `BcIFS` (`WYV92565.1`, `1–531`) is used in prose. `BcIFS_43_525_HEM` (`483 aa`) shifts by `-42` (`full = construct + 42`). `BcIFS_43_525_deltaLoop279_289_HEM` (`472 aa`) has a **piecewise offset** (`+42` for construct residues `1–236`; `+53` for construct residues `≥ 237` after removing `279–289`)—do **not** apply a single `--offset` in `propionate_contacts.py` to `deltaLoop279_289`. Column `mapped_cys_construct_idx` in `af3_heme_panel_metrics.csv` stores the construct-local axial Cys index.
- **Internal acidic region ranges:** `271–288` denotes the broader polar/acidic `Gln/Glu`-rich segment (`MIN-R02`), while `279–289` (`EEEEEEGSVVD`) is the contiguous AF3 low-confidence/high-PAE loop (`pLDDT < 70`, `PAE > 15 Å`) excised in `deltaLoop279_289`.
- **Fe out-of-plane (`fe_plane_*`) sign:** `af3_heme_panel_metrics.csv` provides both `fe_plane_distal_A` (positive toward distal face, opposite Cys) and `fe_plane_proximal_A` (positive toward proximal Cys, matching `STR-R02`) computed from the 24-atom porphyrin macrocycle plane.

---

## Reproduction

All three scripts in `STR-R03/` accept portable CLI arguments (PEP 723 dependencies: `biopython`, `numpy`, `pandas`). Experimental reference CIFs (`5YLW`, `8E83`) can be downloaded via `python STR-R01/audit_str_r01.py --download`. Raw AF3 `.zip` archives are excluded from Git; verify local hashes against [`archive_manifest.tsv`](archive_manifest.tsv).

```bash
# 1. Run 55-model AF3 heme panel audit with matched STR-R02 5YLW/8E83 experimental alignments
uv run STR-R03/af3_heme_panel_audit.py \
  --zip-dir /path/to/af3_zips \
  --out-csv STR-R03/af3_heme_panel_metrics.csv \
  --ref-5ylw STR-R01/structures/pdb_00005ylw.cif \
  --ref-8e83 STR-R01/structures/pdb_00008e83.cif \
  --out-manifest STR-R03/archive_manifest.tsv \
  --out-templates STR-R03/template_manifest.tsv

# 2. Screen BcIFS heme propionate contacts (offset=42 for BcIFS_43_525; offset=0 for full-length WT)
uv run STR-R03/propionate_contacts.py /path/to/fold_bcifs_43_525_hem.zip \
  --offset 42 --out STR-R03/bcifs_propionate_contacts.tsv

# 3. Compute MtCYP93C20 (A0A072UMR6) vs. PDB 8E83 sequence/construct crosswalk
uv run STR-R03/crosswalk_8e83.py \
  --zip-mt /path/to/fold_mtcyp93c20_a0a072umr6_hem.zip \
  --cif-8e83 STR-R01/structures/pdb_00008e83.cif \
  --out-tsv STR-R03/cyp93c20_8e83_crosswalk.tsv
```
