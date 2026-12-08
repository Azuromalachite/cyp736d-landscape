# Workstreams B2 + C + D: `CYP736D` Motif Landscape, Monocot Resource Audit, & Structural Comparison

Independent sequence (`B2`), monocot taxonomy/resource (`C`), and 3D structural comparison (`D`) workstreams extending Phase I/II (`STR-R01`, `STR-R02`, `MIN-R01`, `MIN-R02`) and Package A/B (`SEED-R01/R02`, `PROFILE-R01`) around *Iris domestica* isoflavone synthase (`BcIFS`, `WYV92565.1`, subfamily `CYP736D`).

## Executed Results
- **Workstream B2 — Anchor-Mapped Feature Atlas ([`B2/scan_features.py`](B2/scan_features.py), [`B2/seed_features_executed.tsv`](B2/seed_features_executed.tsv), [`B2/top_hits_features_executed.tsv`](B2/top_hits_features_executed.tsv), [`B2/top_hits_panel_manifest.tsv`](B2/top_hits_panel_manifest.tsv)):**
  - Pure-Python stdlib Gotoh `BLOSUM62` global alignment (`-10/-0.5` with `-12/-1` landmark stability check) executed across all **8 Pfam `PF00067`-validated `MIN-R01` seeds** and a **10-sequence panel** (9 registered UniRef100 hits from `SEED-R02/closest_hits.tsv` + natural `Ser` control `A0A0G7ZP13` from `MIN-R01/uniprot_cyp736_250.json`).
  - **Coordinate verification (`OP413819` ↔ `WYV92565.1`):** Both `OP413819` CDS translation and `WYV92565.1` encode **`Leu222` (`L`)**, **`Thr330` (`T`)**, and **`Ser456` (`S`)** (`SFGSGRRICIG`). Across the 9 registered UniRef100 hits, ungapped aligned-residue identity (`identity_aligned`) spans **`45.8%–51.7%`** (full-alignment `identity_columns` = `41.3%–47.9%`), all 9 retain `Pro` at anchor 456, `Thr` at 330, and Ala/Gly-rich I-helices (`GSMDTS`/`ASMDTS`/`AGTDTS`); only *Picea glauca* `A0A0G7ZP13` (`identity_aligned = 42.7%`, `identity_columns = 38.8%`) carries natural `Ser` (`SFGAGRRRCPG`).
- **Workstream C — Monocot Target Resource Audit ([`C/README.md`](C/README.md), [`C/audit_resources.py`](C/audit_resources.py), [`C/resources_live_audit.json`](C/resources_live_audit.json), [`C/search_dataset.py`](C/search_dataset.py)):**
  - **13 total resources** in [`C/resources.tsv`](C/resources.tsv): **12 / 12 NCBI-hosted records verified live** via E-utilities (`OP413819` CDS crosswalk + 11 TSA/Assembly/BioProject records including *Iris pallida* TSAs `GKDS00000000`/`GKDR00000000`, genome `GCA_029216955.1`, and `PRJNA690976` resolved as *Iris dichotoma* Pall.) + **1 external non-NCBI archive** (`CRA025616`, CNCB GSA). Streaming `blastp`/`tblastn` wrapper (`C/search_dataset.py`) is ready for compute workstation `WS2`.
- **Workstream D — 3D Structural Comparisons ([`D/README.md`](D/README.md), [`D/compare_models.py`](D/compare_models.py), [`D/run_panel_comparisons.py`](D/run_panel_comparisons.py), [`D/structural_comparisons_executed.tsv`](D/structural_comparisons_executed.tsv)):**
  - Executed across five AlphaFold DB v6 `heme_free_AF` models (*Camellia sinensis* `A0A4S4E4Q8`, *Picea glauca* `A0A0G7ZP13`, *Malus domestica* `A0A0E3SY51`, *Mucuna pruriens* `A0A371G8U6`, *Medicago truncatula* `A0A072UMR6`) and two `heme_only_crystal` PDB structures (*Salvia miltiorrhiza* `5YLW`, *Medicago truncatula* `8E83`).
  - Natural `Ser` control `AF-A0A0G7ZP13` aligns to `AF-A0A4S4E4Q8` with proximal loop RMSD = **`0.29 Å`**, confirming pre-heme `Ser` alone does not distort the apo Cys-loop.
  - In direct I–K core superposition (`--alignment-mode direct`), `AF-A0A072UMR6` matches canonical `5YLW` at `1.06 Å` across the proximal loop, but diverges from its own `99.1%`-identical crystal `8E83` by **`11.30 Å` (Chain A) / `11.37 Å` (Chain B)** despite `1.43–1.52 Å` I–K core agreement. Folding of `BcIFS` (`WYV92565.1`) remains pending AlphaFold 3 / Boltz-2 execution.

## Reproduction
```bash
# B2 (Python 3.10+ stdlib only)
python3 LANDSCAPE/B2/scan_features.py --targets MIN-R01/min_r01_curated_seeds.fasta --out LANDSCAPE/B2/seed_features_executed.tsv

# C live NCBI audit (Python 3.10+ stdlib only)
python3 LANDSCAPE/C/audit_resources.py --resources LANDSCAPE/C/resources.tsv --out LANDSCAPE/C/resources_live_audit.json

# D panel comparisons (Python 3.10+ + numpy; stage AFDB v6 CIFs in models/)
python3 LANDSCAPE/D/run_panel_comparisons.py --afdb-dir models --pdb-dir STR-R01/structures --work-dir results/d_work --out-tsv LANDSCAPE/D/structural_comparisons_executed.tsv
```
