# Phase V (`PHASE-V/`) — Packages X, XIII & XVI: Docking Density Audit, `CYP736` Phylogeny Inputs & Rice `CYP84A` Reassessment

Snapshot date: `2026-12-09 UTC`. Builds on [`../MIN-R01/`](../MIN-R01/), [`../NEXT-E/`](../NEXT-E/), [`../MECH/`](../MECH/), and [`../CYP71F/`](../CYP71F/); see [`../proposals/`](../proposals/) for full package numbering (`X`, `XIII`, `XVI`) and [`../README.md`](../README.md#evidence-tier-legend) for `E1`/`E2`/`M2`/`H` evidence tiers. Zero paid model jobs or wet-lab experiments were run. WS2 AnyoneCanDock (`ACD`), MD, and full `MAFFT` + `IQ-TREE2` ML trees remain unexecuted (`ACT-BENCH`, `CLAN`, and `RICE` remain `partial`).

## Package X: Experimental Docking Qualification (`ACT-BENCH-R01`)

- **Live wwPDB XML + mmCIF coordinate audit ([`audit_density_wwpdb.py`](audit_density_wwpdb.py) → [`density.tsv`](density.tsv)):** Extracts official wwPDB validation XML ligand density (`RSCC`, `RSR`, altcode-aggregated `occupancy`, ligand clash count) and computes exact `Fe–Sγ` distances directly from RCSB mmCIF coordinates:
  - **`8X3E`** (`CYP725A4` + `A1L3H`, `2.50 Å`, `DCC_Rfree = 0.3166`): `RSCC = 0.485`, `RSR = 0.234`, `3` clashes, `Fe–Sγ = 2.694 Å` → **exclude from primary holdout** (stress-only).
  - **Passing holdout candidates (`E1`):** `6A15` (`CYP90B1` + cholesterol `CLR`, `1.79 Å`, `RSCC = 0.973`, `Fe–Sγ = 2.382 Å`, `2` clashes), `3G5H` (`CYP107H1` + `YTT`, `1.40 Å`, `RSCC = 0.987`, `Fe–Sγ = 2.351 Å`, `0` clashes), and `2VE3` (`CYP120A1` + retinoic acid `REA`, `2.10 Å`: **Chain B** preferred pre-run with canonical `Fe–Sγ = 2.313 Å`, `RSCC = 0.989`, `1` clash vs. **Chain A** sensitivity with elongated `Fe–Sγ = 2.559 Å`, `RSCC = 0.987`, `0` clashes).
  - **Development / apo controls:** `2H7Q` (`IMD`, `1.50 Å`, `RSCC = 0.921`, `occupancy = 0.72`, `Fe–Sγ = 2.315 Å`, coordination setup only); `2CPP` (`CAM`, `1.63 Å`, legacy XML lacks RSCC, `Fe–Sγ = 2.198 Å`, coordinate QC control); `8E83` (apo displaced-heme control, `Fe–Sγ = 2.561 / 2.622 Å`).
- **Reproducible RCSB Viridiplantae `8X3E` replacement screen ([`plant_p450_replacement_screen.tsv`](plant_p450_replacement_screen.tsv)):** Live RCSB Search API query (`Viridiplantae taxid:33090`, `PF00067` or `IPR001128`, resolution `≤ 2.8 Å`) returned **`27` entries** (`11` apo, `1` non-P450 Photosystem I `6ZZX`, `1` primary holdout `6A15`, `1` excluded `8X3E`, `6` rejected for `RSCC < 0.90` including **`7CB9`** `CYP76AH1` + miltiradiene `J6C` at `RSCC = 0.574` and `6` clashes, `2` same-receptor azole inhibitors `6A16`/`6A17`, `3` atypical non-monooxygenase `CYP74A` AOS `3DSI`/`3DSJ`/`3DSK`, `1` triple mutant `6L8J`, and **`1` top WT plant monooxygenase candidate with caveats: `6J95`**, *Arabidopsis* `CYP97A3` + retinal analog `RET`, `2.00 Å`, `RSCC = 0.927`, `occupancy = 1.00`, `0` clashes, noting elevated `Fe–Sγ = 2.581 Å` and analog vs. native β-carotene). Preserve the `3/4` holdout gate and freeze the 4th complex (`6J95` or a verified non-plant eukaryotic/fungal substrate) before running WS2 docking ([`docking-run.md`](docking-run.md)).

## Package XIII: Staged `CYP736`-Heavy Panel & Verified Reference Retrieval

- **Reproducible neighborhood panel ([`build_phase_v_panels.py`](build_phase_v_panels.py) → [`cyp736_neighborhood.fasta`](cyp736_neighborhood.fasta), [`neighborhood_manifest.tsv`](neighborhood_manifest.tsv), [`panel_counts.tsv`](panel_counts.tsv)):** From `250` archived UniProt `CYP736` records (`MIN-R01`), `216` pass operational full-length (`450–600 aa`, widened from `MIN-R01`'s `450–560 aa` to retain longer plant P450s), standard-residue, single-heme-motif (`[A-Z]F..G.R.C.G`), and `E[A-Z]{2}R` filters. Combined with `8` curated `MIN-R01` seeds (including `3` `CYP93C` reference anchors), exact-sequence deduplication yields **`219` unique representatives** and **`5` exact aliases** (removed from FASTA, retained in manifest) across **`66` unique species strings among retained sequences** (`68` across all `224` manifest rows; `panel_counts.tsv` sums to `68` because *Picea glauca* and *Taxus chinensis* appear in two subfamilies each). This panel is **not** a complete `CYP71`-clan census.
- **Live reference retrieval ([`fetch_reference.py`](fetch_reference.py) on [`reference-targets.tsv`](reference-targets.tsv) → [`reference_retrieval_manifest.json`](reference_retrieval_manifest.json)):** Executed `2026-12-09 UTC`: **`26/26` live UniProt/NCBI accessions retrieved and verified** (`25` exact organism-header matches + `1` accepted NCBI taxonomic synonym `AAG44132.1` *Lathyrus oleraceus* = *Pisum sativum* `CYP92A6`, plus `A1IGU8` `OsF5HL` cDNA, *Iris pallida* `A0AAX6DNM9`/`A0AAX6DNI0` from `CYP71F/`, and Swiss-Prot non-`CYP71`-clan outgroups `SlCYP85A1` `Q43147` and `CrCYP72A1` `Q05047`), with `0` unresolved and `2` `manual_pending` (`AB538229`, live-confirmed ENA `404` / NCBI `400` in [`../MECH/retrieval_manifest.json`](../MECH/retrieval_manifest.json); and fern `CYP981F5`, absent from public UniProtKB/NCBI Protein and pending recovery from Hansen et al. 2021 / Thodberg et al. 2020 supplements). Only verified entries are promoted into `verified_reference.fasta`.
- WS2 `MAFFT` + `IQ-TREE2` ML runbook: [`evolution-run.md`](evolution-run.md).

## Package XVI: Rice `A0A0N7KM29` (`OsF5HL`) Reassessment & Exploratory Placement

- **Critical sequence-model correction ([`rice_cyp84_crosswalk.tsv`](rice_cyp84_crosswalk.tsv), [`rice-lvt-audit.tsv`](rice-lvt-audit.tsv), [`rice-audit.md`](rice-audit.md)):**
  - UniProt `A0A0N7KM29` (`Os06g0349700`, `529 aa`, `sha256=18c8bb00c5c7`) is `100%` SHA-256 identical to Kim et al. (2006) `OsF5HL` cDNA `A1IGU8`, and **both carry a `37`-aa internal deletion removing canonical K-helix `EXXR` and all of `SRS5`**.
  - Consequently, `NEXT-E`'s `L–V–T` call on `A0A0N7KM29` was a **regex false positive on upstream J-helix `ELKR`** (`L392`/`V395` + `SRS6` `T`). RefSeq `XP_015642625.2` (`514 aa`, `LOW QUALITY PROTEIN`, `1` internal `X`, `477` shared aligned columns at `100.00%`) restores those `37` residues as `EVLR` → **`L–R–T`** (not `L–V–T`).
  - Re-auditing all `9` regex-flagged `EXXR+8 = L` rice hits by `pyfamsa` MSA at true K-helix `EXXR` ([`rice-lvt-audit.tsv`](rice-lvt-audit.tsv)) establishes **`0/204` true `SRS5/SRS6` `L–V–T` triads** and **`8/9` regex-flagged accessions (`7` unique loci**, flagging duplicate locus `Os04g0180400` on `Q7X7X4`/`A0A0P0W708`) with genuine `EXXR+8 = L`. Extending the `pyfamsa` MSA (including `5YLW`) to **all `385/385` `UP000059680` `PF00067` entries** ([`audit_rice_385_msa.py`](audit_rice_385_msa.py) → [`rice_385_msa_audit.tsv`](rice_385_msa_audit.tsv), [`rice_385_retrieval_manifest.tsv`](rice_385_retrieval_manifest.tsv)) confirms **`0/293` evaluable (`0/385` total) `L–V–T` triads**, recovers `2` regex false negatives inside the `204` (`10/204` across `9` loci) plus `8/181` excluded entries (`18/385`, `16` unique loci), and finds `24` `EXXR`+`C464`-verified `S456=S` entries (plus `1` `EXXR`-less fragment `Q0DRM0`), none carrying `L–V–T`.
  - Exact SHA-256 crosswalks confirm `Q8GZY1` (`Os03g0112900`, `519 aa`) matches `A1IGU9` (`OsF5HL2`), and `Q109F2` (`Os10g0512400`, `530 aa`) matches `XP_015614553.1` (`64.91%` to `AtCYP84A1`, `55.72%` global `BLOSUM62` to `A0A0N7KM29`).
- **Competition ranks ([`rice-anchor-ranks.tsv`](rice-anchor-ranks.tsv), [`rice-candidates.tsv`](rice-candidates.tsv)):** Across `204` full-length rice CYPs in [`../NEXT-E/results/rice_cypome_anchor_screen.tsv`](../NEXT-E/results/rice_cypome_anchor_screen.tsv), `A0A0N7KM29` ranks `6/204` vs. `BcIFS` (`40.78%`), `50/204` vs. `GeCYP93C2` (`34.81%`), and `97/204` vs. `TaCYP71F53` (`33.33%`).
- **Exploratory `30`-tip `100`-bootstrap rooted Kimura-NJ placement ([`rice_cyp84_placement_nj.py`](rice_cyp84_placement_nj.py) → [`rice_cyp84_placement_nj_boot100.nwk`](rice_cyp84_placement_nj_boot100.nwk), [`rice_cyp84_placement_clades.tsv`](rice_cyp84_placement_clades.tsv)):** Built from `25` verified non-redundant references (`A1IGU8` excluded as exact duplicate of `A0A0N7KM29`) plus `5` `CYP736A/B/C/E` representatives from `cyp736_neighborhood.fasta` (`pyfamsa` MSA, `726` cols, rooted on `SlCYP85A1` + `CrCYP72A1`; `99%` bootstrap for the `28`-tip `CYP71` clan):
  - `A0A0N7KM29` (`OsF5HL`) clusters in a **`100%`-bootstrap `CYP84A` clade** (`AtCYP84A1`, `Q8GZY1`, `Q109F2`), outside `CYP736D` (`100%` `BcIFS` + *I. pallida*) and `CYP93`.
  - Exploratory nearest-reference groupings (`H`-tier, pending expanded `IQ-TREE2` ML): `A0A5S6R7H5` + `Q69P73` with `CYP92A6` (`100%`), `Q69WX6` with `CYP93` (`91%`), and `Q0E225` with `TaCYP71F53` (`99%`).
  - **Methodological caveats:** `14` pairwise outgroup/deep distances hit the Kimura floor (`-ln(0.05) = 2.996`), `CYP736` family monophyly is weak (`38%`), `CYP706X` (`ANC70233.1`) nests inside `CYP82` (`90–96%`, anomaly to resolve with ML + `CYP706`/`CYP82` sampling), and deep inter-family splits span **`17–58%`**.

## Package XIII-B: WS2 Expanded 261-Taxon Rooted ML + ASR (`Q.PLANT+I+R7`) & PEINT / `ESM-2` Site-456 Epistasis Pilot (`2026-12-17 UTC`)

Executed on WS2 (`MAFFT --auto` + `IQ-TREE2 -m Q.PLANT+I+R7 -bb 1000 -alrt 1000 -asr -seed 20261217`; [`ml_expanded/run_ml_expanded.py`](ml_expanded/run_ml_expanded.py), [`ml_expanded/expanded_combined.fasta`](ml_expanded/expanded_combined.fasta), [`ml_expanded/ml_expanded.treefile`](ml_expanded/ml_expanded.treefile), [`ml_expanded/ml_expanded.contree`](ml_expanded/ml_expanded.contree), [`ml_expanded/ml_expanded.iqtree`](ml_expanded/ml_expanded.iqtree), [`ml_expanded/ml_expanded_focal_asr.tsv`](ml_expanded/ml_expanded_focal_asr.tsv), [`ml_expanded/ml_expanded_12landmarks.tsv`](ml_expanded/ml_expanded_12landmarks.tsv), [`ml_expanded/bcifs_12landmark_matrix.svg`](ml_expanded/bcifs_12landmark_matrix.svg), and [`ml_expanded/WS2_BUNDLE_SHA256SUMS.txt`](ml_expanded/WS2_BUNDLE_SHA256SUMS.txt)):

- **261-taxon rooted ML phylogeny (`Q.PLANT+I+R7`, `LogL = −95,260.0051`, total tree length `74.0603`, rooted on `SlCYP85A1` `Q43147` + `CrCYP72A1` `Q05047`; `evidence_tier = H`):**
  - **`Asparagales18` (`Node6`, `n = 18`):** `100 / 100` (`SH-aLRT / UFBoot`) monophyletic clade encompassing all `7` *Iris* `CYP736D`, `5` *Iris* `SLF` paralogs, `3` Tigridieae `SLF` (*Eleutherine*, *Herbertia*, *Nemastylis*), `1` Crocoideae *Crocus tommasinianus* `SLF`, and `2` *Asparagus* `S456` sequences.
  - **`Asp + Irid_SLF` (`Node249`, `n = 11`):** `90.3 / 100`; **`Iridaceae_SLF + Crocus` (`Node251`, `n = 9`):** `99.7 / 100`; **`Iridoideae_SLF` (`Node252`, `n = 8`):** `97.9 / 100`; **`Tigridieae_SLF` (`Node257`, `n = 3`):** `99.9 / 100`.
  - **`Iris_CYP736D` (`Node5`, `n = 7`):** `67.6 / 99`, splitting into **`Bearded/Pardanthopsis S456` (`Node2`, `n = 5`, `94.5 / 100`)** and **`Limniris Y456` (`Node259`, `n = 2`, *I. pseudacorus* + *I. macrosiphon*, `99.7 / 100`)**.
- **Two-step ancestral sequence reconstruction (`ml_expanded_focal_asr.tsv`, `ml_expanded_12landmarks.tsv`):**
  1. **Step 1 (`Node6`, `Asparagales18_MRCA`):** Pre-heme **`S456`** (`PP = 0.989`) on the ancestral **`M222` (`PP = 0.964`) / `A326` (`0.988`)–`S327` (`0.932`) / `S391` (`0.799`)–`L394` (`0.936`)** scaffold. **`Node251` (`Iridaceae_SLF + Crocus`)** reconstructs **`S456` (`PP = 0.993`, `P = 0.007`)**, supporting secondary **`S456 → P456` reversion** in *Crocus tommasinianus*.
  2. **Step 2 (`Node5`, `Iris_CYP736D_MRCA`):** Distal active-site remodeling **`M222L` (`PP = 0.990`), `V326` (`0.996`)–`F327` (`0.999`), `L391` (`0.996`)–`V394` (`0.997`)–`I395` (`0.984`)** while retaining **`S456` (`PP = 0.996`)**.
  3. **Derived subgenus *Limniris* switch (`Node259`):** **`S456 → Y456` (`PP = 1.000`)** with all other `11/12` `BcIFS` landmarks conserved (`ml_expanded_12landmarks.tsv`).
- **PEINT (`peint.ckpt`, `vep.ckpt`) + base `ESM-2 150M` site-456 epistasis pilot (`M2` tier; RTX 5090, [`peint_epistasis/run_peint_cyp736_epistasis.py`](peint_epistasis/run_peint_cyp736_epistasis.py), [`peint_epistasis/peint_epistasis_summary.json`](peint_epistasis/peint_epistasis_summary.json)):**
  - Across evolutionary branch lengths `t ∈ {0.1, 0.3, 0.5, 1.0}`, long-range epistatic coupling between site `456` (`P/S/Y`) and the 5 distal Step-2 substitutions (`V326–F327`, `L391–V394–I395`) is negligible (`|dd_epistasis_S_minus_P| ≤ 0.0002` per-site nats in both `peint.ckpt` and `vep.ckpt`).
  - In base `ESM-2 150M` masked-marginal scans across all 4 real orthologs (`BcIFS` WT `S456`, *I. macrosiphon* WT `Y456`, *Eleutherine* WT `S456`, *Crocus* WT `P456`), `P456` ranks `#1`, `S456` (`−2.73` to `−3.18` nats vs. `P456`) and `T456` (`−3.50` to `−4.29` nats) are mild, whereas **`Y456` is heavily penalized (`−7.64` to `−8.64` nats vs. `P456`, rank `#15–#16`)**, prioritizing `S456P/Y` and Step-1 orthologs for wet-lab assay.

## `3Di` Structural Alphabet Synthesis

See [`structural-alphabet.md`](structural-alphabet.md). Clarifies the `NEXT-E` `5OHXS` Fisher exact `p` distinction at column `363` (`AA` `J = 0.8333`, `p = 0.07143` vs. exact `3Di` `J = 0.3333`, `p = 0.21429`) and synthesizes Foldseek `3Di`, `3Dn`, and M-CSA/`EnzyMM` functional-atom templates.

## Glossary

- **`5OHXS`:** Xanthotoxin 5-hydroxylase (`CYP71AZ`/`CYP82` regioselectivity benchmark in `NEXT-E`).
- **`ACD`:** AnyoneCanDock P450 docking wrapper (`vina`/`gnina`/`vinaxb`).
- **`AOS`:** Allene oxide synthase (`CYP74A`, atypical non-monooxygenase plant P450).
- **`CCD`:** PDB Chemical Component Dictionary three- to five-character ligand ID.
- **`DCC_Rfree`:** Recalculated validation `Rfree` from wwPDB Data Consistency Check.
- **`Distal_10A`:** Residues within `10 Å` of heme iron on the distal (active-site) side.
- **`EXXR+8` / `EXXR+11`:** Positions `8` and `11` residues C-terminal to the conserved K-helix `E` of `ExxR` (lining `SRS5`).
- **`IFS`:** Isoflavone synthase (oxidative 1,2-aryl migration of flavanones).
- **`LVT` / `L–V–T` triad:** `SRS5` (`EXXR+8`, `EXXR+11`) + `SRS6` (`5YLW` pos `480`) motif shared by `CYP93C` and `BcIFS`.
- **`RSCC` / `RSR`:** Real-space correlation coefficient / real-space R-factor quantifying ligand fit to electron density.
- **`WS2`:** External Linux CPU/GPU workstation reserved for heavy `ACD`, MD, and `IQ-TREE2` jobs.

## Status & Reproduction

Full file inventory with separate deliverable vs. package statuses in [`manifest.tsv`](manifest.tsv). Package statuses: **Package X (`partial`)**, **Package XIII (`partial`)**, **Package XVI (`partial`)**. All five scripts carry PEP 723 inline dependencies:

```bash
uv run PHASE-V/build_phase_v_panels.py --base-dir . --out-dir PHASE-V
uv run PHASE-V/fetch_reference.py --out results/phase-v/references --manifest-out PHASE-V/reference_retrieval_manifest.json
uv run PHASE-V/audit_density_wwpdb.py --out-dir PHASE-V --cache-dir results/phase-v/wwpdb_cache
uv run PHASE-V/rice_cyp84_placement_nj.py --ref-dir results/phase-v/references --out-dir PHASE-V
uv run PHASE-V/audit_rice_385_msa.py --repo-root . --uniprot-tsv results/phase-v/rice_up000059680_pf00067.tsv --download --out-tsv PHASE-V/rice_385_msa_audit.tsv --manifest-out PHASE-V/rice_385_retrieval_manifest.tsv
```
