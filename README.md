# cyp736d-landscape

Quantitative structural baseline (`STR-R01`, `STR-R02`) and evolutionary sequence audit (`MIN-R01`, `MIN-R02`) testing whether the displaced heme configuration reported in the legume isoflavone synthase crystal structure `CYP93C` (PDB `8E83`, *Medicago truncatula*) represents an exceptional outlier against the global experimental P450 PDB background, alongside an evolutionary sequence boundary audit of the convergently evolved monocot isoflavone synthase `CYP736D` (`BcIFS` / `WYV92565.1`, *Iris domestica*, formerly *Belamcanda chinensis*).

---

## Scientific Context

Isoflavone biosynthesis via oxidative 1,2-aryl migration of flavanones evolved independently in legumes (`CYP93C`), monocots of the iris family (`CYP736D`, e.g., `BcIFS`), and wheat (`TaCYP71F53`), whereas flavanone 6-hydroxylases such as safflower `CtF6H` (`CYP706S4` / `CtCYP296`) act on the same flavanone substrate without aryl migration.

The `2.00 Å` crystal structure of *Medicago truncatula* `CYP93C` (`8E83`) sparked a mechanistic debate (Wang vs. Poulos) over whether its displaced, tilted heme and elongated proximal `Fe–Sγ` bond reflect an evolved catalytic specialization for aryl migration or a crystallization-induced inactive conformation associated with proximal sulfate (`SO4`) binding. Rather than jumping directly to docking or molecular dynamics, Phases I and II establish the empirical structural background across experimental P450s and map the surrounding `CYP736` sequence space.

---

## Repository Structure

```text
STR-R01/   Reproducible structural audit of 8E83 vs. 5YLW, 4G46, 4G47, 7TEF, 1DT6
STR-R02/   Global PDB P450 heme geometry atlas (511 chains / 279 PDBs / 159 non-redundant background CYPs)
MIN-R01/   PF00067-validated functional seed panel across CYP736, CYP93C, and tracked external targets
MIN-R02/   UniRef100 MMseqs2 homology search, top-4 P0 hit audit, pre-heme Ser456 & BLOSUM62 insertion scan
```

*(Raw `.cif` / `.cif.gz` coordinate files are excluded by `.gitignore` and fetched reproducibly from RCSB PDB.)*

---

## Key Empirical Findings (Phases I & II)

### 1. `STR-R01` — `8E83` vs. Canonical & Rebuttal References
- **Extreme heme tilt and iron displacement relative to `5YLW`:** Superposing the conserved 16-residue proximal Cys-loop + L-helix `Cα` core (`Cys-2 .. Cys+13`) onto canonical plant P450 `5YLW` Chain A yields Fe shifts of `0.21–0.35 Å` and heme normal tilts of `3.3°–6.9°` across all reference structures (`4G46`, `4G47`, `7TEF`, and `3.00 Å` historical reference `1DT6`). In contrast, **`8E83` is shifted by `3.56 Å` (Chain A) / `3.46 Å` (Chain B) and tilted by `41.6°` (Chain A) / `41.3°` (Chain B)**, with its heme–L-helix angle dropping to `50.4° / 49.9°` (vs. `71.3°–85.0°` in references).
- **Elongated proximal `Fe–Sγ` (`Cys449`) despite an explicit `_struct_conn` link:** `8E83` exhibits `Fe–Sγ = 2.561 Å` (Chain A) and `2.622 Å` (Chain B), compared with `2.288–2.394 Å` in `4G46`, `4G47`, `5YLW` (`2.343 Å`), and `7TEF` (`2.394 Å`), and `2.461 Å` in lower-resolution `1DT6` (`3.00 Å`). Iron is slightly displaced distally (`-0.087 / -0.080 Å`), whereas high-resolution references dome proximally (`+0.083` to `+0.238 Å`).
- **Proximal `SO4 601` perturbation of `Arg446` and `Arg447`:** `SO4 601` directly H-bonds the proximal Cys-loop in both chains (`Arg447.NE → SO4 601.O4` at `2.72 Å`, `Gly443.N` at `2.76 Å`, `Gly445.N` at `2.83 Å`, `Arg446.N` at `2.97 Å` in Chain A; `Arg447.NE` at `2.63 Å` and `Arg446.NH1 → SO4 601.O3` at `3.08 Å` in Chain B). In Chain B (`Cα` RMSD vs. Chain A = `0.798 Å` across 456 `Cα`), `Arg446.NH1` swings away from heme propionate `O1D` (`2.65 Å` in Chain A → `5.49 Å` in Chain B), shifting D-propionate coordination onto backbone amides (`Leu439.N`, `Leu440.N`).
- See [`STR-R01/str_r01_audit.md`](STR-R01/str_r01_audit.md) and [`STR-R01/str_r01_audit.json`](STR-R01/str_r01_audit.json).

### 2. `STR-R02` — Global PDB P450 Heme Geometry Atlas
- **Dataset:** **511 heme chains** across **279 experimental PDB entries** (≤ 2.8 Å; 3 of 282 selected entries lacked a canonical `HEM`–`CYS` pair and are logged in [`STR-R02/skipped_entries.json`](STR-R02/skipped_entries.json)), representing **159 non-redundant UniProt CYP enzymes** (excluding `8E83`, mapped strictly to the proximal `Cys` polymer chain/domain to eliminate redox-partner double-counting).
- **Non-redundant background (`n = 159`, excluding `8E83`):**
  - **`Fe–Sγ`:** `p05 = 2.215 Å` · `p25 = 2.300 Å` · **`Median = 2.342 Å`** · `p75 = 2.398 Å` · **`p95 = 2.511 Å`** · `p99 = 2.721 Å` (consistent across ≤ 2.0 Å, aqua-coordinated `Water (HOH)`, and eukaryotic subsets; notably, the top 7 longest `Fe–Sγ` chains in the atlas, `2.707–2.956 Å`, all lack an explicit `_struct_conn` `FE–SG` link).
  - **Heme tilt vs. `5YLW`:** `p05 = 2.0°` · **`Median = 6.8°`** · `p95 = 13.8°` · `p99 = 18.6°` · **maximum outside `8E83` = `20.4°`** (`11.8°` among eukaryotic CYPs). **`8E83` (`41.6° / 41.3°`) and its Fe shift (`3.56 / 3.46 Å` vs. background `p99 = 1.15 Å`, max `1.24 Å`) are unmatched across the entire atlas.**
- **Proximal `SO4` comparison (deduplicated & within-enzyme paired tests, excluding `8E83` and distal-`SO4` chains such as `1PHE`):**
  - Per-UniProt deduplicated `SO4` near Cys-loop (`n = 15`) vs. no `SO4` (`n = 136`): median `Fe–Sγ` = **`2.302 Å`** vs. **`2.346 Å`** (Hodges–Lehmann Δ = `-0.034 Å`, 95% bootstrap CI `[-0.071, +0.037] Å`, two-sided Mann–Whitney U `p = 0.098`).
  - Within-enzyme paired Wilcoxon signed-rank test (`n = 11` enzymes crystallized with both states): median Δ = **`-0.008 Å`** (`p = 0.894`).
  - Thus, proximal `SO4` alone does not systematically stretch `Fe–Sγ` across unrelated P450s; the combined `41°` tilt, `3.5 Å` Fe shift, and `Arg446`–`SO4` swap in `8E83` remain globally unique in the PDB.
- See [`STR-R02/str_r02_summary.md`](STR-R02/str_r02_summary.md) and [`STR-R02/str_r02_heme_atlas.csv`](STR-R02/str_r02_heme_atlas.csv).

### 3. `MIN-R01` & `MIN-R02` — Validated Seed Panel & `CYP736D` (`BcIFS`) Sequence Boundary
- **Validated seed library (`MIN-R01`):** 8 verified full-length P450 seeds passing automated `FxxGxRxCxG`, `ExxR`, Pro-rich hinge, length (`450–560 aa`), and 100%-identity deduplication gates (including `WYV92565.1` `BcIFS` and `8E83`'s *M. truncatula* `A0A072UMR6` / `Q49BZ0`), plus 4 tracked external-deposit targets (`IgCYP736D1`/`AB538229`, `LjCYP736A2`, `TaCYP71F53`, `CtF6H`/`CtCYP296`) in [`MIN-R01/min_r01_seed_manifest.csv`](MIN-R01/min_r01_seed_manifest.csv).
- **UniRef100 MMseqs2 (`6,947` hits) & Top-4 P0 audit:** Highest-identity hit to `WYV92565.1` (`BcIFS`, 531 aa) is `UPI00155A06C3` at **49.7% MMseqs2 identity** (rank #12 by E-value, `6.80e-139`; rank #1 by E-value is `A0A0G7ZNY2` at `5.79e-146`, `42.8%`). Recomputed with Needleman–Wunsch `BLOSUM62` affine-gap alignment, all four highest-identity hits (`UPI00155A06C3`, `UPI00155A9E82`, obsolete `A0A5B7AFN4` → UniParc `UPI0011B2A827`, and `A0A4S4E4Q8`) are **eudicots** (*Vitis riparia*, *Davidia involucrata*, *Camellia sinensis*) at `48.2–50.9%` aligned-column identity with canonical pre-heme `Pro` (`PFGSGRRGCPG` / `PFGAGRRGCPG`), Ala/Gly-rich I-helices (`AGSMDTSAT` / `AASMDTSAT` / `AASMDTSST`), and no `Gln/Glu` insertion. This `43–50%` gap matches the P450 Nomenclature Committee's family/subfamily boundary (`> 40%` family, `< 55%` subfamily).
- **Rare pre-heme `Ser456` variant:** `WYV92565.1` carries **`SFGSGRRICIG`** (`Ser456`). Across `236` motif-matching entries in the 250-entry UniProt `CYP736` set, **232 / 236 (98.3%) carry `Pro`** (`2 Leu`, `1 Ser` in *Picea glauca* `A0A0G7ZP13` at `42.0%` BLOSUM62 aligned-column identity, `1 Ala` in *Ziziphus jujuba* `A0A6P6G882` at `44.8%`).
- **Sequence-length differences (`BcIFS` vs. `CYP736A12` `A0A371G8U6`, `46.8%` BLOSUM62 aligned-column identity):** `WYV92565.1` has a **42-aa N-terminal leader** before `PLPPG` (residues `43–47`) and a polar/acidic `Gln/Glu`-rich internal region (`271–288`, containing `8-aa` `KQQQQHDR` and `4-aa` `GSVV` insertions).
- See [`MIN-R02/min_r02_summary.md`](MIN-R02/min_r02_summary.md), [`MIN-R02/bcifs_mmseqs2.md`](MIN-R02/bcifs_mmseqs2.md), and [`MIN-R02/top4_hits_summary.json`](MIN-R02/top4_hits_summary.json).

---

## Reproduction

All scripts require **Python 3.10+ (standard library only; no third-party packages required)**.

```bash
# 1. STR-R01: Download 6 reference mmCIFs and run structural audit
python STR-R01/audit_str_r01.py --download

# 2. STR-R02: (Optional) Refresh RCSB metadata & entry selection, then build global atlas
python STR-R02/fetch_atlas_metadata.py
python STR-R02/build_str_r02_atlas.py --download

# 3. MIN-R01: Refresh PF00067-filtered UniProt hits and validated seed FASTA/manifest
python MIN-R01/fetch_seeds.py
python MIN-R01/fetch_seed_fastas.py

# 4. MIN-R02: Run BLOSUM62 pre-heme/insertion audit and top-4 hit resolution
python MIN-R02/analyze_cyp736_boundary.py
python MIN-R02/investigate_top4_hits.py
```

*(On Windows PowerShell, set `$env:PYTHONIOENCODING="utf-8"` before running.)*
