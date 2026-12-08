# cyp736d-landscape

Quantitative structural baseline (`STR-R01`, `STR-R02`) and evolutionary sequence mining (`MIN-R01`, `MIN-R02`) comparing the controversial `CYP93C` structure (`8E83`) against the global experimental P450 heme-geometry distribution and mapping the evolutionary boundary of `CYP736D` (`BcIFS` / `WYV92565.1`).

---

## Repository Structure

```text
STR-R01/   Reproducible structural audit of 8E83 vs. 5YLW, 4G46, 4G47, 7TEF, 1DT6
STR-R02/   Global PDB P450 heme geometry atlas (511 chains / 279 PDBs / 162 unique CYPs)
MIN-R01/   Curated functional seed sequences across CYP736, CYP93C, CYP71F53, CtF6H
MIN-R02/   MMseqs2 (UniRef100) + NCBI monocot homology mining & motif/insertion scan
```

*(Raw `.cif` / `.cif.gz` coordinate archives are excluded by `.gitignore` and fetched reproducibly via RCSB PDB.)*

---

## Key Empirical Findings (Phase I & II)

### 1. `STR-R01` — `8E83` vs. Canonical & Rebuttal References
- **`Fe–Sγ` (`Cys449`) in `8E83` is stretched to `2.561 Å` (Chain A) and `2.622 Å` (Chain B)**, vs. `2.288–2.394 Å` in `4G46`, `4G47`, `5YLW` (`2.343 Å`), and `7TEF` (`2.394 Å`).
- **`SO4 601` directly contacts `Arg446` and `Arg447`** (`Arg446.N → SO4 601.O1` at `2.97 Å` in Chain A; `Arg446.NH1 → SO4 601.O3` at `3.08 Å` in Chain B). In Chain B (`Cα` RMSD vs. Chain A = `0.798 Å` over 456 `Cα`), `Arg446` is pulled away from heme `O1D` (`3.86 Å`), shifting propionate coordination onto backbone amides (`Leu439.N`, `Leu440.N`).
- See [`STR-R01/str_r01_audit.md`](STR-R01/str_r01_audit.md).

### 2. `STR-R02` — Global PDB P450 Heme Geometry Atlas
- **Dataset:** **511 heme chains** across **279 experimental PDB entries** ($\le 2.8\text{ \AA}$), covering **162 non-redundant UniProt CYP enzymes** plus `SO4`-containing P450s.
- **Non-redundant `Fe–Sγ` distribution:** `p05 = 2.216 Å` · `p25 = 2.298 Å` · **`Median = 2.343 Å`** · `p75 = 2.405 Å` · **`p95 = 2.525 Å`** · `p99 = 2.707 Å`.
- `8E83` (`2.561 / 2.622 Å`) lies **above the 95th percentile (`>p95`)**, while `5YLW` (`2.343 Å`) sits exactly at the PDB median.
- **Sulfate null test:** Chains with `SO4` within `4.5 Å` of the proximal Cys-loop (`n = 103`) show median `Fe–Sγ = 2.322 Å` (`p95 = 2.473 Å`) vs. `2.348 Å` without `SO4` (`n = 140`). Presence of `SO4` near the Cys-loop does not globally stretch `Fe–Sγ` across the PDB.
- See [`STR-R02/str_r02_summary.md`](STR-R02/str_r02_summary.md) and [`STR-R02/str_r02_heme_atlas.csv`](STR-R02/str_r02_heme_atlas.csv).

### 3. `MIN-R01 / MIN-R02` — `CYP736D` (`BcIFS`) Evolutionary Boundary & Motifs
- **UniRef100 MMseqs2 (`6,947` hits):** Top hit to `WYV92565.1` (`BcIFS`, *Iris domestica*, 531 aa) is `UPI00155A06C3` at **49.7% identity**; annotated `CYP736A/B/C/E` homologs sit at **43–46% identity**, with **0** `CYP736D` entries in UniProtKB.
- **Diagnostic `Ser456` motif:** `WYV92565.1` carries **`SFGSGRRICIG`** (`Ser456` immediately preceding `FxxGxRxCxG`). Across 236 motif-matching UniProt `CYP736` sequences, **232 / 236 (98.3%) have `Pro`**; only 1 entry (`A0A0G7ZP13`, *Picea glauca* `CYP736B6`, 23.2% identity) has `Ser`.
- **Structural length difference:** `WYV92565.1` carries an extended 43-aa N-terminal leader before the `PLPPG` hinge and a polar `Gln/Glu`-rich segment (`271–288`) relative to `CYP736A12` (`A0A371G8U6`).
- See [`MIN-R02/bcifs_mmseqs2.md`](MIN-R02/bcifs_mmseqs2.md) and [`MIN-R02/analyze_cyp736_boundary.py`](MIN-R02/analyze_cyp736_boundary.py).
