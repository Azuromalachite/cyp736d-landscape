# Workstream D — Sequence-Mapped Structural Comparison

## Executed Comparisons ([`structural_comparisons_executed.tsv`](structural_comparisons_executed.tsv))
Executed [`compare_models.py`](compare_models.py) via [`run_panel_comparisons.py`](run_panel_comparisons.py) (pure-Python mmCIF/PDB + `numpy`) across five AlphaFold DB v6 `heme_free_AF` models (`pLDDT >= 70` confidence filter applied independently to predicted models) and two `heme_only_crystal` PDB structures: canonical plant P450 `5YLW` (*Salvia miltiorrhiza* CYP76AH1, `1.70 Å`) and controversial legume isoflavone synthase `8E83` (*Medicago truncatula* CYP93C20, `2.00 Å`, reported with a displaced/tilted heme).

### Key Empirical Findings (All Values Generated Directly in `structural_comparisons_executed.tsv`)
- **`heme_free_AF` vs. `heme_free_AF` `CYP736` fold conservation (`anchor` mode, `BcIFS` residue numbering, `pLDDT >= 70`):**
  - `AF-A0A4S4E4Q8` (*Camellia sinensis*) vs. `AF-A0A371G8U6` (*Mucuna pruriens* `CYP736A12`): core RMSD = `0.51 Å`, I-helix (`326–335`) = `0.29 Å`, proximal loop (`456–466`) = `0.12 Å`.
  - `AF-A0A4S4E4Q8` vs. `AF-A0A0E3SY51` (*Malus domestica* `CYP736A163`): core RMSD = `0.63 Å`, I-helix = `0.43 Å`, proximal loop = `0.31 Å`.
  - `AF-A0A4S4E4Q8` vs. **`AF-A0A0G7ZP13` (*Picea glauca* natural pre-heme `Ser` control):** core RMSD = `1.63 Å`, I-helix = `0.67 Å`, **proximal loop (`456–466`) = `0.29 Å`**. A natural pre-heme `Ser` alone does not distort the proximal Cys-loop backbone in `heme_free_AF` models.
- **Cross-state and experimental direct superposition (`direct` mode, aligned directly on each reference's conserved I–K core `161..31` residues upstream of `[A-Z]F..G.R.C.G`, native numbering):**
  - `AF-A0A072UMR6` (*Medicago* `CYP93C20`, `heme_free_AF`, `pLDDT >= 70`) vs. `5YLW` Chain A (`heme_only_crystal`): I–K core RMSD = `1.91 Å`, **proximal Cys-loop RMSD = `1.06 Å`**.
  - `AF-A0A072UMR6` vs. **`8E83` Chain A / B** (`99.1%` sequence identity, experimental crystal of the same enzyme): I–K core RMSD = `1.43 Å` / `1.52 Å` (I-helix = `1.38 Å` / `1.51 Å`, L-helix = `1.66 Å` / `1.52 Å`, C-term = `1.46 Å` / `1.68 Å`), whereas the **proximal Cys-loop (`PFGSGRRMCPG`) diverges by `11.30 Å` (Chain A) / `11.37 Å` (Chain B)**.
  - `5YLW` Chain A vs. `8E83` Chain A / B (`heme_only_crystal` vs. `heme_only_crystal`): proximal Cys-loop RMSD = `12.01 Å` / `11.49 Å`.
- **Pending:** 3D folding of `BcIFS` (`WYV92565.1`, not yet in AlphaFold DB) in both `heme_free` and `heme_bound` states via AlphaFold 3 or Boltz-2.

## Reproduction
Stage AlphaFold DB v6 `.cif` files (`https://alphafold.ebi.ac.uk/api/prediction/{ACC}`) in `models/` and PDB `.cif` files (`STR-R01/structures/`), then run (Python 3.10+ with `numpy`):
```bash
python3 LANDSCAPE/D/run_panel_comparisons.py --afdb-dir models --pdb-dir STR-R01/structures --work-dir results/d_work --out-tsv LANDSCAPE/D/structural_comparisons_executed.tsv
```
