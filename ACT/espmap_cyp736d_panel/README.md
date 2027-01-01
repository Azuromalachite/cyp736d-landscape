# CYP736D / IFS Flavonoid DFT Electrostatic-Potential Panel (`espmap 0.3.2`, `M2`)

## Plain Summary

Five CYP736D / legume IFS flavanone substrates, intermediates, and competing products were evaluated at **`B3LYP/def2-TZVP` (`--density-fit`, `680–723` basis functions)** on the `ρ = 0.002 e/bohr^3` electron-density isosurface using [`espmap 0.3.2`](https://github.com/Azuromalachite/espmap) (`v0.3.1-25-g979891ca03a2`, `PySCF 2.15.1`, `RDKit 2026.09.3`; `5/5` closed genus-0 valid meshes, `0` open/non-manifold edges; `evidence_tier = M2`):

| Ligand (`5/5` closed genus-0 valid meshes) | `V_min` / `V_max` (`kcal/mol`) | `σ²_tot` (`kcal²/mol²`) | Dipole (`D`) | Area (`Å²`) | HOMO / LUMO (`eV`) |
|---|---:|---:|---:|---:|---:|
| `2S_naringenin` | `-35.31` / `+68.12` | `254.78` | `2.46` | `265.02` | `-6.38` / `-1.69` |
| `2R_naringenin` | `-35.34` / `+67.75` | `254.80` | `2.46` | `265.02` | `-6.38` / `-1.69` |
| `2_hydroxyisoflavanone` | `-39.36` / `+67.10` | `304.99` | `2.44` | `269.78` | `-6.31` / `-1.69` |
| `genistein` | `-38.76` / `+69.19` | `274.06` | `1.41` | `257.77` | `-6.14` / `-1.79` |
| `6_hydroxynaringenin` | `-33.51` / `+67.54` | `209.66` | `2.01` | `271.42` | `-5.96` / `-1.78` |

## Key Findings & Scope Caveats (`M2`)

1. **Enantiomer calibration check:** `(2S)`- and `(2R)`-naringenin match within `0.008 kcal/mol` total energy (`-955.325629` vs. `-955.325642 Ha`), identical dipole (`2.4647 D`), area (`265.021 Å²`), HOMO/LUMO (`-6.38 / -1.69 eV`), and `σ²_tot` (`254.78` vs. `254.80 kcal²/mol²`). Any enantioselectivity in `BcIFS` or `CYP93C` therefore originates in 3D active-site chiral complementarity rather than intrinsic ligand polarity.
2. **IFS aryl-migration trajectory sharpens electrostatic contrast:** `(2R,3S)`-2-hydroxyisoflavanone exhibits the deepest negative potential well (`V_min = -39.36 kcal/mol`), the largest total ESP variance (`σ²_tot = 304.99 kcal²/mol²`, `+20%` vs. naringenin), and flips the surface from positive-majority (`53.3%` positive in naringenin) to negative-majority (`53.7%` negative, `V_p50 = -1.71 kcal/mol`). Dehydration to planar `genistein` cuts the net dipole nearly in half (`2.46 → 1.41 D`) while sharpening both extrema (`-38.76` / `+69.19 kcal/mol`).
3. **Competing A-ring C6-hydroxylation diverges electrostatically:** `6-hydroxynaringenin` flattens the electrostatic variance (`209.66 kcal²/mol²`, `-31%` vs. `2-hydroxyisoflavanone`) and raises the HOMO (`-5.96 eV`).
4. **Scope boundary:** Single lowest-energy `MMFF94s` conformer per ligand in vacuum (no PCM reaction field or conformer Boltzmann averaging yet; raw `.npz` meshes, `.html` views, and `.png` renders remain outside Git). Full machine-readable metrics: [`espmap_cyp736d_summary.json`](espmap_cyp736d_summary.json).
