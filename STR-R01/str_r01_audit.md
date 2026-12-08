# STR-R01 Structural Audit (`8E83` vs. P450 References)

Metric definitions: `Fe OOP` is signed iron out-of-N4-plane displacement (`+` = proximal toward Cys Sγ, `-` = distal); `L-Helix Angle` is the angle between the heme normal and the conserved L-helix axis (`Cα[Cys+3] → Cα[Cys+14]`); `Fe Shift / Tilt vs. 5YLW` superposes the 16-residue proximal Cys-loop + L-helix Cα core (`Cys-2 .. Cys+13`) onto canonical plant P450 `5YLW` Chain A. `1DT6` (`3.00 Å`) is included as a historical CYP2C5 reference from the Wang–Poulos discussion and exceeds the `≤ 2.8 Å` cutoff used in `STR-R02`.

| PDB | Res (Å) | R-free | Chain | Fe–Sγ (Å) | FE–SG Link | Signed Fe OOP (Å) | L-Helix Angle (°) | Fe Shift / Tilt vs. 5YLW | Fe B / Prot B | Closest Distal (<4.5 Å) | Propionate Polar Contacts (≤3.5 Å) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :--- |
| 1DT6 | 3.00 | 0.313 | A | 2.461 (Cys432) | Yes | -0.165 | 71.3 | 0.35 Å / 4.2° | 33.7 / 54.2 | None (<4.5 Å) | O1A–His365.NE2 (3.00 Å); O1A–Arg430.O (3.34 Å); O1D–Arg124.NH1 (3.09 Å); O2A–His365.NE2 (3.02 Å); O2A–Arg430.O (3.03 Å) (+6 more) |
| 4G46 | 1.52 | 0.172 | A | 2.288 (Cys345) | Yes | +0.190 | 77.0 | 0.22 Å / 3.3° | 6.2 / 7.6 | Water (HOH) 1229.O (2.414 Å, occ=1.00) | O1A–Arg286.NH2 (2.78 Å); O1D–His343.ND1 (2.96 Å); O2A–Arg286.NH1 (2.89 Å); O2D–His343.ND1 (2.97 Å); O2D–Met62.SD (3.42 Å) |
| 4G47 | 1.34 | 0.177 | A | 2.352 (Cys345) | Yes | +0.201 | 76.1 | 0.22 Å / 3.6° | 8.7 / 10.1 | Water (HOH) 1093.O (2.411 Å, occ=1.00) | O1A–Arg286.NH2 (2.75 Å); O1D–His343.ND1 (2.79 Å); O2A–Arg286.NH1 (2.87 Å); O2D–His343.ND1 (3.26 Å); O2D–Met62.SD (3.35 Å) |
| 5YLW | 1.70 | 0.168 | A | 2.343 (Cys437) | Yes | +0.238 | 75.3 | 0.00 Å / 0.0° | 6.5 / 12.1 | Water (HOH) 771.O (2.355 Å, occ=1.00) | O1A–Arg369.NH2 (2.81 Å); O1D–Arg124.NH1 (2.86 Å); O2A–Arg369.NE (2.88 Å); O2A–Arg95.NH2 (2.89 Å); O2A–Arg95.NH1 (2.98 Å) (+10 more) |
| 7TEF | 1.98 | 0.213 | A | 2.394 (Cys394) | Yes | +0.083 | 85.0 | 0.21 Å / 6.9° | 17.6 / 21.2 | Water (HOH) 753.O (2.462 Å, occ=1.00) | O1A–Arg326.NH2 (2.59 Å); O2A–Arg326.NH1 (2.76 Å); O2A–Arg326.NH2 (3.33 Å); O1A–Gln72.NE2 (3.50 Å); O1D–Gln72.NE2 (3.08 Å) (+1 more) |
| 8E83 | 2.00 | 0.228 | A | 2.561 (Cys449) | Yes | -0.087 | 50.4 | 3.56 Å / 41.6° | 22.8 / 28.7 | Water (HOH) 914.O (2.507 Å, occ=1.00) | O1A–Arg433.NH1 (2.75 Å); O1D–Arg446.NH1 (2.65 Å) |
| 8E83 | 2.00 | 0.228 | B | 2.622 (Cys449) | Yes | -0.080 | 49.9 | 3.46 Å / 41.3° | 34.6 / 44.6 | Water (HOH) 849.O (2.468 Å, occ=1.00) | O1A–Arg433.NH1 (2.47 Å); O1D–Leu440.N (3.18 Å); O1D–Leu439.N (3.25 Å); O2D–Leu439.N (2.93 Å) |

## Proximal Sulfate (`SO4`) & Conserved Arginine Audit (`8E83`)

- **Chain A vs. Chain B backbone difference:** `Cα` RMSD = **0.798 Å** across 456 aligned residues.
- **Chain A proximal `SO4` contacts (≤4.0 Å):** `Arg447.NE` → `SO4 601(A).O4` (2.72 Å); `Gly443.N` → `SO4 601(A).O3` (2.76 Å); `Gly445.N` → `SO4 601(A).O2` (2.83 Å); `Arg446.N` → `SO4 601(A).O1` (2.97 Å); `Arg447.N` → `SO4 601(A).O4` (3.01 Å).
- **Chain A proximal `Arg` → heme propionate distances:** `Arg433.NH1` → `O1A` (2.75 Å); `Arg446.NH1` → `O1D` (2.65 Å).
- **Chain B proximal `SO4` contacts (≤4.0 Å):** `Arg447.NE` → `SO4 601(B).O2` (2.63 Å); `Arg447.NH2` → `SO4 601(B).O1` (2.90 Å); `Arg446.NH1` → `SO4 601(B).O3` (3.08 Å); `Gly443.N` → `SO4 601(B).O3` (3.10 Å); `Arg447.N` → `SO4 601(B).O2` (3.11 Å).
- **Chain B proximal `Arg` → heme propionate distances:** `Arg433.NH1` → `O1A` (2.47 Å); `Arg446.NH1` → `O1D` (5.49 Å).
