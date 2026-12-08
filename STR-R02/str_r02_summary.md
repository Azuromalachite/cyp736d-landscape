# STR-R02 Global PDB P450 Heme Geometry Atlas

- Total heme chains analyzed: **511** across **279** PDB structures
- Non-redundant UniProt CYP enzymes: **162**

## Empirical Background Distribution (Non-Redundant UniProt CYPs)

| Metric | p05 | p25 | Median (p50) | p75 | p95 | p99 | 8E83 (A / B) | 5YLW (A) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Fe–Sγ (Å)** | 2.216 | 2.298 | 2.343 | 2.405 | 2.525 | 2.707 | 2.561 / 2.622 | 2.343 |
| **Fe out-of-N4-plane (Å)** | 0.009 | 0.051 | 0.103 | 0.181 | 0.299 | 0.356 | 0.087 / 0.08 | 0.238 |

## Does SO4 Near the Proximal Cys-Loop Shift Fe–Sγ?

- Chains with `SO4` within 4.5 Å of Cys-loop (`n = 103`): median `Fe–Sγ` = **2.322 Å** (p95 = 2.473 Å)
- Non-redundant chains without `SO4` (`n = 140`): median `Fe–Sγ` = **2.348 Å** (p95 = 2.510 Å)

## Top Outliers in `Fe–Sγ` (>= 2.50 Å)

| PDB | Chain | Res (A) | Fe–Sγ (A) | SO4 near loop? | Distal |
| :--- | :---: | :---: | :---: | :---: | :--- |
| 7KVK | B | 2.55 | 2.956 | False | ligand (X7J) |
| 8HG9 | A | 2.79 | 2.803 | False | empty_gt_3.2A () |
| 8HG9 | B | 2.79 | 2.755 | False | empty_gt_3.2A () |
| 6BLD | A | 1.997 | 2.741 | False | empty_gt_3.2A () |
| 5IBI | A | 2.2 | 2.73 | True | HOH (HOH) |
| 1F4T | A | 1.93 | 2.72 | False | ligand (PIM) |
| 4GGV | A | 2.331 | 2.707 | False | HOH (HOH) |
| 7R1I | C | 2.24 | 2.696 | False | HOH (HOH) |
| 7R1I | B | 2.24 | 2.683 | False | HOH (HOH) |
| 7ZSU | C | 2.2 | 2.682 | False | ligand (JV3) |
| 9KG5 | A | 1.85 | 2.682 | False | empty_gt_3.2A () |
| 7ZXD | C | 2.09 | 2.667 | False | HOH (HOH) |
| 2VKU | A | 1.95 | 2.665 | False | empty_gt_3.2A () |
| 1F4T | B | 1.93 | 2.636 | False | ligand (PIM) |
| 3MZS | D | 2.5 | 2.623 | False | ligand (HC9) |
| 8E83 | B | 2.0 | 2.622 | True | HOH (HOH) |
| 7ZXD | B | 2.09 | 2.61 | False | HOH (HOH) |
| 9KG5 | B | 1.85 | 2.61 | False | empty_gt_3.2A () |
| 7ZSU | B | 2.2 | 2.608 | False | ligand (JV3) |
| 4JLT | A | 2.14 | 2.576 | False | empty_gt_3.2A () |