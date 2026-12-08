# STR-R02 Global PDB P450 Heme Geometry Atlas

- **Structures analyzed:** **511** heme chains across **279** experimental PDB entries (≤ 2.8 Å; 3 of 282 selected entries excluded and logged in `skipped_entries.json`).
- **Non-redundant CYP background (excluding `8E83`):** **159** unique UniProt CYP enzymes (mapped strictly to the proximal `Cys` polymer chain/domain, eliminating non-CYP redox-partner double-counting).
- **Signed `Fe OOP` convention:** `+` = proximal doming toward `Cys Sγ`; `-` = distal displacement toward the active site.
- **Core superposition:** 16-residue proximal Cys-loop + L-helix `Cα` core (`Cys-2 .. Cys+13`) superposed onto canonical plant P450 `5YLW` Chain A.

## Empirical Background Distribution (Non-Redundant UniProt CYPs, Excluding `8E83`)

| Metric | p05 | p25 | Median (p50) | p75 | p95 | p99 | 8E83 (A / B) | 5YLW (A) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Fe–Sγ (Å)** | 2.215 | 2.300 | 2.342 | 2.398 | 2.511 | 2.721 | 2.561 / 2.622 | 2.343 |
| **Signed Fe OOP (Å)** | -0.002 | +0.048 | +0.109 | +0.182 | +0.302 | +0.374 | -0.087 / -0.080 | +0.238 |
| **Heme–Cys-Loop Angle (°)** | 77.8 | 84.2 | 86.2 | 88.6 | 89.7 | 89.9 | 52.9 / 54.2 | 86.2 |
| **Heme–L-Helix Angle (°)** | 75.3 | 79.3 | 82.9 | 86.0 | 89.2 | 89.9 | 50.4 / 49.9 | 75.3 |
| **Fe Shift vs. 5YLW (Å)** | 0.20 | 0.34 | 0.48 | 0.72 | 0.98 | 1.15 | 3.56 / 3.46 | 0.00 |
| **Heme Tilt vs. 5YLW (°)** | 2.0 | 5.3 | 6.8 | 8.8 | 13.8 | 18.6 | 41.6 / 41.3 | 0.0 |
| **Fe B / Protein CA B** | 0.57 | 0.67 | 0.73 | 0.80 | 0.94 | 1.30 | 0.80 / 0.78 | 0.54 |

## Stratified `Fe–Sγ` Sensitivity Checks (Non-Redundant Background, Excluding `8E83`)

| Subset | n (UniProt) | Median Fe–Sγ (Å) | p95 Fe–Sγ (Å) | Max Heme Tilt vs. 5YLW (°) |
| :--- | :---: | :---: | :---: | :---: |
| All non-redundant CYPs | 159 | 2.342 | 2.511 | 20.4 |
| High resolution (≤ 2.0 Å, matching `8E83`) | 108 | 2.346 | 2.503 | 19.2 |
| Aqua-coordinated (`Water (HOH)`, matching `8E83`) | 77 | 2.340 | 2.491 | 19.2 |
| Eukaryotic CYPs | 41 | 2.347 | 2.443 | 11.8 |
| Explicit `_struct_conn` `FE–SG` link present | 135 | 2.334 | 2.471 | 20.4 |
| No `_struct_conn` `FE–SG` link | 32 | 2.379 | 2.769 | 14.5 |

## Proximal Sulfate (`SO4`) Comparison (Deduplicated & Paired Within-Enzyme Tests)

Chains where `SO4` coordinates the distal active-site face (e.g., `1PHE`, where `SO4` is the distal axial ligand at `2.014 Å`) and `8E83` itself are excluded from the background test arms. Across all redundant chains with proximal `SO4` (`n = 90`), just 15 unique UniProt enzymes are represented (top contributor: `P9WPP7` = 43 chains, `O87605` = 14 chains, `P0A514` = 6 chains); all hypothesis tests below therefore deduplicate identically to 1 chain per UniProt enzyme or pair within the same enzyme.

- **Per-UniProt deduplicated `SO4` near Cys-loop (`n = 15`) vs. no `SO4` (`n = 136`):** median `Fe–Sγ` = **2.302 Å** vs. **2.346 Å** (Hodges–Lehmann Δ = `-0.034 Å`, 95% bootstrap CI `[-0.071, +0.037] Å`, two-sided Mann–Whitney U `p = 0.098`).
- **Per-UniProt deduplicated `SO4` near Cys-loop (`n = 15`) vs. `SO4` elsewhere in crystal (`n = 34`):** median `Fe–Sγ` = **2.302 Å** vs. **2.332 Å** (Hodges–Lehmann Δ = `-0.027 Å`, two-sided Mann–Whitney U `p = 0.329`).
- **Within-enzyme paired Wilcoxon signed-rank test (`n = 11` enzymes with both states):** median within-enzyme Δ(`SO4 near loop` − `no SO4 near loop`) = **`-0.008 Å`** (two-sided `p = 0.894`).

## Top 10 Outliers in Heme Tilt vs. `5YLW` (All Chains)

| PDB | Chain | Res (Å) | Heme Tilt vs. 5YLW (°) | Fe Shift vs. 5YLW (Å) | L-Helix Angle (°) | Fe–Sγ (Å) | SO4 Near Loop | Distal Ligand |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| 8E83 | A | 2.00 | 41.6 | 3.56 | 50.4 | 2.561 | Yes | Water (HOH) |
| 8E83 | B | 2.00 | 41.3 | 3.46 | 49.9 | 2.622 | Yes | Water (HOH) |
| 9ULW | A | 2.62 | 20.4 | 1.01 | 89.2 | 2.319 | No | None (>3.2 Å) |
| 4TPN | A | 1.18 | 19.2 | 0.89 | 82.8 | 2.408 | No | Water (HOH) |
| 4TPO | A | 1.23 | 19.0 | 0.92 | 82.7 | 2.399 | No | Water (HOH) |
| 6G5O | A | 2.25 | 18.1 | 1.24 | 83.7 | 2.313 | No | Water (HOH) |
| 9ULW | B | 2.62 | 17.5 | 1.12 | 88.6 | 2.424 | No | None (>3.2 Å) |
| 3DBG | B | 2.60 | 16.8 | 0.93 | 74.7 | 2.385 | No | None (>3.2 Å) |
| 3DBG | A | 2.60 | 16.6 | 0.89 | 74.6 | 2.329 | No | None (>3.2 Å) |
| 6G5O | B | 2.25 | 16.3 | 1.14 | 85.1 | 2.296 | No | Water (HOH) |

## Top 20 Longest `Fe–Sγ` Chains (`≥ 2.50 Å`)

| PDB | Chain | Res (Å) | Fe–Sγ (Å) | FE–SG Link | Heme Tilt vs. 5YLW (°) | SO4 Near Loop | Distal Ligand |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| 7KVK | B | 2.55 | 2.956 | No | 11.6 | No | Organic/Type-II (X7J) |
| 8HG9 | A | 2.79 | 2.803 | No | 4.9 | No | None (>3.2 Å) |
| 8HG9 | B | 2.79 | 2.755 | No | 9.9 | No | None (>3.2 Å) |
| 6BLD | A | 2.00 | 2.741 | No | 6.4 | No | None (>3.2 Å) |
| 5IBI | A | 2.20 | 2.730 | No | 6.3 | Yes | Water (HOH) |
| 1F4T | A | 1.93 | 2.720 | No | 10.3 | No | Organic/Type-II (PIM) |
| 4GGV | A | 2.33 | 2.707 | No | 14.1 | No | Water (HOH) |
| 7R1I | C | 2.24 | 2.696 | Yes | 4.5 | No | Water (HOH) |
| 7R1I | B | 2.24 | 2.683 | Yes | 5.3 | No | Water (HOH) |
| 7ZSU | C | 2.20 | 2.682 | Yes | 7.5 | No | Organic/Type-II (JV3) |
| 9KG5 | A | 1.85 | 2.682 | Yes | 6.4 | No | None (>3.2 Å) |
| 7ZXD | C | 2.09 | 2.667 | Yes | 6.6 | No | Water (HOH) |
| 2VKU | A | 1.95 | 2.665 | No | 1.9 | No | None (>3.2 Å) |
| 1F4T | B | 1.93 | 2.636 | Yes | 9.3 | No | Organic/Type-II (PIM) |
| 3MZS | D | 2.50 | 2.623 | Yes | 10.5 | No | Organic/Type-II (HC9) |
| 8E83 | B | 2.00 | 2.622 | Yes | 41.3 | Yes | Water (HOH) |
| 7ZXD | B | 2.09 | 2.610 | Yes | 4.4 | No | Water (HOH) |
| 9KG5 | B | 1.85 | 2.610 | Yes | 6.4 | No | None (>3.2 Å) |
| 7ZSU | B | 2.20 | 2.608 | Yes | 10.0 | No | Organic/Type-II (JV3) |
| 4JLT | A | 2.14 | 2.576 | No | 6.5 | No | None (>3.2 Å) |
