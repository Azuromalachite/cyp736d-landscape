# ACT-BENCH-R01 — Coordinate-Level QC & Pre-Freeze Panel Audit

Parent benchmark specification: [`proposals/ACT-BENCH-p450-complex-benchmark.md`](../proposals/ACT-BENCH-p450-complex-benchmark.md). Executed directly from RCSB experimental mmCIF coordinates and RCSB Chemical Component Dictionary (CCD) descriptors (full per-chain outputs and SHA-256 checksums archived in [`bench_r01_audit.json`](bench_r01_audit.json)).

Metric definitions: `Signed Fe OOP` is Fe displacement from the heme N4 plane (`+` = proximal toward Cys Sγ, `-` = distal toward active site); `no_struct_conn_FE_SG_link` indicates the deposited mmCIF omits an explicit `_struct_conn` (`metalc`/`covale`) record between `HEM.FE` and `CYS.SG` (common in older entries such as `2CPP` and `6A15` and recorded as an informational flag unless paired with `Fe–Sγ > 2.60 Å`). Formal panel freeze remains pending wwPDB real-space density (RSCC/RSR) inspection and final `8X3E` holdout eligibility review.

| PDB | Role | Enzyme | Res (Å) | R-free | Chains (Primary) | CCD Ligand (Name, Heavy Atoms, Occ) | Closest Atom → Fe (Å) | Key N/O Polar Contact (≤3.5 Å) | Fe–Sγ (Å) | Signed Fe OOP (Å) | Distal Water (Å) | QC Decision | Flags (All Chains) |
| :--- | :--- | :--- | :---: | :---: | :---: | :--- | :---: | :--- | :---: | :---: | :---: | :---: | :--- |
| `2CPP` | `development_control` | CYP101A1 P450cam | 1.63 | NA | 1 (A) | `CAM` (camphor, 11 heavy, occ=1.00) | `C5` (4.21) | `O` → `Tyr96.OH` (2.65 Å) | 2.20 | +0.43 | none | `pre_audit_pass` | A: no_struct_conn_FE_SG_link |
| `6A15` | `heldout_candidate` | Arabidopsis CYP90B1 | 1.79 | 0.187 | 1 (A) | `CLR` (cholesterol, 28 heavy, occ=1.00) | `C22` (4.07) | `O1` → `His385.NE2` (2.88 Å) | 2.38 | +0.26 | none | `pre_audit_pass` | A: no_struct_conn_FE_SG_link |
| `8X3E` | `heldout_candidate` | Taxus CYP725A4 | 2.50 | 0.311 | 1 (A) | `A1L3H` (taxa-4,11-diene, 20 heavy, occ=1.00) | `C19` (3.89) | none (nonpolar) | 2.69 | -0.07 | none | `pre_audit_caveats` | elevated_r_free (0.311); A: no_struct_conn_FE_SG_link; A: elongated_Fe_SG (2.694 Å) |
| `2VE3` | `heldout_candidate` | Cyanobacterial CYP120A1 | 2.10 | 0.267 | 2 (A) | `REA` (retinoic acid, 22 heavy, occ=1.00) | `C16` (4.37) | `O2` → `Gln345.NE2` (2.80 Å) | 2.56 | +0.29 | none | `pre_audit_pass` | none |
| `3G5H` | `heldout_candidate` | Mycobacterium CYP121A1 | 1.40 | 0.181 | 1 (A) | `YTT` (cyclo(L-Tyr-L-Tyr), 24 heavy, occ=1.00) | `CE1` (6.07) | `OB` → `Asn85.ND2` (2.97 Å) | 2.35 | +0.20 | 2.44 | `pre_audit_pass` | none |
| `8E83` | `stress_test_only` | Medicago CYP93C20 | 2.00 | 0.228 | 2 (A) | none | NA | NA | 2.56 | -0.09 | 2.51 | `stress_test_only` | B: elongated_Fe_SG (2.622 Å); stress_test_no_native_substrate |

## Pre-Freeze Coordinate Audit Summary

- **Setup positive control (`2CPP`, P450cam + camphor `CAM`):** High-spin 5-coordinate heme (`Fe–Sγ = 2.20 Å`, `Signed Fe OOP = +0.43 Å`, no distal water), `C5 → Fe = 4.21 Å`, and `O → Tyr96.OH = 2.65 Å` (`2CPP` was deposited in 1987, prior to `R-free` reporting).
- **Held-out complexes passing coordinate pre-audit (`6A15`, `2VE3`, `3G5H`):** Full ligand occupancy (`1.00`), no ligand altlocs, distal-face placement confirmed, and resolved polar anchors: `6A15` (`CLR` cholesterol: `O1` → `His385.NE2` 2.88 Å); `2VE3` (`REA` retinoic acid: `O2` → `Gln345.NE2` 2.80 Å); `3G5H` (`YTT` cyclo(L-Tyr-L-Tyr): `OB` → `Asn85.ND2` 2.97 Å). (For `2VE3`, Chain A has `Fe–Sγ = 2.56 Å` and Chain B has `Fe–Sγ = 2.31 Å`; predeclare Chain A or ensemble weighting prior to benchmark freeze.)
- **Pre-freeze caveat on `8X3E` (*Taxus* CYP725A4 + taxa-4,11-diene `A1L3H`):** Ligand occupancy is `1.00` (20 heavy atoms, `C19 → Fe = 3.89 Å`), but `R-free = 0.311` is elevated, `_struct_conn` lacks an `FE–SG` link, and `Fe–Sγ = 2.69 Å` (`Signed Fe OOP = -0.07 Å`). Evaluate wwPDB RSCC/RSR and decide whether to retain with caveats or substitute before locking `ACT-BENCH-R02`.
- **Stress test (`8E83`, *Medicago* CYP93C20):** No native substrate; Chain A `Fe–Sγ = 2.56 Å`, Chain B `Fe–Sγ = 2.62 Å` (distal aqua ligand `2.51 Å` / `2.47 Å`).

## Reproduction
Requires Python 3.10+ (stdlib only) and outbound HTTPS access to RCSB PDB:
```bash
python3 ACT-BENCH/audit_bench_r01.py --download
```
