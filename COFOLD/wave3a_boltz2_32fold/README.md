# Wave 3A Wild *Iris* CYP736D Local Unsteered Boltz-2.1 Co-Folding (`32` Folds, `M2`)

## Plain Summary

To test whether newly discovered wild *Iris* WGS `CYP736D` paralogs from [`MIN-R02/README.md`](../../MIN-R02/README.md) (`wave3a_iridaceae_wgs`) — specifically the **`89 kb` tandem `YCT` / `SCT` pair on *Iris foetidissima* `OZ123571.1`** and the *Iris potaninii* (`Pseudoregelia`) ortholog — perturb proximal heme or active-site geometry, we ran **32 local unsteered Boltz-2 folds** (`colabfold-cuda` Batch 71 `cf-af3 @ 9d7a5d9e2`, `cpp @ 27e5c37cc`, `--model=boltz2 --no-fp8 --recycles=3 --steps=200 --samples=1`, 4 proteins × 2 states [`apo +HEM` vs `holo +HEM+(2S)-naringenin`] × 4 seeds `101..104`, `93.61 s` total, `0` failures):

- **Canonical proximal heme across all `32/32` folds:** `Fe–Sγ` spans `2.323–2.380 Å` across all four enzymes and both apo/holo states (intrinsic heme-normal to L-helix angle `67.9°–69.9°`, `ipTM = 0.97–0.98`), replicating the canonical restoration seen in [`../local_boltz2_paired64/README.md`](../local_boltz2_paired64/README.md).
- **`Limniris Y456` (`TYR444` in *I. foetidissima* `OZ123571.1` `YCT`) swings outward rather than distorting the heme:** Across all `8/8` `ifoet_yct` folds, `TYR444.OH` sits `14.88–14.92 Å` from `Sγ` and `13.69–13.81 Å` from the nearest heme propionate (`+4.4 Å` further from `Sγ` than `SER456`/`SER449`/`SER430` at `10.37–10.47 Å`), while the tandem `SCT` paralog (`FLSFGSGKRMCVGMN`, `89 kb` downstream) matches `BcIFS` WT (`SER430.OG → Sγ = 10.43–10.47 Å`).
- **Unsteered `C2` chirality fidelity confounds `C3` vs. `C6` regioselectivity (`16` holo folds):** Without FK steering potentials, `10/16` (`62.5%`) holo folds preserve 3D `(2S)` CIP stereochemistry (`ifoet_yct` `4/4`, `bcifs_wt` `3/4`, `ifoet_sct` `2/4`, `ipot_sct` `1/4`). In **`10/10` stereochemically faithful `(2S)` folds**, `Fe–C3` (`4.425–8.080 Å`, median `5.399 Å`) is strictly shorter than `Fe–C6` (`7.897–11.710 Å`, median `9.136 Å`), whereas `C2 → (2R)` inversion accounts for all `3/16` folds where `Fe–C6 < Fe–C3` (`4.145–5.310 Å`).

> **Evidence Governance (`M2`):** All coordinates and distances are computational model predictions (`evidence_tier = M2`, unsteered local Boltz-2, resting-state `Fe`, no kinetic or catalytic proof). Raw `.cif` structures and `.a3m` MSA caches remain outside Git. Full per-fold metrics and `.cif` SHA-256 prefixes are recorded in [`summary_32fold.json`](summary_32fold.json).

## Group Medians (`4` Seeds per Group)

| Protein (`Wave 3A` Source) | State | `Cys−8` | `Fe–Sγ` (Å) | Heme–L-helix | `Oγ/OH → prop` (Å) | `Oγ/OH → Sγ` (Å) | `Lig → Fe` (Å) | `(2S)` CIP | Clashes `< 2 Å` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `bcifs_wt` (`WYV92565.1`) | apo / holo | `SER456` | `2.346 / 2.352` | `69.0° / 67.9°` | `11.59 / 11.48` | `10.47 / 10.40` | `— / 4.82` | `3/4` | `0 / 0` |
| `ipot_sct` (`GCA_061082515.1`) | apo / holo | `SER449` | `2.339 / 2.355` | `67.9° / 68.1°` | `11.56 / 11.47` | `10.41 / 10.37` | `— / 4.54` | `1/4` | `0 / 1` |
| `ifoet_yct` (`OZ123571.1` `YCT`) | apo / holo | **`TYR444`** | `2.359 / 2.353` | `68.6° / 68.9°` | **`13.69 / 13.81`** | **`14.92 / 14.88`** | `— / 5.22` | `4/4` | `0 / 1` |
| `ifoet_sct` (`OZ123571.1` `SCT`) | apo / holo | `SER430` | `2.332 / 2.338` | `69.9° / 69.5°` | `11.44 / 11.37` | `10.47 / 10.43` | `— / 5.00` | `2/4` | `0 / 0` |
