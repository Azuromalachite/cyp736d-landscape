# Phase V Landmark Covariation, Phylogenetic Background Null & Clade-Confounding Pilot

**Evidence tier:** `H` (sequence, phylogeny, and statistical audit on committed files; not biochemical or catalytic proof).

**Bottom line.** Re-auditing the committed `NEXT-E` 4-landmark (`T330/L391/I395/S456`) 6-pair table (`n = 221`) through [`../../src/cyp_landscape/statistics.py`](../../src/cyp_landscape/statistics.py) reproduces all unweighted and 90%-cluster-weighted entropies, mutual information (`MI`), and normalized mutual information (`NMI`) within `4.73e-5` (exact 4-decimal rounding agreement). On the 261-taxon ML phylogeny (`total tree length = 74.0603`), whole-chain 400-dimensional amino-acid dipeptide Euclidean distances for the convergent IFS pairs (`BcIFS` vs. `GeCYP93C2` at `0.060016`; `BcIFS` vs. `MtCYP93C20` at `0.060933`) fall near the middle of tree-distance- and length-matched background pairs (`44.5–45.5%` and `50.9–53.4%`, respectively, across `tree_rel_tol ∈ {0.05, 0.10}` and both the `261`-taxon panel and `254`-taxon clean-sequence-QC slice), showing **no** whole-chain compositional convergence beyond phylogenetic background. Finally, evaluating `match_of_12` on the 14-taxon landmark panel with `clade` as the lineage block confirms fail-closed handling of complete clade confounding (`informative_blocks = 0`, `p_two_sided = None`), while Wilson 95% confidence intervals quantify wide small-sample uncertainty on lineage-level proportions (`4/4` Step-2 conservation: `[0.510, 1.000]`).

Machine-readable output: [`landmark_covariation_and_null_pilot.json`](landmark_covariation_and_null_pilot.json), generated deterministically offline by [`../audit_landmark_covariation_pilot.py`](../audit_landmark_covariation_pilot.py) using [`../../src/cyp_landscape/statistics.py`](../../src/cyp_landscape/statistics.py) and [`../../src/cyp_landscape/provenance.py`](../../src/cyp_landscape/provenance.py) after verifying SHA-256 digests of all 6 committed input files.

## Part A. Re-Audit of Committed `NEXT-E` 4-Landmark 6-Pair MI (`n = 221`)

Inputs: [`../../NEXT-E/results/functional_group_cyp736_4site_combos.tsv`](../../NEXT-E/results/functional_group_cyp736_4site_combos.tsv) (`34` distinct `T330-L391-I395-S456` combinations summing to `221` raw sequences and `130.0` 90%-identity cluster weight) cross-checked against [`../../NEXT-E/results/functional_group_cyp736_4site_mi.tsv`](../../NEXT-E/results/functional_group_cyp736_4site_mi.tsv) via `weighted_entropy_and_mi`.

| Pair | Raw `H(A)` | Raw `H(B)` | Raw `MI` (bits) | Raw `NMI` | Wt `H(A)` | Wt `H(B)` | Wt `MI` (bits) | Wt `NMI` | Max `|Δ|` vs. `NEXT-E` TSV |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `L391/I395` | 1.4732 | 2.0296 | 0.2731 | 0.1854 | 1.6672 | 2.1537 | 0.2047 | 0.1228 | `4.35e-5` |
| `T330/I395` | 0.7671 | 2.0296 | 0.1273 | 0.1660 | 0.4787 | 2.1537 | 0.0671 | 0.1402 | `4.35e-5` |
| `T330/S456` | 0.7671 | 0.1578 | 0.0309 | 0.1960 | 0.4787 | 0.2158 | 0.0461 | 0.2134 | `4.29e-5` |
| `I395/S456` | 2.0296 | 0.1578 | 0.0575 | 0.3645 | 2.1537 | 0.2158 | 0.0662 | 0.3066 | `4.73e-5` |
| `L391/S456` | 1.4732 | 0.1578 | 0.0319 | 0.2020 | 1.6672 | 0.2158 | 0.0429 | 0.1986 | `3.94e-5` |
| `T330/L391` | 0.7671 | 1.4732 | 0.0687 | 0.0895 | 0.4787 | 1.6672 | 0.0752 | 0.1571 | `4.60e-5` |

- **Kish effective sample size (`N_eff`) transparency:** Unweighted expansion across all `221` sequences gives `kish_n_eff = 221.0`. Because `functional_group_cyp736_4site_combos.tsv` stores combo-aggregated 90%-cluster weights (`sum = 130.0`) rather than individual per-sequence weights, marginal entropies, `MI`, and `NMI` match the committed per-sequence calculation identically (`max |Δ| = 4.73e-5`, pure 4-decimal TSV rounding), while splitting each combo's weight uniformly across its `raw_count` sequences yields a Cauchy–Schwarz upper bound (`kish_n_eff = 180.44` vs. committed per-sequence `153.75`; combo-level `N_eff = 9.37` across the 34 distinct combos).
- **Interpretation:** Absolute `MI` remains modest (`0.0429–0.2047` bits after 90% clustering), and higher `NMI` on `S456` pairs (`0.1986–0.3066`) reflects the very low marginal entropy of `S456` (`H = 0.2158` bits; `217/221` sequences carry canonical `P456`).

## Part B. Tree-Distance- & Length-Matched Whole-Chain Dipeptide Background Control

Inputs: [`ml_expanded.treefile`](ml_expanded.treefile) (`261` tips, exact stdlib Newick patristic distances, total tree length `74.0603`), [`expanded_combined.fasta`](expanded_combined.fasta) (`261` matching sequences, `0` non-standard dipeptides skipped, 400-dim standard-AA dipeptide frequency vectors with Euclidean distance), and [`expanded_panel_provenance.tsv`](expanded_panel_provenance.tsv) (`254`-taxon clean-sequence-QC sensitivity slice; see [`panel-provenance-qc.md`](panel-provenance-qc.md)).

The three IFS anchors (`WYV92565.1` `BcIFS` [`531 aa`], `Q9SXS3` `GeCYP93C2` [`523 aa`], `A0A072UMR6` `MtCYP93C20` [`522 aa`]) are excluded from all background pairs (`258` background taxa / `33,153` unordered pairs in `full_261_panel`; `251` taxa / `31,375` pairs in `clean_sequence_qc_254_slice`). Matching uses `distance_matched_background_percentile` at `length_tol = 20` and `tree_rel_tol ∈ {0.05, 0.10}`:

| Panel Slice | Convergent Pair | `target_distance` | `target_tree_distance` | `tree_rel_tol` | `n_matched` | `n_le` | `fraction_le` | Background `median` | Background `IQR` |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `full_261_panel` | `BcIFS` vs. `GeCYP93C2` | 0.060016 | 3.286055 | 0.05 | 443 | 197 | 0.4447 | 0.060794 | 0.006704 |
| `full_261_panel` | `BcIFS` vs. `GeCYP93C2` | 0.060016 | 3.286055 | 0.10 | 813 | 368 | 0.4526 | 0.060540 | 0.006807 |
| `full_261_panel` | `BcIFS` vs. `MtCYP93C20` | 0.060933 | 3.325991 | 0.05 | 464 | 236 | 0.5086 | 0.060771 | 0.006860 |
| `full_261_panel` | `BcIFS` vs. `MtCYP93C20` | 0.060933 | 3.325991 | 0.10 | 856 | 455 | 0.5315 | 0.060588 | 0.007444 |
| `clean_sequence_qc_254_slice` | `BcIFS` vs. `GeCYP93C2` | 0.060016 | 3.286055 | 0.05 | 433 | 193 | 0.4457 | 0.060787 | 0.006732 |
| `clean_sequence_qc_254_slice` | `BcIFS` vs. `GeCYP93C2` | 0.060016 | 3.286055 | 0.10 | 794 | 361 | 0.4547 | 0.060469 | 0.006979 |
| `clean_sequence_qc_254_slice` | `BcIFS` vs. `MtCYP93C20` | 0.060933 | 3.325991 | 0.05 | 453 | 232 | 0.5121 | 0.060682 | 0.006884 |
| `clean_sequence_qc_254_slice` | `BcIFS` vs. `MtCYP93C20` | 0.060933 | 3.325991 | 0.10 | 836 | 446 | 0.5335 | 0.060570 | 0.007678 |

- **Null finding:** Both convergent monocot–legume IFS pairs sit right at the median of tree-distance- and length-matched P450 background pairs (`fraction_le = 0.445–0.534`), with near-identical values on the `254`-taxon clean-sequence-QC slice.
- **Explicit limitations:**
  1. **Dyadic dependence:** Background pairs share endpoints, so `fraction_le` is an empirical background percentile rather than an independent-pair p-value.
  2. **Unassayed background:** Most background taxa are `H`-tier sequences without direct biochemical assay (`E2`), not confirmed non-IFS enzymes.
  3. **Feature scope:** Whole-chain dipeptide composition tests global compositional similarity only and does not rule out localized active-site or 3D structural convergence.

## Part C. Clade-Confounding Check & Wilson 95% Confidence Intervals

Input: [`ml_expanded_12landmarks.tsv`](ml_expanded_12landmarks.tsv) (`14` representative sequences across `7` `clade` labels, `evidence_tier = H`).

- **Lineage-blocked permutation check (`lineage_blocked_permutation_test`, `n_permutations = 1000`, `seed = 0`):** Comparing `match_of_12` for `Iris_CYP736D_Step2` (`n = 4`, all `12/12`) vs. all other clades (`n = 10`, mean `6.8`) with `blocks = clade` returns `observed_diff = 5.2`, `null_expected_diff = 5.2`, `n_blocks = 7`, **`informative_blocks = 0`**, and **`p_two_sided = None`** (`p_greater = None`, `p_less = None`). Because the binary trait is 100% collinear with the clade blocks, within-clade permutation carries zero degrees of freedom and fails closed rather than emitting a spurious unblocked p-value.

- **Wilson 95% confidence intervals (`wilson_interval`, `z = 1.96`):**

| Metric | Count | Proportion | Wilson 95% CI |
| --- | ---: | ---: | --- |
| `Iris_CYP736D_Step2` conserving `12/12` landmarks | `4 / 4` | 1.0000 | `[0.5101, 1.0000]` |
| `Iris_Limniris_Y456` conserving `11/12` landmarks (`Y456`) | `2 / 2` | 1.0000 | `[0.3424, 1.0000]` |
| All `Iris_CYP736D` (`Step2 + Limniris`) conserving `11/11` non-456 landmarks | `6 / 6` | 1.0000 | `[0.6097, 1.0000]` |
| Step-1 clade representatives carrying pre-heme `S456` | `5 / 6` | 0.8333 | `[0.4365, 0.9699]` |
| All 14 landmark-panel rows carrying pre-heme `S456` | `9 / 14` | 0.6429 | `[0.3876, 0.8366]` |
| All 14 landmark-panel rows carrying canonical I-helix `T330` | `12 / 14` | 0.8571 | `[0.6006, 0.9599]` |
| `NEXT-E` `CYP736` background (`n = 221`) carrying pre-heme `P456` | `217 / 221` | 0.9819 | `[0.9544, 0.9929]` |
| `NEXT-E` `CYP736` background (`n = 221`) carrying pre-heme `S456` | `1 / 221` | 0.0045 | `[0.0008, 0.0252]` |

## Offline Reproduction

```bash
python3 PHASE-V/audit_landmark_covariation_pilot.py
```
