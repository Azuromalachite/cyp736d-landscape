# Why Exact-State `3Di` Failed the `NEXT-E` Pilot

## 1. Empirical Summary (`NEXT-E` `5OHXS` Pilot)

Source table: [`../NEXT-E/results/blind_5ohxs_columns.tsv`](../NEXT-E/results/blind_5ohxs_columns.tsv) at reference alignment column `363` (`EXXR+8` in the `5OHXS` xanthotoxin 5-hydroxylase panel: `4` `5OHXS` positives vs. `4` alternative-regioselectivity CYP71AZ/CYP82 controls across two subfamilies).

| Metric (Reference Position `363`) | Positives (`n = 4`) | Alternatives (`n = 4`) | Separation / Shift | Two-Sided Fisher Exact `p` |
|---|---|---|---|---|
| Amino acid (`AA`) | `GGGG` | `AGAA` | Youden's `J = 0.8333` | **`0.07143`** |
| Foldseek exact `3Di` state | `QQQQ` | `CCQQ` | Youden's `J = 0.3333` | **`0.21429`** |
| Side-chain volume / `Cα` shift | — | — | `ΔVolume = 19.0 Å³` · `ΔCα = 0.059 Å` | — |

**Key statistical & methodological caveats:**
- The `4` positives and `4` alternatives span only two subfamilies (`CYP71AZ` and `CYP82`), not eight independent evolutionary origins; Fisher `p`-values are exploratory and uncorrected for column scanning.
- Local `3Di` state `Q` occurs for both Gly and Ala, and side-chain volume is a sequence-derived residue descriptor rather than an independent 3D validation.
- The `12.5–25.0%` `Distal_10A` (`≤ 10 Å` from heme Fe) `3Di` disagreement between identical-sequence AlphaFold DB (`AFDB`) and Holo-AF3 models reflects two paired controls, not a universal noise threshold.

## 2. Literature Synthesis

- **Van Kempen et al. (2024), *Nat. Biotechnol.*** ([DOI](https://doi.org/10.1038/s41587-023-01773-0)): Foldseek `3Di` compresses each residue and its tertiary nearest neighbor's backbone geometry (six `Cα` coordinates, distances, angles, and sequence separation) into 20 discrete states optimized for remote structure retrieval. It does not encode explicit side-chain rotamers, functional atoms, or heme/ligand contacts; chemically distinct residues can share a `3Di` state, and minor nearest-neighbor shifts can flip states. Exact-state equality is also stricter than Foldseek's substitution-matrix scoring.
- **3Dn (2025), *Bioinformatics*** ([DOI](https://doi.org/10.1093/bioinformatics/btaf458)): Extends local structural neighborhoods; joint `3Dn`/`3Di` improves structure search, but is not yet validated as a catalytic-specificity classifier and should be benchmarked only after controlling for structure prediction source.
- **Ribeiro et al. (2022), *Protein Sci.*** ([DOI](https://doi.org/10.1002/pro.4363)): Catalytic functional-atom templates can match across non-homologous backbone positions, providing a concrete framework for spatial convergence.
- **3D Modules of Enzyme Catalysis (2023)** ([PubMed](https://pubmed.ncbi.nlm.nih.gov/37652131/)): Recurring 3D mechanistic modules can be shared across enzymes without implying identical overall reactions or common ancestry.
- **Enzyme Motif Miner (`EnzyMM`, 2026), *Protein Sci.*** ([DOI](https://doi.org/10.1002/pro.70744) · [GitHub](https://github.com/rayhackett/enzymm)): Compiles `6,780` geometric/orientation-filtered templates from `762` curated M-CSA mechanisms explicitly complementary to coarse backbone alignment; evaluate on CYP-specific reactive geometries rather than assuming M-CSA already covers isoflavone synthase (`IFS`).
- **Protein Structural Phylogenetics (2025), *GBE*** ([DOI](https://doi.org/10.1093/gbe/evaf139)): Spatial dependence between neighboring `3Di` sites violates standard independent-site phylogenetic models.
- **P450 pocket determinants:** [P450 SRS5 plasticity](https://doi.org/10.1002/prot.22242) and [CYP79 pocket-size control](https://doi.org/10.1111/tpj.17044) motivate side-chain steric and chemical descriptors; inspect primary assay data before adopting specific determinants.

## 3. Decision & Feature Evaluation Plan

- **Keep `3Di` for remote retrieval and structural correspondence;** do **not** scale an exact-state-only `3Di` specificity predictor.
- **Primary specificity features:** Evaluate functional-atom contact templates (`EnzyMM`-style), pocket-masked side-chain chemistry (charge, volume, rotamers), cavity geometry, and inter-SRS distances.
- **Sensitivity controls:** Compare matched-source `apo` vs. `holo` structures separately, and test substitution-matrix-scored `3Di` and `3Dn` strictly as controlled sensitivities.
- **Validation discipline:** Split benchmarks by independent evolutionary origins before feature selection, include experimentally assayed alternative-reaction controls (not unassayed negatives), and report multiple-testing corrections, confidence intervals, and structure source. Single-site recovery in a small pilot does not establish generalization.
