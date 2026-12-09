# Package XIII — Supported ML Phylogeny Execution Protocol on WS2 (Not Yet Executed)

## 1. Scope & Reference Expansion

- Use [`cyp736_neighborhood.fasta`](cyp736_neighborhood.fasta) (`219` exact-deduplicated sequences) strictly as an exploratory `CYP736`-heavy panel — do **not** infer broad `CYP71`-clan topology from it alone.
- Expand the broad clan alignment with verified representatives from `CYP71F`, `CYP93G`, `CYP84`, `CYP92`, `CYP981`, additional named `CYP71`-clan families (`CYP71`, `CYP75`, `CYP76`, `CYP78`, `CYP79`, `CYP81`, `CYP82`, `CYP98`, `CYP99`), and verified non-`CYP71`-clan outgroups (`CYP85A1` `Q43147`, `CYP72A1` `Q05047`).
- Recover named reference inventories and resolve historical aliases from:
  - [Hansen et al. (2021), *Molecular Plant* Supplemental Data 2](https://doi.org/10.1016/j.molp.2021.06.028),
  - [Nelson & Werck-Reichhart (2011), *Plant Journal*](https://doi.org/10.1111/j.1365-313X.2011.04529.x),
  - [Plant P450 2024 evolutionary survey, *GBE*](https://doi.org/10.1093/gbe/evae240), and
  - [Plant P450 Database (`erda.dk`)](https://erda.dk/public/vgrid/PlantP450/table.html) / P450 Atlas supplements (note: fern `CYP981` is an extant lineage, not a direct ancestor; `CYP981F5` is absent from public UniProtKB/NCBI Protein and must be recovered from Hansen/Thodberg supplements).
- Keep nomenclature labels separate from inferred phylogenetic clades.

## 2. Environment & Exploratory ML Run (WS2 Workstation)

```bash
# Run from the repository root on WS2 (Linux workstation)
micromamba create -n cyp-phylo -c conda-forge -c bioconda python=3.11 mafft iqtree mmseqs2 -y
micromamba activate cyp-phylo
mkdir -p results/phase-v

# Retrieve and QC reference targets (uv run or stdlib python3; uses verified_reference.fasta only after reviewing manifest.json)
uv run PHASE-V/fetch_reference.py --out results/phase-v/references --manifest-out PHASE-V/reference_retrieval_manifest.json

# Exploratory CYP736-heavy ML tree (check whether binary is iqtree2 or iqtree and log --version)
mafft --auto --thread 8 PHASE-V/cyp736_neighborhood.fasta > results/phase-v/neighborhood.aln.fasta
iqtree2 -s results/phase-v/neighborhood.aln.fasta -m MFP -B 1000 --alrt 1000 -T AUTO --prefix results/phase-v/neighborhood
```

## 3. Sensitivity & Phylogeny Audit

- **Provenance & rooting:** Archive exact `mafft` and `iqtree2` version strings, command logs, and input sequence SHA-256 hashes. Treat the initial neighborhood tree as unrooted (not divergence-dated and not orthology-reconciled); add independently verified references and outgroups in a separate combined FASTA while retaining exact-alias provenance (identical sequences can carry distinct species labels).
- **Alignment & clustering sensitivity:** Compare full-length alignments against a predeclared catalytic-core trim (removing variable N-terminal transmembrane leaders and insertions), evaluate column-gap filtering, check substitution-model selection (`MFP`), collapse weakly supported splits (`UFBoot < 95%` / `SH-aLRT < 80%`), and run `90%`/`70%`/`50%`/`40%` sequence-clustering sensitivity with family-balanced representatives. Never equate sequence identity with orthology.
- **Character mapping & rice placement:** Map pre-heme residues (`Pro` vs. `Ser`) and true K-helix `EXXR` / `SRS5` / `SRS6` motifs only after MSA verification, reconstructing ancestral states with explicit uncertainty. Place rice `CYP84A` paralogs (`OsF5HL`/`A0A0N7KM29`, `OsF5HL2`/`Q8GZY1`, `Os10g0512400`/`Q109F2`) and alternative rice anchor hits (`Q0E225`, `A0A5S6R7H5`, `Q69WX6`, `Q69P73`) alongside expanded `CYP71`/`CYP82`/`CYP706`/`CYP92`/`CYP93` references (also resolving the exploratory NJ `CYP706X`/`CYP82D1` nesting anomaly).

## 4. Downstream Taxon Mining & Pending Tasks

- Target gymnosperm and early-diverging isoflavonoid/lignan-rich lineages (*Araucaria* stem, *Taxus*, and Moraceae, highlighted in `proposals/` for `CYP736B/C/E` and convergent phenolic P450 sampling) only after full CYPome mining while explicitly recording incomplete or missing taxa.
- Tasks `CLAN-R02`, `CLAN-R04`, and `CLAN-R10` remain `partial`/`pending` until WS2 ML trees and supplemental family recoveries complete.
