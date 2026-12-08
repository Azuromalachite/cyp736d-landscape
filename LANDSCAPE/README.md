# B2 + C + D: independent sequence, taxon and structure workstreams

2026-12-08; base main 29b98a4. PRs #1 and #2 remain open; this branch does not depend on them. No existing analyses changed.

## Actual results
- B2: scanned all 12 local seed records, deduplicated to 11 unique sequences, using the same explicit heme motif regex. Six unique named CYP736A controls all have preceding Pro; the one CYP736D anchor has Ser. Three other motif-bearing sequences also have Pro; CtF6H-labeled entry is motif-negative and has conflicting header (ANS), excluded from CYP training. The small biased seed set is not a population estimate.
- Anchor coordinate audit: WYV92565.1 is 531 aa, residue 222 is **L**, 330 is T, 456 is S. Published paper calls out Lys222, Thr330, Ser456 (https://pmc.ncbi.nlm.nih.gov/articles/PMC13454174/). Reconcile OP413819 CDS, construct and supplement 72 before using Lys222. Residues 271–288 are KQQQQHDREEEEEEGSVV, not proof of an insertion or a helix. VFMDTL starts at 326; SFGSGRRICIG starts at 456.
- Four user-reported accession audits transcribed in B2/user_reported_top4.tsv, NOT independently fetched; equal identity is not equivalence. Reported lengths actually span 494–503. Orthology and A-subfamily placement require gene tree. Vitis and Davidia are eudicots; Camellia is the reported closest global comparator among these four, not the whole database. Identity calculations and target sequence hashes still need reconciliation.
- C: literature-backed target resource inventory, including positive-control transcriptomes and non-Iridaceae assemblies. No target searched yet.
- D: sequence-mapped comparison script and prioritized model panel. No coordinates fetched or structural result claimed.

## Run locally (WS2)
```bash
micromamba create -n cyp-landscape -c conda-forge -c bioconda python=3.11 biopython numpy blast
micromamba activate cyp-landscape
python3 LANDSCAPE/B2/scan_features.py --targets MIN-R01/min_r01_curated_seeds.fasta --out results/landscape/seed_features.tsv
```
For C, stage source FASTAs and dataset metadata; run the search script once per dataset and mode. For D, obtain BcIFS predicted model and comparator coordinates; run with full-length source FASTAs and explicit chain IDs. See respective READMEs. Commands and scripts are not executed against live database or coordinates in authoring environment; DNS fails and search binaries absent. No new candidates, 3D distances or functional labels inferred. 

## Acceptance gates
B2: recover the full hit FASTA and audit sequence provenance; align candidate homologous positions and quantify joint features by sequence cluster/taxon. Avoid selecting candidates by a feature then claiming its enrichment.
C: recover published positives before claiming absences; distinguish unavailable, searched/no detected hit, fragment, candidate, confirmed sequence. Use broad CYP controls and completeness metadata; reconstruct gene loci using splice-aware alignments.
D: compare mapped equivalent residues, protein-only and heme-bound states separately; exclude low-confidence positions and test core definition sensitivity. No inference of heme displacement from an apo prediction. No mutant mechanism claim.
