# STR-R03 — AF3 Server heme-only comparative panel
Date: 2026-12-08. Status: observed computational results, not experimental structures. Input: user-provided AF3 Server archives; ten unique jobs, five samples per job, one seed per job. Eleven archives received; one byte-identical duplicate removed. All submitted sequence/coordinate chains checked by the analysis script. No new inference, docking or paid API jobs performed. Related work: STR-R01/02, ACT and ACT-BENCH proposals (merged PRs #4–5).

## Findings
Medians across five predictions per job (C-alpha mean pLDDT over each model, HEM mean atom pLDDT, relative geometry vs BcIFS_43_525 model 0). Model samples characterize prediction variability, not independent biological replicates.

| Job | pTM | ipTM | CA confidence | HEM confidence | Fe–S (Å) | Tilt (deg) | Heme centroid shift (Å) | Core RMSD (Å) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| BcIFS core | .91 | .92 | 93.278 | 85.896 | 2.218 | .773 | .141 | .171 |
| BcIFS delta loop | .92 | .92 | 94.588 | 87.495 | 2.331 | 1.227 | .169 | .274 |
| BcIFS double Pro | .84 | .93 | 87.629 | 85.705 | 2.137 | 1.757 | .455 | 1.290 |
| MtCYP93C20 | .90 | .96 | 91.122 | 92.922 | 2.221 | 6.240 | 1.533 | 3.089 |
| GeCYP93C2 | .89 | .96 | 90.227 | 92.123 | 2.207 | 7.531 | 1.285 | 2.161 |
| Camellia CYP736 | .90 | .96 | 92.073 | 93.061 | 2.211 | 4.562 | 1.034 | 1.686 |
| CYP736B6 A0A0G7ZP13 | .88 | .96 | 92.408 | 93.395 | 2.217 | 6.062 | .746 | 1.804 |
| CYP736A107 | .91 | .95 | 93.667 | 91.713 | 2.243 | 6.756 | .690 | 2.124 |
| Vitis CYP736 | .91 | .96 | 93.667 | 94.395 | 2.212 | .373 | .835 | 1.392 |
| CYP71AV1 | .89 | .96 | 91.024 | 92.791 | 2.218 | 1.536 | .710 | 2.200 |

All 50 have no reported AF3 global clash flag; this is not full chemical validation. BcIFS HEM confidence lower than comparators; ipTM is global interface score, not a catalytic activity measure. No substrate is present.

### F01 — Fe–S distribution
Across 50 models median 2.21817 Å. Corrected STR-R02 background on main (159 nonredundant UniProt CYPs; 8E83 excluded): p05 2.215 Å, median 2.342 Å, p95 2.511 Å. 22/50 predictions below p05, 0/50 above p95. This is descriptive, not an independent-samples statistical test or proof of AF3 bias; need matched experimental sequences, states and consistent geometric definitions. STR-R02 includes 511 chains across 279 PDB entries, but percentiles are from nonredundant background. Do not reuse superseded pre-PR6 percentiles.
### F02 — Relative inclination
BcIFS-like orientation across this predicted panel: median tilts <=7.54 degrees relative to BcIFS model 0. Vitis has near-parallel heme plane but centroid shifted .835 Å; A0A0G7ZP13 differs by 6.062 degrees. Sequence motif Ser alone does not uniquely specify predicted orientation. Do not interpret this as a demonstration that all absolute heme geometries are conventional. AF3 templates in all ten jobs include 5YLW, 6VBY and 6B82; no 8E83 template. Fourth template varies (see manifest). STR-R02 uses 16-residue proximal core and 5YLW reference; STR-R03 uses larger sequence-aligned core and predicted BcIFS reference. The 41-degree experimental 8E83 angle cannot be compared directly to these values. No experimental 8E83/5YLW coordinate files available for this re-run.
### F03 — Loop deletion
Verified removal of full positions 279–289 EEEEEEGSVVD (483 -> 472 aa), otherwise identical trimmed boundaries. Core RMSD .274 Å, proximal RMSD .152 Å, I-helix RMSD .171 Å relative to WT model 0. Fe–S median increases .113 Å, pTM .91 -> .92. Predicted preservation of core supports construct hypothesis, not experimental stability, heme occupancy or activity. Regional RMSD for deleted insertion not comparable as identical sequence.
### F04 — Double Pro
Shared region matches trimmed WT except S456P and I465P, but mutant is full length 531 aa. I-helix confidence 94.088 -> 85.909, I-helix RMSD .960 Å; proximal confidence 96.340 -> 94.533, proximal RMSD .357 Å; Fe–S median decreases .081 Å. Construct length and differing fourth template confound attribution. Treat proposed structural coupling as hypothesis only. Need matched full WT and trimmed single/double mutants with shared inference settings and sensitivity to templates.
### F05 — Heme propionate contacts
All 19 N/O-heavy-atom contacts seen within 3.5 Å in at least one of five WT trimmed models are in bcifs_propionate_contacts.tsv (full-length residue numbering = trimmed number +42). His396 NE2 contacts O1A/O2A in 5/5, Arg111 NH2 O2D and Trp136 NE1 O1D in 4/5, Arg140 NH1 O1D in 3/5. Conditional medians only. Distance candidates, not established hydrogen bonds; backbone O/propionate O proximity especially not an H bond. Cys464 SG-Fe median 2.218 Å. No naringenin contacts or reaction geometry inferred.

## Methods and reproducibility
The audit script is the original executed fixed-panel script (Python 3, numpy, pandas, biopython). It reads /mnt/data/fold*.zip and excludes filenames containing (1); use archive_manifest.tsv to verify exact input hashes first. The source archives are not committed; retain the original downloads locally. Place them at the expected path in an isolated working directory/environment with /mnt/data available or adapt the two path strings to your own directory. Run python3 STR-R03/af3_heme_panel_audit.py; output /mnt/data/af3_heme_panel_metrics.csv. Re-run on supplied ZIPs completed successfully in this session. CSV has 50 rows, 10 jobs, five per job; retained full precision to five decimals from original export. Original code is intentionally preserved rather than silently substituting a new untested implementation.
Protein sequence/coordinate check, unique motif-based Cys identification, distances to Fe and four ring N atoms, SVD plane over 24 macrocycle atoms, signed normal toward distal face (opposite Cys), Kabsch fit on BLOSUM62 global aligned CA pairs (gap open -10, extend -.5), BcIFS full coordinates 60–520 except 260–300,320–340,448–470; both CA pLDDT >=70. Regions: I-helix 326–335, proximal motif 456–466, acidic 271–288. Regional RMSD after core fit, not separate local fit. Heme plane and centroid reference BcIFS trimmed model 0; no all-pairs ensemble alignment yet. Note signed Fe plane convention is opposite STR-R02 proximal-positive convention: do not pool without converting. Sequence correspondence across divergent families is approximate; use structure-guided alignment sensitivity. Reference 0 contributes a self-zero, so within-reference median is not a fully independent ensemble spread. 
Propionate screen: all protein N/O heavy atoms vs HEM O1A,O2A,O1D,O2D, Euclidean cutoff <=3.5 Å, count model occurrence and median conditional distance. See contact script. Template IDs from _entry.id in archive templates/*.cif. Provenance unresolved: A0A0G7ZP13 taxonomy conflict (job says Panax, earlier register Picea; accession only until verified); MtCYP93C20 submitted full length 522 vs reported deposited 8E83 construct 503, crosswalk pending. L222 confirmed in shared BcIFS sequence despite reported paper K222; source clone numbering unresolved. 
All conclusions are computational hypotheses; no new activity, heme redox state, binding affinity, oxygen activation or mechanism established. Raw model archives intentionally not republished in this public repo. See follow-up-experiments.tsv for next steps.
