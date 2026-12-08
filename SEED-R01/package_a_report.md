# Package A — seed and provenance audit (2026-12-08)

## Status
SEED-R01: literature register established; one local protein sequence; accession crosswalk and remaining exact sequences unresolved.
SEED-R02: committed top-300 table audited; database provenance retrieval blocked in current environment. No new functional assignments.

## Evidence
- Zhao et al. 2026, [Nature Communications](https://doi.org/10.1038/s41467-026-74916-x), Fig. 2c, Supplementary Figs. 4, 13, 70 and Data availability. The paper identifies Bch12G003021 as BcIFS and lists nucleotide accession OP413819 for IFS. It reports homologous IFSs from three Iridaceae species and genistein from BcIFS assays. The local WYV92565.1 sequence (531 aa per MIN-R01) is the anchor, not yet independently matched to the OP413819 CDS translation.
- Akashi et al. 2026, [Plant and Cell Physiology](https://doi.org/10.1093/pcp/pcag151), abstract and [supplementary data landing page](https://academic.oup.com/pcp/advance-article/doi/10.1093/pcp/pcag151/9005862). Functional screening identified I. germanica CYP736D1 and detected 2-hydroxyisoflavanone. Its sequence and accession were not recovered from accessible text. Compare it with IgIFS by exact sequence and source clone, not by name.
- The paper's BcIFS and Akashi enzyme differ in reported substrate/product profiles; do not collapse functional observations even if sequence aliases eventually match.
- The three species' BioProjects are recorded in resource_register.tsv; a BioProject is not a protein accession. Zhao's data availability uses ambiguous wording for PRJNA690976; verify organism at sample level.

## Baseline audit
MIN-R02/bcifs_mmseqs2.md is an API job log plus a 300-row excerpt sorted by significance, not a full global all-sequence alignment. It reports 6,947 parsed UniRef100 A3M hits, but the full JSON/A3M and exact database release are not tracked. The maximum reported identity in the visible 300 rows is 49.7% (rank 12). Two entries tie at 47.4%, followed by 47.2%, two at 47.0%, and two at 46.5%. The top significance row (A0A0G7ZNY2) has 42.8% identity. Include this row as a comparison.
Equal rounded identity is not evidence of identical sequences: UPI00155A9E82 and A0A5B7AFN4 have different reported coverage and alignment length. Resolve by sequence hash and source cross-references. Camellia assignment is user-reported, not independently verified.
The local seed collection is mixed CYP families and includes duplicate records (e.g. AHN09742.1 and its UniProt equivalent). Do not train a D-specific HMM from that entire file.

## Next run (WS2 or internet-enabled machine)
From repo root, run:
```bash
python3 SEED-R02/fetch_provenance.py --out results/package-a
```
Fetches direct UniParc/UniProtKB JSON for the registered hits and NCBI protein FASTA / GenBank nucleotide record. Preserves raw responses, URLs, timestamp, status, raw and sequence SHA256, complete UniParc cross-reference payloads and duplicate sequence groups. Does not overwrite existing MIN-R01/MIN-R02.
For the nucleotide record, inspect CDS /protein_id and /translation; require exact match to the local BcIFS anchor before promoting the crosswalk. If multiple CDSs occur, document the selected feature and coordinates.
Download the Nature source data and supplement 70, and Akashi supplementary ZIP from the publisher; extract machine-readable sequences or contact authors if only an alignment image exists. Verify translations against deposited clones and retain untrimmed sequence and construct details. Never infer missing residues from a figure.
Audit release metadata, original search settings, whether exact self hits were suppressed, and recompute identity/coverage on full-length recovered targets. A negative annotation query is not evidence of gene absence.

## Release gate for Package B
- [ ] OP413819 CDS crosswalk to WYV92565.1 verified
- [ ] Independent publication-supported IgIFS/ItIFS/CYP736D1 sequences recovered or explicit unavailability recorded
- [ ] Exact-sequence duplicates grouped, assay provenance preserved
- [ ] At least two distinct validated CYP736D sequences for an exploratory profile; with fewer, use single-anchor search, not a validated subfamily classifier
- [ ] Top-hit source organisms and record status resolved, or retained as explicit unresolved candidates
- [ ] Full hit export archived with database snapshot and search parameters
Use non-D CYP736 sequences as competitive controls, not confirmed functional negatives. Train/test separation must group identical and closely related sequences.

## Limitations
Direct NCBI and UniProt pages/API endpoints were inaccessible to the browser; container network DNS resolution failed. No new accession sequence or cross-reference has been independently fetched. The register distinguishes paper-backed evidence from available sequence bytes. The retrieval script is provided for execution, not a completed provenance result. No HMM training or phylogeny performed.
