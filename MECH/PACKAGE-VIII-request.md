> **Status:** Executed on PR #11 in [`../CYP71F/`](../CYP71F/) — see [`../CYP71F/README.md`](../CYP71F/README.md) and [`../CYP71F/manifest.tsv`](../CYP71F/manifest.tsv). The original Package VII request specification is retained below as historical provenance.

# Requested same-PR follow-up — Package VIII
Execute CYP71F-R01–06 and ORTH-R01–03 in this PR, rather than opening another proposal. Originally unexecuted by Package VII; now executed in `CYP71F/` on this PR. Report real results or explicit blockers.
| Task | Requested work | Acceptance artifact |
|---|---|---|
| CYP71F-R01 | Recover TaCYP71F53 ON108661 and pathway partner TaCYP71C164 ON108660 (Polturak 2023 DOI 10.1038/s41467-023-42464-3) | verified CDS/protein accessions, translation, taxon and hashes, FASTA |
| CYP71F-R02/03 | Recover P450 Atlas CYP71F inventory and taxonomic distribution | versioned sequence manifest, distinct vs named counts |
| CYP71F-R04/06 | Recover published S26/S27 grass phylogenies and nearest paralogs | source, alignment, supported tree if feasible |
| CYP71F-R05 | Independent search of rice, maize, Iridaceae and wider taxa | target/proteome completeness, search hits and missing taxa |
| ORTH-R01/02 | Replicate Zhao NR E<=1e-5, protein identity >60%; compare 90/70/60/55/50/40/30% and no identity filter | discovery curves with exact comparator, coverage, database date and per-taxon counts |
| ORTH-R03 | Independent balanced CYP93C/CYP71F/CYP736D profiles; reuse PROFILE-R01 | actual HMMs and seed/control provenance |
Preserve homology vs orthology vs catalytic activity; lower cutoffs admit divergent paralogs. Separate whole CYP71F from TaCYP71F53-like clade and artocarpanone A from naringenin reaction. Review Zhao 15-species orthogroup analysis independently. Full-length sequences, coverage and genome completeness, gene-tree/species-tree reconciliation and synteny before origin-date claims. WS2 for large searches, no paid API calls. Record failed retrievals rather than fabricate sequences or absence.
