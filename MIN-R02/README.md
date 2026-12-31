# MIN-R02 — `CYP736` Boundary Audit & *Iris* / Asparagales Nucleotide Pilots

- **Study ID:** `MIN-R02`
- **Phase / Program:** `Phase II / CYP736 Boundary & Iris TSA Pilot`
- **Status:** `partial`
- **Evidence Tier:** `E2`, `H` (biochemically characterized `BcIFS` anchor paired with sequence/TSA/WGS homology audits)
- **Runtime:** `mixed` (top-level stdlib scripts importing `src/cyp_landscape/sequence.py`; PEP 723 `uv run` pipelines in `genome_pilot/`)

## Plain-Language Summary

`MIN-R02` quantifies the sequence-identity boundary, pre-heme `Ser456` rarity, and insertion profile of *Iris domestica* `BcIFS` (`WYV92565.1`, `531 aa`) against UniRef100 (`6,947` MMseqs2 hits; top `300` archived) and the `250`-entry UniProt `CYP736` snapshot (`232/236 = 98.3%` motif-matching entries carry canonical `Pro` before `FxxGxRxCxG`, vs. `2 L`, `1 S`, `1 A`; top-level pairwise alignments use stdlib Gotoh `BLOSUM62 −11/−1`, giving `46.8%` aligned-column / `43.6%` global identity vs. `CYP736A12` `A0A371G8U6`). Because `48/49` NCBI Iridaceae WGS assemblies lack nuclear protein annotation, the [`genome_pilot/`](genome_pilot/README.md) subtree extends discovery directly to public *Iris* (`6` TSAs), *Freesia* (`GIYA01`), Asparagales (`16` TSAs), and unannotated Iridaceae WGS (`8` genomes) assemblies, recovering all `3` public *Iris* `CYP736D` proteins at `100%` SHA-256 identity alongside unannotated *Iris* and Asparagales `S456`/`Y456` candidates (`H` tier).

**Scope & non-claims:** The historical `49.7%` UniRef100 identity ceiling reflects a snapshot predating `BcIFS` and is superseded by *Iris pallida* (`92.61%` / `92.23%`, [`../CYP71F/README.md`](../CYP71F/README.md)) and `genome_pilot/` recoveries. NCBI text queries document annotation gaps rather than biological absence, top-level `BLOSUM62 −11/−1` identities must not be mixed with `genome_pilot/` `BLOSUM62 −10/−0.5` or 5-sequence `pyfamsa` policies, and all TSA/WGS translations remain `H`-tier hypotheses without biochemical assay proof.

## Files

| File / Subtree | Description |
| :--- | :--- |
| [`min_r02_summary.md`](min_r02_summary.md) | Top-level boundary report: MMseqs2 overview, top-4 eudicot hit audit, `250`-entry pre-heme `Ser456` scan, and `BcIFS` insertion coordinates. |
| [`genome_pilot/README.md`](genome_pilot/README.md) | Complete report, manifests, and scripts for the `GENOME-R01–R06` *Iris* TSA, *Freesia* TSA, Wave 1 Asparagales TSA, and Wave 2 Iridaceae WGS pilots. |
| [`bcifs_wyv92565.fasta`](bcifs_wyv92565.fasta) | Anchor protein FASTA for *Iris domestica* `BcIFS` (`WYV92565.1`, `531 aa`). |
| [`bcifs_mmseqs2.md`](bcifs_mmseqs2.md) | Top `300` UniRef100 MMseqs2 homologs to `BcIFS` ranked by E-value (from `6,947` parsed hits). |
| [`cyp736_boundary_audit.json`](cyp736_boundary_audit.json) | Machine-readable pre-heme residue counts (`236/250` motif-matched) and `BcIFS` vs. `CYP736A12` (`A0A371G8U6`) `BLOSUM62 −11/−1` alignment output. |
| [`top4_hits_summary.json`](top4_hits_summary.json) | Resolved UniProtKB/UniParc metadata and `BLOSUM62 −11/−1` motif audit for the `4` highest-identity UniRef100 hits. |
| [`ncbi_asparagales_cyp736.json`](ncbi_asparagales_cyp736.json) | Annotation-based NCBI Protein text query snapshot (`0` hits for `Asparagales[Organism] AND CYP736`). |
| [`ncbi_monocot_cyp736.json`](ncbi_monocot_cyp736.json) | Annotation-based NCBI Protein text query snapshot (`60` hits across `Liliopsida`, mostly `CYP81E`/non-P450). |
| [`analyze_cyp736_boundary.py`](analyze_cyp736_boundary.py) | Stdlib script (via `src/cyp_landscape/sequence.py`) reproducing `cyp736_boundary_audit.json`. |
| [`investigate_top4_hits.py`](investigate_top4_hits.py) | Stdlib script resolving obsolete UniProtKB `A0A5B7AFN4` → `UPI0011B2A827` and auditing the top-4 UniRef100 hits. |
