# MIN-R02 Evolutionary Boundary & Sequence Audit of `CYP736D` (`BcIFS` / `WYV92565.1`)

## 1. UniRef100 MMseqs2 Search Overview

- **Query:** `WYV92565.1` (*Iris domestica*, formerly *Belamcanda chinensis*, `BcIFS` / `CYP736D`, **531 aa**).
- **Total UniRef100 hits:** **6,947** (top 300 ranked by E-value archived in [`bcifs_mmseqs2.md`](bcifs_mmseqs2.md)). Note that `WYV92565.1` itself post-dates this ColabFold UniRef100 snapshot.
- **Rank #1 by E-value:** `A0A0G7ZNY2` (`E = 5.79e-146`, `42.8%` MMseqs2 identity, `94.7%` coverage).
- **Highest sequence identity:** `UPI00155A06C3` (`49.7%` MMseqs2 identity, rank #12 by E-value `6.80e-139`, `91.3%` coverage).
- **P450 Nomenclature Context:** The `43–50%` identity ceiling between `BcIFS` and `CYP736A/B/C/E` sits squarely inside the Cytochrome P450 Nomenclature Committee's canonical family/subfamily window (`> 40%` same family, `< 55%` distinct subfamily), consistent with its assignment as a distinct `CYP736D` subfamily rather than an unassignable orphan.

## 2. Individual Audit of the 4 Highest-Identity Uncharacterized Hits

All pairwise identities below were recomputed with Needleman–Wunsch affine-gap global alignment (`BLOSUM62`, `gap_open = -11`, `gap_extend = -1`). Obsolete UniProtKB accession `A0A5B7AFN4` resolves cleanly to UniParc `UPI0011B2A827`.

| Target Accession | Resolved ID | MMseqs2 Rank (E-value) | MMseqs2 Local ID | BLOSUM62 Aligned-Col ID | Length | Organism | Pre-Heme Motif | I-Helix Motif | `271–288` Q/E Tract |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- | :--- | :--- | :---: |
| `UPI00155A06C3` | `UPI00155A06C3` | #12 (`6.80e-139`) | 49.7% | 50.9% | 498 aa | *Vitis riparia* | `PFGSGRRGCPG` (`P`) | `AGSMDTSAT` | No |
| `UPI00155A9E82` | `UPI00155A9E82` | #18 (`1.74e-138`) | 47.4% | 50.9% | 494 aa | *Vitis riparia* | `PFGSGRRGCPG` (`P`) | `AASMDTSAT` | No |
| `A0A5B7AFN4` | `UPI0011B2A827` | #121 (`4.34e-135`) | 47.4% | 49.2% | 498 aa | *Davidia involucrata* | `PFGSGRRGCPG` (`P`) | `AASMDTSAT` | No |
| `A0A4S4E4Q8` | `A0A4S4E4Q8` | #15 (`1.27e-138`) | 46.5% | 48.2% | 503 aa | *Camellia sinensis var. sinensis* | `PFGAGRRGCPG` (`P`) | `AASMDTSST` | No |

**Takeaway:** All four highest-identity UniRef100 hits are **eudicots** (*Camellia sinensis var. sinensis*, *Davidia involucrata*, *Vitis riparia*) carrying the canonical `Pro` pre-heme residue (`PFGAGRRGCPG` / `PFGSGRRGCPG`), canonical Ala/Gly-rich plant `CYP736` I-helices aligned to `BcIFS` `EVFMDTLRT`, and no `Gln/Glu`-rich insertion. None are monocot `CYP736D` orthologs.

## 3. Rare Pre-Heme `Ser456` Variant Across UniProt `CYP736` (`n = 250`)

- **Motif-matching entries (`(.)F..G.R.C.G`):** **236 / 250**.
- **Pre-heme residue distribution:** `P`: 232, `L`: 2, `S`: 1, `A`: 1 (**232 / 236 = 98.3% `Pro`**).
- `BcIFS` (`WYV92565.1`) carries **`SFGSGRRICIG`** (`Ser456`). Across the 236 motif-matching UniProt `CYP736` entries, only **4** non-`Pro` variants occur:

| Accession | Pre-Heme Residue | Heme Motif | Length | BLOSUM62 Aligned-Col ID to BcIFS | Organism | Annotation |
| :--- | :---: | :--- | :---: | :---: | :--- | :--- |
| `A0A0G7ZNT2` | `L` | `LFGGGRRRCPG` | 496 aa | 40.1% | *Picea glauca* | Cytochrome P450 CYP736B16 |
| `A0A0G7ZNZ2` | `L` | `LFGGGRRRCPG` | 483 aa | 41.0% | *Picea glauca* | Cytochrome P450 CYP736B18 |
| `A0A0G7ZP13` | `S` | `SFGAGRRRCPG` | 512 aa | 42.0% | *Picea glauca* | Cytochrome P450 CYP736B6 |
| `A0A6P6G882` | `A` | `AFGSGRRMCPG` | 502 aa | 44.8% | *Ziziphus jujuba* | Cytochrome P450 CYP736A12 |

## 4. Sequence-Length & Insertion Audit (`BcIFS` vs. `CYP736A12` `A0A371G8U6`)

- **Pairwise BLOSUM62 alignment (`WYV92565.1`, 531 aa vs. `A0A371G8U6`, 497 aa):** **46.8%** aligned-column identity (**43.6%** global identity).
- **N-terminal leader:** The conserved `PLPPG` hinge begins at residue **43** in `WYV92565.1`, giving a **42-aa N-terminal leader** (residues `1–42`).
- **I-helix catalytic motifs:** `BcIFS` = **`EVFMDTLRT`** (pos `325`) vs. `CYP736A12` = **`AGSMDTSAT`** (pos `293`).
- **Insertions `≥ 4 aa` in `BcIFS` relative to `CYP736A12` (`BLOSUM62` alignment):**
  - `BcIFS[2..5]` (4 aa, after `A0A371G8U6` pos 1): `AAAA`
  - `BcIFS[12..20]` (9 aa, after `A0A371G8U6` pos 7): `ALLLGAGGG`
  - `BcIFS[39..43]` (5 aa, after `A0A371G8U6` pos 25): `SRQLP`
  - `BcIFS[271..278]` (8 aa, after `A0A371G8U6` pos 252): `KQQQQHDR`
  - `BcIFS[285..288]` (4 aa, after `A0A371G8U6` pos 258): `GSVV`

## 5. Methodological Scope & Next Steps (Phase II)

- `ncbi_asparagales_cyp736.json` (`0` hits) and `ncbi_monocot_cyp736.json` (`60` hits, mostly `CYP81E` and non-P450 isoflavone enzymes) document **annotation-based NCBI text queries**, confirming that monocot `CYP736` genes are largely unannotated by gene name in NCBI Protein. They are **not** substitutes for sequence-similarity mining.
- **Next Phase II steps:** (1) run taxonomy-restricted NCBI `BLASTP` (`nr`, `Liliopsida [txid4447]` / `Asparagales [txid73496]`) and `TBLASTN` against Iridaceae/Asparagales `TSA`/`WGS` assemblies using `WYV92565.1`; (2) build a rooted maximum-likelihood phylogeny (`MAFFT` + `IQ-TREE`) with `CYP93C` and `CYP71` outgroups to define the exact evolutionary origin of `CYP736D`.

## 6. Proposed Phase II extension — taxonomy-guided nucleotide discovery

**Status: proposed, not executed.** Extend the Phase II search in Section 5 rather than establish a parallel discovery pipeline. ORTH-3WAY supersedes the earlier protein-only identity ceiling: two distinct *Iris pallida* proteins exceed 92% aligned-residue identity to BcIFS. The Asparagus candidates retain pre-heme Ser but not the full landmark set. See [ORTH-3WAY](../ORTH-3WAY/README.md) for the reconciled result and search limitations.

**Question:** Does the sparse CYP736D protein neighbourhood reflect biological restriction, missing genomic sampling, or absent protein annotation? Can nucleotide resources reveal intermediate motif architectures? Do not treat an intermediate pattern as an ancestor or an IFS assay.

### Search scope and budget

| Stage | NCBI taxon (include descendants) | TaxID | Priority |
|---|---|---:|---|
| 1 | Iris | 26378 | P0 |
| 2 | Iridaceae (expand beyond Iris) | 26339 | P0 |
| 3 | Asparagaceae | 40552 | P0 |
| 4 | Asparagales (remaining families) | 73496 | P1 |
| 5 | Liliopsida | 4447 | P2, review before launch |

TaxIDs are from the [NCBI Taxonomy browser](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi); resolve names/descendants at execution. Avoid double counting overlapping searches. Query WGS and TSA separately, verifying the actual database identifier and supported organism filter in [NCBI TBLASTN](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE_TYPE=BlastSearch&PROGRAM=tblastn). Search taxon-filtered nucleotide databases or explicit project/assembly subsets if the desired endpoint cannot express the filter. Do not silently substitute a database or assume taxonomic restriction guarantees runtime.

MacNeill et al. (2026), [38 Iridaceae genomes](https://doi.org/10.56179/001c.162758), focused on Tigridia and relatives, report short-read assemblies and sequence deposits, not a nuclear protein annotation workflow. Inventory their Table 1 accessions and current assembly/annotation availability before using them; absence from nr is not established for every project. Include annotated Iris assemblies as positive recovery controls, and investigate the MacNeill projects as an explicit subset if WGS coverage is uncertain.

Use the existing seed/alias records and verify sequence bytes/accession versions (do not add another registry): BcIFS WYV92565.1, I. pallida KAJ6813203.1, Asparagus ONK66679.1 (alias A0A5P1EPE4), canonical CYP736A12 A0A371G8U6. Only BcIFS and the canonical reference with its verified assay status are reference controls; homology candidates remain H. Resolve any missing record before running; never infer unreleased sequences.

Start with BcIFS + canonical seed in Iris WGS/TSA (four jobs), then test the other two seeds and expand to Iridaceae/Asparagaceae only after the pilot passes. Cap initial P0 at 24 logical seed × taxon × database searches, including the pilot; additional partitions require review. Start with E <= 1e-5, BLOSUM62, low-complexity masking, nuclear standard genetic code, up to 5,000 target sequences if supported. Do not impose full-protein identity or 80% query coverage on individual exon HSPs. Record actual settings, effective search space if provided, database/date, taxonomic filter, target cap, raw output/RID, status and HTTP response, and any truncation. Observe [NCBI BLAST usage rules](https://blast.ncbi.nlm.nih.gov/doc/blast-help/developerinfo.html) (>=10 s between requests and >=60 s between polls of a RID); use bounded retries, no parallel request flood. Prefer local searches of scoped assemblies if remote search is capped or impractical; record measured cost before scaling.

### Task package

| ID | Priority | Deliverable / acceptance |
|---|---|---|
| GENOME-R01 | P0 | Taxonomy-filtered WGS TBLASTN with project coverage audit and known annotated locus recovery |
| GENOME-R02 | P0 | TSA TBLASTN with expression-resource metadata; verify ORFs separately from WGS |
| GENOME-R03 | P0 | Reconstruct candidate loci using splice-aware [miniprot](https://doi.org/10.1093/bioinformatics/btad014); record assembly/contig version, strand, coordinates, exon boundaries, translated CDS, gaps, frameshifts/stops and partial status |
| GENOME-R04 | P0 | Extend the existing ORTH-3WAY 12-landmark comparison; report proximal pre-heme residue, I-helix and distal SRS separately, including missing/unresolved states |
| GENOME-R05 | P1 | Add qualified candidates to the existing MSA/ML phylogeny plan, with support and sampling/duplication uncertainty |
| GENOME-R06 | P1 | Compare WGS/TSA recoveries against versioned protein resources, separating locus, transcript, sequence and species counts |

Chain genomic HSPs by assembly, contig, strand and compatible query/genome order; preserve separate loci/paralogs and ambiguous chains. Fetch bounded locus windows for reconstruction; expand only where a truncated alignment warrants it. Never concatenate unrelated contigs/exons to manufacture a complete ORF. For TSA use transcript ORF translation and check assembly artefacts. Map reconstructed CDS back to source nucleotides, verify splice/frame consistency and flag unsupported ends, internal stops, ambiguous bases or assembly gaps. A candidate can be partial without being discarded; label an unobserved landmark unknown rather than substituted. Verify landmark correspondence by MSA, not regex alone. Compare full recovered proteins using the existing ORTH-3WAY BLOSUM62 global alignment policy (-10/-0.5; matches/ungapped pairs, coverage separate); use existing HMM profiles as exploratory ranking, not calibrated activity labels. Preserve sequence hashes and locus/accession aliases; do not collapse distinct loci solely because translations match.

### Stop/go and reporting

- Pilot passes only when a known annotated CYP736 locus is recovered with correct strand/exon structure and a matching translation (or documented assembly/version differences), and the returned taxonomy/database scope is verified. Retain failure evidence and correct scope or reconstruction before expansion.
- P0 completion means a traceable candidate table, raw search manifests, translated sequences with source coordinates and QC, and a landmark comparison for the searched taxa. No-hit, capped, unavailable and incomplete are distinct outcomes. Compare known positive recovery and general CYP recovery before interpreting negatives; no hit is not gene absence.
- A reproducible non-Iris candidate with pre-heme Ser and a divergent distal pattern is a useful result even without an IFS-like full motif. A fully conserved pattern outside Iris changes the observed distribution. Neither pattern establishes catalytic activity, direction of motif acquisition or ancestral status; use H evidence tier.
- Small source audits and the bounded pilot may proceed under the [MOD roadmap](../proposals/MOD-modularization-roadmap.md). Scaled discovery and new shared infrastructure remain gated by MS1–MS3; reuse existing retrieval/alignment/registry owners. No new pipeline, broad genome downloads, raw sequence archive commits, or automatic successor work is authorized by this proposal.
