# CYP450 Mining Playbook — Four-Stratum Eukaryotic & Bacterial Discovery Architecture

## Plain Summary

Mining cytochrome P450 (CYP) enzymes across modern genomic, transcriptomic, and structural archives cannot use a single uniform workflow because **eukaryotic (plant/fungal/animal) multi-exon CYPs** and **bacterial intronless CYPs** fail in completely different ways:

- **Prokaryotic gene callers split plant genomic CYPs at introns:** Petabase-scale protein releases built with metagenomic Prodigal (such as Logan `proteins-c1.0`) work well for intronless bacterial CYPs and spliced eukaryotic RNA-seq contigs, but split intron-bearing plant/fungal WGS loci. Non-detection in Prodigal-translated protein archives never implies genomic absence in a plant or fungus.
- **Public plant genomes are overwhelmingly unannotated:** Live NCBI reconnaissance (`2026-12-31 UTC`) confirms `48/49` Iridaceae WGS assemblies lack nuclear protein annotation—including two unscanned chromosome-level *Iris* genomes (`GCA_061082515.1` *I. potaninii*, `381.51 Mb` scaffold N50; `GCA_964204905.1` *I. foetidissima*, `330.14 Mb` scaffold N50)—requiring splice-aware protein-to-genome alignment (`miniprot` / GALBA).
- **RNA-seq SRA & 1KP fill taxa that have zero NCBI TSAs:** Live ENA (`PRJEB21674`) and NCBI SRA audits show that *Sisyrinchium angustifolium* (`ERR2040737` + `8` RNA-seq SRA runs) and `8/9` previously unsampled Asparagales families (`Hypoxidaceae` `35` runs + `Curculigo sp. 1KP` `ERR3487379`; `Tecophilaeaceae` `28`; `Doryanthaceae` `1` WGS + `1` RNA-seq; plus `Asteliaceae`, `Boryaceae`, `Ixioliriaceae`, `Lanariaceae`, `Xeronemataceae`) have live RNA-seq runs, whereas *Moraea*, *Dietes*, *Ferraria*, *Nivenia*, *Aristea*, *Isophysis*, and *Patersonia* remain confirmed `0/0/0` public-archive absences.
- **Fine substrate/regioselectivity requires pocket-level 3D and co-expression/BGC layers:** Global exact Foldseek `3Di` misses rigid-backbone side-chain steric switches (as demonstrated in [`NEXT-E`](../NEXT-E/README.md) on `5OHXS` `G373`/`A373`), and full-sequence protein language model similarity is vulnerable to genus concentration. Pairing **MSA-anchored landmarks + `Distal_10A`/`SRS1–6` pocket masks + active-site 3D search (`ActSeek`) + `plantiSMASH 2.0`/co-expression** provides the required specificity while preserving strict evidence-tier boundaries (`E1`, `E2`, `M2`, `H`).

> **Scope & Non-Claim Boundary:** This document is a methodological architecture and live `2026-12-31 UTC` archive-readiness playbook extending [`GENOME-wgs-tsa-discovery.md`](GENOME-wgs-tsa-discovery.md). Sequence/structural mining yields strictly **`H`** (homology) or **`M2`** (structural model) leads; enzymatic function always requires **`E2`** biochemical assay validation.

---

## 1. Four-Stratum Mining Architecture (Eukaryotic vs. Bacterial CYPs)

| Stratum | Target Domain | Primary Archives | Search & Gene-Calling Engine | Mandatory Guardrails |
|---|---|---|---|---|
| **Stratum 1: Spliced Eukaryotic WGS** | Multi-exon plant, fungal, and animal CYPs in unannotated genomes | NCBI WGS (Earth BioGenome Project, Iridaceae `49` assemblies, Asparagales, `Maclura`, `Ficus`, `Bryum`) | `miniprot` ([Li 2023](https://doi.org/10.1093/bioinformatics/btad014)) / GALBA ([Brůna et al. 2023](https://doi.org/10.1186/s12859-023-05449-z)) | Always run an annotated positive control (`GCA_029216955.1` *I. pallida*) first; retain `fs`/`stops`/`partial` as post-hit QC tiers; never concatenate separate contigs. |
| **Stratum 2: Spliced Transcriptomes & RNA-seq Archives** | Expressed plant/fungal CYPs across clades lacking WGS or NCBI TSAs | NCBI TSA, 1KP (`PRJEB21674`, [Carpenter et al. 2019](https://doi.org/10.1093/gigascience/giz126)), RNA-seq-filtered Logan ([Chikhi et al. 2024](https://doi.org/10.1101/2024.07.30.605881)) & MetaGraph ([Karasikov et al. 2025](https://doi.org/10.1038/s41586-025-09603-w)) | 6-frame ORF (`≥ 120 aa`) + competitive differential `pyhmmer` (`target − non-target Δ-bits`) + column-reversed decoy HMM | Deduplicate by SRA run (`[SED]RR\d+`) and BioSample; log organ/tissue coverage; non-detection in RNA-seq never proves genomic absence. |
| **Stratum 3: Intronless Bacterial & Metagenomic Archives** | Bacterial CYPs & redox-partner fusions (`CYP102`, `CYP116B`) | GTDB, NCBI `nr_cluster_seq`, `MGnify30`, petabase Logan protein releases | Two-stage sweep (uncapped Stage-1 cluster reps → capped Stage-2 member expansion with explicit truncation flags) + `E ≤ 1e-6` decoy-calibrated HMMs | Prefilter-time taxonomic stratification (phylum/order) to stop mega-clade saturation; split multi-domain P450–CPR fusions before structural/HMM clustering; deduplicate BioSamples across overlapping archives. |
| **Stratum 4: Active-Site 3D, Genomic Context & Reaction Prioritization** | Functional/substrate prioritization within large CYP paralog arrays | AFDB ([2025](https://doi.org/10.1093/nar/gkaf1226)), PCPD ([Wang et al. 2021](https://doi.org/10.1016/j.synbio.2021.04.004)), P450Rdb ([Zhang et al. 2023](https://doi.org/10.1016/j.jare.2023.10.012)), CYPED ([Sirim et al. 2009](https://doi.org/10.1186/1471-2091-10-27)) | `Distal_10A` + `SRS1–6` AA/steric masks, `ActSeek` ([Castillo et al. 2025](https://doi.org/10.1093/bioinformatics/btaf424)), `plantiSMASH 2.0` ([Del Pup et al. 2026](https://doi.org/10.1016/j.jmb.2026.169798)), single-cell/tissue co-expression, `FusionESP` ([Du et al. 2025](https://doi.org/10.1021/acs.jcim.4c02357)) | Separate Dataset A (sequence diversity) from Dataset B (contiguous chromosomal BGC synteny, flagging contig-end loci `ambiguous`); gate Foldseek/AFDB on `pLDDT ≥ 70` (single-sequence `< 50` = `UNASSESSABLE`); evaluate ML strictly on unseen-genus / `≤ 50%`-ID lineage splits. |

---

## 2. Mandatory Methodological Guardrails

1. **Never rely on keyword or name queries:** Public plant P450s are routinely generically named (`"Cytochrome P450"`) or misassigned across subfamilies (e.g., *Iris pallida* `CYP736D` homologs annotated as `"CYP736A12-like"`). Always mine by sequence, competitive HMM profile, or 3D active-site geometry.
2. **Defeat top-K rank crowding at prefilter time:** Mega-clans (`CYP71`, `CYP72`, `CYP85`) rapidly saturate fixed `HITLIST_SIZE` / `max_seqs` caps, hiding entire plant orders or kingdoms behind close paralogs. Partition searches by taxonomic stratum at prefilter time and rescore the union on a frozen common database size (`--dbsize`), rather than post-filtering a capped hitlist.
3. **Use competitive differential HMMs + column-reversed decoy calibration:** Raw HMM `argmax` leaks divergent clan members without gathering thresholds, and loose `E ≤ 1e-3` cutoffs generate false positives at `100M+` sequence scale. Score `target − non-target Δ-bitscore`, co-search shuffled/column-reversed decoy HMMs to calibrate empirical `E`-value ceilings (`E ≤ 1e-6` at petabase/metagenome scale), and adjudicate final subfamily membership on a fixed maximum-likelihood phylogeny (`IQ-TREE` `Q.PLANT`) rather than pairwise identity cutoffs alone ([Hansen et al. 2021](https://doi.org/10.1016/j.molp.2021.06.028); [Fang et al. 2024](https://doi.org/10.1093/gbe/evae240)).
4. **MSA-anchored landmarks and post-hit QC tiers (never raw regex or silent deletion):** Raw regex screens produce false positives on deletion mutants (see [ADR-03](../docs/decisions.md)). Emit an unfiltered full-parent length histogram first, retain partial/frameshift/internal-stop hits in labeled cohorts, and verify catalytic motifs (`EXXR`, `FxxGxRxCxG`, `SRS1–6`) exclusively through MSA column correspondence (`pyfamsa`/`MAFFT`).
5. **Domain splitting before structural search & pocket-level specificity:** For multi-domain fusions (bacterial `CYP102`/`CYP116B`, fungal `CYP505`, tandem plant fusions), split domains by `Cα` contact / PAE graph before running Foldseek ([van Kempen et al. 2024](https://doi.org/10.1038/s41587-023-01773-0)). Do not use global exact `3Di` alone for fine catalytic-specificity mining; pair 3D heme-pocket masks (`Distal_10A`/`SRS1–6` AA + steric volume) or active-site search (`ActSeek`) with reaction-conditioned baselines (`P450Rdb`, `ESP`/`FusionESP`).
6. **Exact-SHA256 metadata-union deduplication & provenance separation:** Key deduplicated protein tables by uppercase stop-stripped `canonical_protein_sha256` while aggregating the **union** of accessions, BioSamples, SRA runs, and fragment flags (never discard links via first-record dedup). Keep explicit truncation/cap flags whenever a search or cluster-expansion stage is bounded.

---

## 3. Live Archive Reconnaissance (`2026-12-31 UTC`)

Two machine-readable live reconnaissance tables accompany this playbook:
- [`CYP-MINING-iridaceae-wgs-queue.tsv`](CYP-MINING-iridaceae-wgs-queue.tsv): all `49` live NCBI Iridaceae WGS assemblies classified into `miniprot` execution tiers.
- [`CYP-MINING-taxa-recon.tsv`](CYP-MINING-taxa-recon.tsv): live NCBI Assembly, NCBI TSA, NCBI RNA-seq SRA, and ENA 1KP (`PRJEB21674`) counts across `21` previously unsampled Asparagales, Iridaceae, and non-monocot isoflavonoid taxa.

### 3.1 Immediate Wave-3 High-Contiguity Iridaceae WGS `miniprot` Queue (`6` Unscanned Assemblies)

Out of `49` live NCBI Iridaceae WGS assemblies (`3` Chromosome, `41` Scaffold, `5` Contig; `48/49` unannotated; `8` completed in [`MIN-R02` Wave 2](../MIN-R02/genome_pilot/README.md)), **`6` high-contiguity assemblies (`scafN50 ≥ 14 Mb`)** are prioritized ahead of the `35` remaining short-read drafts (`47.39 Gb`):

| Priority Tier | Assembly | Organism | Level | Size | Scaffold N50 | Purpose |
|---|---|---|---|---:|---:|---|
| `P0_positive_control` | `GCA_029216955.1` | *Iris pallida* (annotated) | Scaffold | `13.49 Gb` | `14.34 Mb` | Mandatory `miniprot` exon-structure + exact-CDS recovery control (`KAJ6813203.1`, `KAJ6793392.1`). |
| `P0_wave3_chromosome_primary` | `GCA_061082515.1` | *Iris potaninii* | Chromosome | `5.57 Gb` | `381.51 Mb` | Unscanned chromosome-level *Iris* genome (`Pseudoregelia`); tests Step-2 `S456`/`Y456` + chromosomal BGC synteny. |
| `P0_wave3_chromosome_primary` | `GCA_964204905.1` | *Iris foetidissima* | Chromosome | `6.99 Gb` | `330.14 Mb` | Unscanned chromosome-level *Limniris* genome; independent test of *Limniris* `Y456` tandem loci + synteny. |
| `P1_wave3_alt_haplotype` | `GCA_964204935.1` | *Iris foetidissima* (alt hap) | Scaffold | `6.88 Gb` | `316.39 Mb` | Haplotype/allelic variation check paired with `GCA_964204905.1`. |
| `P1_wave3_alt_haplotype` | `GCA_036927795.1` | *Iris macrosiphon* (alt hap) | Scaffold | `4.33 Gb` | `189.71 Mb` | Haplotype confirmation of Wave-2 `23 kb` inverted-tandem `Y456` pair (`GCA_036927545.1`). |
| `P1_wave3_alt_haplotype` | `GCA_966184055.1` | *Crocus tommasinianus* (alt hap) | Scaffold | `2.00 Gb` | `227.52 Mb` | Haplotype confirmation of Crocoideae `T330→P330` / `P456` locus (`GCA_966184185.1`). |

### 3.2 Taxa Unlocked by RNA-seq SRA & 1KP (`PRJEB21674`) vs. Confirmed Archive Absences

- **Unlocks for previously unsampled Iridaceae & Asparagales clades (zero NCBI TSAs, live RNA-seq SRA / 1KP present):**
  - *Sisyrinchium* (tribe `Sisyrinchieae`): **`8` NCBI RNA-seq SRA runs** + 1KP `ERR2040737` (*S. angustifolium*).
  - `Hypoxidaceae`: **`35` NCBI RNA-seq SRA runs** + 1KP `ERR3487379` (*Curculigo* sp. 1KP).
  - `Tecophilaeaceae`: **`28` NCBI RNA-seq SRA runs**.
  - `Doryanthaceae`: **`1` NCBI WGS assembly** + `1` RNA-seq SRA run.
  - `Asteliaceae` (`2`), `Boryaceae` (`1`), `Ixioliriaceae` (`1`), `Lanariaceae` (`1`), `Xeronemataceae` (`1`): `1–2` RNA-seq SRA runs each (`8/9` previously unsampled Asparagales families reachable via RNA-seq-filtered Logan/SRA assembly!).
- **Confirmed `0 / 0 / 0` true public-archive absences (`2026-12-31 UTC`):** *Moraea*, *Dietes*, *Ferraria*, *Nivenia*, *Aristea*, *Isophysis*, *Patersonia*, and `Blandfordiaceae` have zero assemblies, zero TSAs, and zero RNA-seq SRA runs on NCBI.
- **Ready-to-mine non-monocot isoflavonoid producers:** *Ficus* (`19` WGS, `141,736` TSA, `378` RNA-seq SRA, 1KP `ERR2040415`), *Araucaria* (`70,476` TSA, `44` RNA-seq SRA, 1KP `ERR2040798`), *Maclura* (`2` WGS, `47` RNA-seq SRA), and *Bryum* (`5` WGS, `24` RNA-seq SRA).

---

## 4. Prioritized Execution Queue (Workstation / Offline-Reproducible)

1. **Wave 3A (`P0`):** Run `miniprot` + `pyfamsa` 14-landmark audit on `GCA_029216955.1` (*I. pallida* positive control), `GCA_061082515.1` (*I. potaninii*), and `GCA_964204905.1` (*I. foetidissima*), followed by `plantiSMASH 2.0` + flanking-gene synteny around recovered `CYP736D` loci (Dataset B).
2. **Wave 3B (`P0`):** Mine the `1KP` (`PRJEB21674`) target panel (`Sisyrinchium`, `Curculigo`, `Araucaria`, `Ficus`, `Picea`, `Taxus`, `Agave`, `Aloe`, `Asparagus`, `Lomandra`, `Yucca`) and RNA-seq-filtered Logan contigs for `Sisyrinchium` + the `8` newly unlocked Asparagales families using competitive `pyhmmer` + reversed decoy calibration.
3. **Wave 3C (`P1`):** Expand multi-seed competitive HMM profiles once Wave 3A/3B verify additional `CYP736D` clades; run `miniprot` across the remaining `35` short-read Iridaceae drafts + `Maclura`/`Bryum`/`Ficus` WGS assemblies.
4. **Wave 4 (`P1`):** Anchor `Distal_10A`/`SRS1–6` pocket descriptors + `ActSeek` active-site templates on `P450Rdb` reaction classes, and evaluate co-expression / `FusionESP` prioritization strictly on unseen-genus / `≤ 50%`-ID lineage splits.

---

## 5. Live-Verified Literature References

All 21 DOIs below were live-verified on `2026-12-31 UTC` across OpenAlex, Crossref, Europe PMC, and PubMed (`0` retracted):

| Topic | Citation | Verified DOI |
|---|---|---|
| Petabase archives | Chikhi et al. (2024), *Logan: Planetary-Scale Genome Assembly Surveys Life's Diversity*, bioRxiv | https://doi.org/10.1101/2024.07.30.605881 |
| Petabase alignment | Edgar et al. (2022), *Petabase-scale sequence alignment catalyses viral discovery*, *Nature* | https://doi.org/10.1038/s41586-021-04332-2 |
| Petabase search | Karasikov et al. (2025), *Efficient and accurate search in petabase-scale sequence repositories*, *Nature* | https://doi.org/10.1038/s41586-025-09603-w |
| Plant transcriptomes | Carpenter et al. (2019), *Access to RNA-sequencing data from 1,173 plant species (1KP)*, *GigaScience* | https://doi.org/10.1093/gigascience/giz126 |
| Spliced gene calling | Li (2023), *Protein-to-genome alignment with miniprot*, *Bioinformatics* | https://doi.org/10.1093/bioinformatics/btad014 |
| Spliced annotation | Brůna et al. (2023), *Galba: genome annotation with miniprot and AUGUSTUS*, *BMC Bioinformatics* | https://doi.org/10.1186/s12859-023-05449-z |
| Plant P450 evolution | Hansen et al. (2021), *Plant cytochrome P450 plasticity and evolution*, *Molecular Plant* | https://doi.org/10.1016/j.molp.2021.06.028 |
| Plant P450 evolution | Fang et al. (2024), *Comprehensive Review on Plant Cytochrome P450 Evolution*, *Genome Biol. Evol.* | https://doi.org/10.1093/gbe/evae240 |
| Plant BGCs | Kautsar et al. (2017), *plantiSMASH*, *Nucleic Acids Research* | https://doi.org/10.1093/nar/gkx305 |
| Plant BGCs | Del Pup et al. (2026), *plantiSMASH 2.0*, *Journal of Molecular Biology* | https://doi.org/10.1016/j.jmb.2026.169798 |
| Multi-omics discovery | Singh et al. (2022), *Integrative omics approaches for biosynthetic pathway discovery in plants*, *Nat. Prod. Rep.* | https://doi.org/10.1039/d2np00032f |
| Single-cell metabolism | Ntelkis et al. (2025), *Plant metabolism: Zoom in to the single-cell level*, *Plant Physiology* | https://doi.org/10.1093/plphys/kiaf375 |
| Structural search | van Kempen et al. (2024), *Fast and accurate protein structure search with Foldseek*, *Nat. Biotechnol.* | https://doi.org/10.1038/s41587-023-01773-0 |
| Active-site 3D search | Castillo et al. (2025), *ActSeek: fast and accurate search algorithm of active sites in AlphaFold Database*, *Bioinformatics* | https://doi.org/10.1093/bioinformatics/btaf424 |
| P450 reaction DB | Zhang et al. (2023), *P450Rdb: A manually curated database of reactions catalyzed by cytochrome P450 enzymes*, *J. Adv. Res.* | https://doi.org/10.1016/j.jare.2023.10.012 |
| Plant P450 structural DB | Wang et al. (2021), *PCPD: Plant cytochrome P450 database*, *Synth. Syst. Biotechnol.* | https://doi.org/10.1016/j.synbio.2021.04.004 |
| P450 engineering DB | Sirim et al. (2009), *The Cytochrome P450 Engineering Database (CYPED)*, *BMC Biochemistry* | https://doi.org/10.1186/1471-2091-10-27 |
| Enzyme–substrate ML | Kroll et al. (2023), *A general model to predict small molecule substrates of enzymes (ESP)*, *Nat. Commun.* | https://doi.org/10.1038/s41467-023-38347-2 |
| Enzyme–substrate ML | Du et al. (2025), *FusionESP*, *J. Chem. Inf. Model.* | https://doi.org/10.1021/acs.jcim.4c02357 |
| ML enzyme mining | Moorhoff et al. (2025), *Machine Learning-Driven Enzyme Mining*, *ACS Catalysis* | https://doi.org/10.1021/acscatal.5c04814 |
| Reaction retrieval | Luo et al. (2026), *Scalable Enzyme–Reaction Retrieval Enables Metagenomic Biocatalyst Discovery*, bioRxiv | https://doi.org/10.64898/2026.10.15.759509 |
