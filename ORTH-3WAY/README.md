# Three-Way Convergent Homology Audit (`ORTH-3WAY/`): Full-A3M ColabFold (`mode=env`) and NCBI `clustered_nr`

Snapshot date: `2026-12-09 UTC`. Extends `ORTH-R01/R02` ([`../CYP71F/`](../CYP71F/)) to a matched three-way comparison across the three convergently evolved plant aryl-migration P450 anchors (`BcIFS` `WYV92565.1` / `CYP736D`, `TaCYP71F53` `UPL51477.1` / `ON108661.1` / `CYP71F`, and `GeCYP93C2` `Q9SXS3` / `CYP93C`; all `E2` biochemical anchors) using:

1. **ColabFold MMseqs2 API (`mode=env`):** Complete parsing of both returned A3M archives — `uniref.a3m` (`6,437–7,663` rows at `E ≤ 1e-5` per query) and `bfd.mgnify30.metaeuk30.smag30.a3m` (`6,120–7,191` rows at `E ≤ 1e-5`) — removing `MIN-R02`'s client-side 300-hit export truncation (ColabFold's server still applies its own internal MSA filtering).
2. **NCBI QBLAST (`clustered_nr` / `nr_cluster_seq`):** Live `blastp` search against NCBI's 90%-identity / 90%-length clustered `nr` (`E ≤ 1e-5`, zero identity filter, `HITLIST_SIZE = 500`) to capture current NCBI organism labels.

All homology-based counts and sequence comparisons below are **`H`-tier** (sequence homology only, not catalytic proof); see [`../README.md#reading-the-numbers`](../README.md#reading-the-numbers).

---

## 1. Three-Way Discovery Curves (`E ≤ 1e-5`)

### A. ColabFold MMseqs2 `mode=env` (full returned A3M archives, UniRef and BFD/Env reported separately)
Source: [`results/three_way_colabfold_env_curves.tsv`](results/three_way_colabfold_env_curves.tsv) · [`results/three_way_colabfold_env_summary.json`](results/three_way_colabfold_env_summary.json)

| `E2` anchor | Archive | Total `E ≤ 1e-5` (all `qcov`) | `>90%` (`qcov ≥ 80%`) | `>70%` (`qcov ≥ 80%`) | `>60%` (`qcov ≥ 80%`) | `>55%` (`qcov ≥ 80%`) | `>50%` (`qcov ≥ 80%`) | `>40%` (`qcov ≥ 80%`) | `>30%` (`qcov ≥ 80%`) | Max ID (`qcov ≥ 50%`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `BcIFS` (`WYV92565.1`, 531 aa) | UniRef (`uniref.a3m`) | 6,908 | 0 | 0 | 0 | 0 | 1 | 641 | 3,272 | 52.0% |
| `BcIFS` (`WYV92565.1`, 531 aa) | BFD/Env (`bfd.mgnify30...`) | 6,120 | 0 | 0 | 0 | 0 | 0 | 30 | 1,161 | 45.1% |
| `TaCYP71F53` (`UPL51477.1`, 503 aa) | UniRef (`uniref.a3m`) | 7,663 | 1 | 9 | 73 | 91 | 104 | 1,161 | 3,370 | 99.8% |
| `TaCYP71F53` (`UPL51477.1`, 503 aa) | BFD/Env (`bfd.mgnify30...`) | 6,636 | 0 | 1 | 11 | 13 | 18 | 139 | 929 | 72.1% |
| `GeCYP93C2` (`Q9SXS3`, 523 aa) | UniRef (`uniref.a3m`) | 6,437 | 1 | 22 | 23 | 24 | 41 | 485 | 1,529 | 100.0% |
| `GeCYP93C2` (`Q9SXS3`, 523 aa) | BFD/Env (`bfd.mgnify30...`) | 7,191 | 0 | 2 | 2 | 2 | 4 | 31 | 342 | 91.5% |

Notes on Table 1A:
- **No cross-archive deduplication in committed `Combined` rows:** `three_way_colabfold_env_curves.tsv` includes `Combined` rows equal to raw `UniRef + BFD/Env` sums (`13,028`, `14,299`, `13,628`), which double-count UniProt/UniClust30 accessions shared across `uniref.a3m` and `bfd.mgnify30.metaeuk30.smag30.a3m` (e.g., `M8A217` in `TaCYP71F53` and `Q3HNP6` in `GeCYP93C2`; 9/10, 9/10, and 10/10 of `top10_env_by_id` are UniProt accessions bundled in BFD rather than metagenomic `MGYP*` IDs). Use the per-archive rows above rather than treating `Combined` sums as unique sequences.
- **Self-hits and coverage:** `TaCYP71F53` (`UniRef100_A0A453M9E2`, `99.8%`) and `GeCYP93C2` (`UniRef100_Q9SXS3`, `100.0%`) include `>90%` self/near-self hits in UniRef, whereas `BcIFS` has 0. `Total` uses no `qcov` filter (`qcov ≥ 80%` totals are 4,128 / 1,683 for `BcIFS`; 4,743 / 1,672 for `TaCYP71F53`; 3,735 / 1,557 for `GeCYP93C2`). `Max ID` uses `qcov ≥ 50%` (for `GeCYP93C2` BFD/Env, `91.5%` is `Q3HNP6` at `58.7%` `qcov`; at `qcov ≥ 80%` max BFD/Env is `83.8%`, `B5L5I1`).
- **Build date unresolved:** ColabFold's database build date is not exposed by `api.colabfold.com`; the two *Iris pallida* UniProtKB entries (`2024-11-27`) do not appear in the parsed `uniref.a3m` output, and the cause remains unresolved (see [`../docs/readme-claim-audit.md`](../docs/readme-claim-audit.md), F1).

### B. NCBI `clustered_nr` (`nr_cluster_seq`, top-500 90%-clusters, `qcov ≥ 80%`)
Source: [`results/three_way_clustered_nr_curves.tsv`](results/three_way_clustered_nr_curves.tsv) · [`results/three_way_clustered_nr_summary.json`](results/three_way_clustered_nr_summary.json) · per-query hit TSVs (`results/clustered_nr_hits_*.tsv`)

| `E2` anchor | `>90%` (orgs) | `>70%` (orgs) | `>60%` (orgs) | `>55%` | `>50%` | `>40%` | Rank-500 cap floor | Taxonomic span (`>60%`, `qcov ≥ 80%`) |
|---|---:|---:|---:|---:|---:|---:|---|---|
| `BcIFS` (`WYV92565.1`) | 1 (1, self) | 2 (2) | 2 (2) | 2 | 3 | 499 | `420.6` bits (`E = 1.12e-138`) | Iridaceae (2 species: *Iris domestica* [self], *Iris pallida*) |
| `TaCYP71F53` (`UPL51477.1`) | 1 (1, self) | 8 (4; 3 spp.) | 101 (16; 15 spp.) | 146 | 177 | 467 | `422.9` bits (`E = 8.79e-140`) | Pooideae grasses (15 species, 16 NCBI organism strings: *Triticum*, *Aegilops*, *Hordeum*, *Secale*, *Brachypodium*, *Lolium*, *Festuca*, *Alopecurus*) |
| `GeCYP93C2` (`Q9SXS3`) | 1 (1) | 36 (27) | 36 (27) | 40 | 67 | 486 | `431.4` bits (`E = 1.03e-142`) | Papilionoideae legumes (27 species: *Glycine*, *Medicago*, *Lotus*, *Cicer*, *Arachis*, *Cajanus*, *Lupinus*, *Phaseolus*, *Trifolium*, *Caragana*, etc.) |

Notes on Table 1B:
- **500-cluster cap floor:** All three searches saturated at 500 clusters (`hitlist_capped = 1`), ranked by bit score / E-value (`420.6–431.4` bits at rank 500, far stricter than `E ≤ 1e-5`). Shorter hits at `50–55%` identity can fall near or below the cap — for example, *Asparagus officinalis* `XP_020270790.1` (`428 aa`, `50.62%` ID, `qcov = 75.89%`) sits at rank 337 (`426.8` bits, only `6.2` bits above `BcIFS`'s rank-500 floor). All `>50%` and `>40%` cluster counts are therefore lower bounds for shorter or partial homologs.
- **Self-hits and representative-only taxa:** `BcIFS` (`WYV92565.1`, `100.00%`) and `TaCYP71F53` (`XP_044399918.1`, `100.00%`) include exact self-clusters (`BcIFS` has 1 non-self cluster `>60%`). For `GeCYP93C2`, *Glycyrrhiza echinata* is collapsed into the *Caragana arborescens* 90%-cluster (`AEQ39026.1`, `90.84%`), so cluster-representative organism counts understate total member species.
- **Species vs. NCBI organism strings:** `TaCYP71F53` counts both *Hordeum vulgare* and *Hordeum vulgare subsp. vulgare* as separate organism strings (`unique_orgs_qcov80`), yielding 4 organism strings across 3 Triticeae species at `>70%` (*H. vulgare*, *T. aestivum*, *T. urartu*) and 16 organism strings across 15 species at `>60%`. For `GeCYP93C2`, both *Astragalus mongholicus* hits (`58.70%` and `64.63%` `qcov`) fail `qcov ≥ 80%` and are excluded.

---

## 2. Findings (`H`-Tier)

1. **Shared pre-heme `Ser` in *Asparagus officinalis* (Asparagaceae, order Asparagales) ([`results/asparagales_cyp736d_landmarks.tsv`](results/asparagales_cyp736d_landmarks.tsv)):**
   - Complete A3M parsing of ColabFold UniRef (`A0A5P1EPE4`, `52.0%` MMseqs2, `E = 3.30e-106`, bit score `366`, `qcov = 83.8%` — absent from [`../MIN-R02/`](../MIN-R02/)'s top-300 export) and live NCBI `clustered_nr` (`ONK66679.1`, `53.03%` BLAST, `qcov = 83.62%`, rank 25) both return the same **471-aa *A. officinalis* protein** (`sha256_12 = 46bda5a1c1cc`; `54.55%` aligned-residue identity over 440 ungapped residue pairs to `BcIFS`, Biopython global `BLOSUM62`, open `−10` / extend `−0.5`), alongside a second *A. officinalis* protein, **`XP_020270790.1`** (428 aa, `sha256_12 = 7c2fa5f44b69`, `52.10%` over 428 residue pairs; `50.62%` BLAST, `qcov = 75.89%`, rank 337 — excluded from Table 1B's `qcov ≥ 80%` count of 3).
   - Both *Asparagus* proteins (family Asparagaceae, same monocot order Asparagales as Iridaceae) carry an intact `SFGSGRRMCAG` heme-binding motif (`S368`/`S361`, `C376`/`C369`) and canonical K-helix `ETLR` (`E295..R298` / `E289..R292`), matching **6/12** `BcIFS` landmarks: pre-heme `Ser` (`S368`/`S361`; present in 1/236 motif-matching entries among the first 250 results of `MIN-R02`'s capped UniProt `CYP736` query, F15) plus 5 broadly conserved P450/I-helix/heme positions (`D322`, `D329`, `T330`, `C464`, `T507`). For baseline context, `asparagales_cyp736d_landmarks.tsv` also includes `GeCYP93C2_Q9SXS3` (Fabaceae), which matches **7/12** landmarks while carrying canonical pre-heme `Pro` (`P442`). Neither *Asparagus* sequence carries `BcIFS`'s `SRS2`/`SRS5` residues (`M145`/`M139` vs. `L222`; `N303–I306–F307` and `S297–M300–F301` vs. `L391–V394–I395`). Whether pre-heme `Ser` arose once in Asparagales or convergently (cf. gymnosperm *Picea glauca* in `MIN-R02`) requires a rooted phylogeny and remains untested.
2. **SHA-256 alias resolution of *Iris pallida* `KAJ6793393.1`:**
   - Live `clustered_nr` returned `KAJ6793393.1` (*Iris pallida*, `88.32%` BLAST local identity over 531 gapped columns, `qcov = 100.00%`) as the sole non-self 90%-cluster representative `>60%` for `BcIFS`. SHA-256 comparison (`asparagales_cyp736d_landmarks.tsv`, which retains duplicate-alias rows explicitly to prove identity) confirms `KAJ6793393.1` (`514 aa`, `sha256_12 = e50d8d3d7739`, `92.61%` aligned-residue `BLOSUM62` identity over 514 pairs, `12/12` landmarks) is identical to `KAJ6813203.1` / `A0AAX6DNM9`. Public repositories therefore hold **2 distinct *I. pallida* `CYP736D` protein sequences across 3 GenBank records** (`KAJ6813203.1` = `KAJ6793393.1` = `A0AAX6DNM9`; `KAJ6793392.1` = `A0AAX6DNI0`).
3. **Three contrasting similarity-profile shapes (`H`-tier, subject to clade sequencing depth):**
   - **`CYP93C` (`GeCYP93C2`):** Flat high-identity plateau across 27 Papilionoideae legume species (36 clusters `>70%` and 36 `>60%`, rising to 67 `>50%`).
   - **`CYP71F53` (`TaCYP71F53`):** 8 clusters `>70%` across 3 Triticeae species (4 organism strings), expanding to 101 clusters `>60%` across 15 Pooideae grass species (16 organism strings).
   - **`CYP736D` (`BcIFS`):** 0 hits `>60%` in ColabFold UniRef or BFD/Env; 2 clusters `>60%` in `clustered_nr` (self + 1 *I. pallida* cluster), with the nearest non-Iridaceae hits in *Asparagus officinalis* (`52.10–54.55%` aligned-residue `BLOSUM62`). Cross-clade counts also reflect much denser genome sampling in grasses and legumes than in Iridaceae/Asparagales.

---

## Glossary

- **`A3M`:** Compact multiple-sequence-alignment format returned by ColabFold's MMseqs2 server; sequence header lines carry target ID, bit score, fractional identity, E-value, and alignment coordinates.
- **`mode=env` (`uniref.a3m` + `bfd.mgnify30.metaeuk30.smag30.a3m`):** ColabFold MMseqs2 API search mode querying both UniRef30 and the combined BFD (which incorporates UniClust30/UniProt accessions) + MGnify30 + MetaEuk30 + SMAG30 database.
- **`clustered_nr` (`nr_cluster_seq`):** NCBI non-redundant protein database clustered at 90% sequence identity and 90% length coverage via MMseqs2 (`nr_cluster_seq` is the NCBI QBLAST database identifier).
- **`qcov`:** Query alignment coverage percentage relative to full query length.
- **`sha256_12`:** First 12 hexadecimal characters of the SHA-256 digest of the uppercase, stop-codon-stripped amino-acid sequence.
- **`E2` / `H`-tier:** `E2` = biochemically characterized enzyme anchor; `H` = sequence-homology evidence only (no individual enzymatic assay).
- **Aligned-residue `BLOSUM62` identity (`aligned_cols` in `asparagales_cyp736d_landmarks.tsv`):** `100 × matches / ungapped_aligned_pairs` from Biopython `PairwiseAligner(mode="global")` with `BLOSUM62`, `open_gap_score = -10.0`, `extend_gap_score = -0.5` (terminal gaps penalized).

---

## Reproduction

All scripts carry PEP 723 inline dependencies (`uv run`) and require live network access (`api.colabfold.com`, NCBI QBLAST/E-utilities, UniProt). `--email` is required by NCBI's QBLAST/Entrez usage policy for uncached submissions; `verify_asparagales_landmarks.py` runs independently of the first two scripts (loading `BcIFS` and `GeCYP93C2` from `MIN-R01/min_r01_curated_seeds.fasta` and fetching the remaining 6 accessions live).

```bash
uv run ORTH-3WAY/scripts/run_colabfold_env_3way.py --base-dir . --out-dir ORTH-3WAY/results
uv run ORTH-3WAY/scripts/run_clustered_nr_3way.py --base-dir . --out-dir ORTH-3WAY/results --email <your-email>
uv run ORTH-3WAY/scripts/verify_asparagales_landmarks.py --base-dir . --out-dir ORTH-3WAY/results
```
