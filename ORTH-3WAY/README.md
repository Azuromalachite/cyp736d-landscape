# Three-Way Convergent Homology Audit (`ORTH-3WAY/`): Uncapped ColabFold (`mode=env`) & Live NCBI `clustered_nr`

Snapshot date: `2026-12-09 UTC`. Extends `ORTH-R01/R02` ([`../CYP71F/`](../CYP71F/)) to a matched **three-way comparison** across all three convergently evolved plant aryl-migration P450 lineages (`BcIFS` `CYP736D`, `TaCYP71F53` `CYP71F`, and `GeCYP93C2` `CYP93C`) using:
1. **ColabFold MMseqs2 API (`mode=env` — largest ColabFold database):** Full uncapped A3M parsing across **UniRef + BFD/MGnify30/MetaEuk30/SMAG30** (`13,028–14,299` hits `E ≤ 1e-5` per query), removing the top-300 E-value truncation from earlier exports.
2. **Live 2026 NCBI QBLAST (`clustered_nr` / `nr_cluster_seq`):** Live 90%-identity / 90%-length clustered `nr` (`E ≤ 1e-5`, zero identity filter, top-500 clusters) — overcoming the `>7 h` full-`nr` queue encountered in `CYP71F/` while capturing 2026 NCBI organism metadata.

All taxonomic/sequence-level findings below are **`H`-tier** (sequence homology only, not catalytic proof); see [`../README.md#evidence-tier-legend`](../README.md#evidence-tier-legend).

---

## 1. Three-Way Discovery Curves (`E ≤ 1e-5`, `qcov ≥ 80%`)

### A. ColabFold MMseqs2 Largest DB (`UniRef` + `BFD/MGnify30/MetaEuk30/SMAG30`, uncapped)
Source: [`results/three_way_colabfold_env_curves.tsv`](results/three_way_colabfold_env_curves.tsv) · [`results/three_way_colabfold_env_summary.json`](results/three_way_colabfold_env_summary.json)

| Query (`E2` Anchor) | Total `E ≤ 1e-5` (UniRef + Env) | `>90%` | `>70%` | `>60%` | `>55%` | `>50%` | `>40%` | `>30%` | Max ID (UniRef / Env, `qcov ≥ 50%`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`BcIFS` (`WYV92565.1`, `CYP736D`)** | `13,028` (`6,908` + `6,120`) | `0` | `0` | **`0`** | `0` | **`1`** | `671` | `4,433` | `52.00%` / `45.10%` |
| **`TaCYP71F53` (`ON108661.1`, `CYP71F`)** | `14,299` (`7,663` + `6,636`) | `1` | `10` | **`84`** (`73`+`11`) | `104` | `122` | `1,300` | `4,299` | `99.80%` / `72.10%` |
| **`GeCYP93C2` (`Q9SXS3`, `CYP93C`)** | `13,628` (`6,437` + `7,191`) | `1` | `24` | **`25`** (`23`+`2`) | `26` | `45` | `516` | `1,871` | `100.00%` / `91.50%` |

*(ColabFold database build date is not exposed by `api.colabfold.com`; its UniRef snapshot predates recent *Iris pallida* GenBank deposits.)*

### B. Live 2026 NCBI `clustered_nr` (`nr_cluster_seq`, top-500 90%-clusters, `qcov ≥ 80%`)
Source: [`results/three_way_clustered_nr_curves.tsv`](results/three_way_clustered_nr_curves.tsv) · [`results/three_way_clustered_nr_summary.json`](results/three_way_clustered_nr_summary.json)

| Query (`E2` Anchor) | `>90%` (orgs) | `>70%` (orgs) | `>60%` (orgs) | `>55%` | `>50%` | `>40%` | Taxonomic Span (`>60%`, `qcov ≥ 80%`) |
|---|---|---|---|---:|---:|---:|---|
| **`BcIFS` (`WYV92565.1`, `CYP736D`)** | `1` (`1`) | `2` (`2`) | **`2` (`2`)** | `2` | `3` | `499` | **Only Iridaceae (`2` spp.):** *Iris domestica*, *Iris pallida* |
| **`TaCYP71F53` (`ON108661.1`, `CYP71F`)** | `1` (`1`) | `8` (`4`) | **`101` (`16`)** | `146` | `177` | `467` | **Pooideae grasses (`16` spp.):** *Triticum*, *Aegilops*, *Hordeum*, *Secale*, *Brachypodium*, *Lolium*, *Festuca*, *Alopecurus* |
| **`GeCYP93C2` (`Q9SXS3`, `CYP93C`)** | `1` (`1`) | **`36` (`27`)** | **`36` (`27`)** | `40` | `67` | `486` | **Papilionoideae legumes (`27` spp.):** *Glycine*, *Medicago*, *Lotus*, *Cicer*, *Arachis*, *Cajanus*, *Lupinus*, *Astragalus*, *Caragana*, etc. |

*(All three `clustered_nr` searches hit the `500`-cluster cap at `E ≤ 1e-5`, so `>40%` / unfiltered counts are lower bounds; `>50%`–`>90%` cluster counts sit well above the cap boundary.)*

---

## 2. Key Empirical Discoveries (`H`-Tier)

1. **Asparagales Pre-Heme `Ser` Stepping-Stone in *Asparagus officinalis* ([`results/asparagales_cyp736d_landmarks.tsv`](results/asparagales_cyp736d_landmarks.tsv)):**
   - Uncapped ColabFold UniRef (`A0A5P1EPE4`, `52.00%` MMseqs2) and live NCBI `clustered_nr` (`ONK66679.1`, `53.03%` BLAST) independently converged on the **exact same *Asparagus officinalis* protein** (`471 aa`, `sha256=46bda5a1c1cc`, `54.55%` global `BLOSUM62` vs. `BcIFS`; buried past rank #300 by E-value in `MIN-R02`'s top-300 export due to its shorter length), alongside a second distinct *A. officinalis* paralog **`XP_020270790.1`** (`428 aa`, `sha256=7c2fa5f44b69`, `52.10%` `BLOSUM62`).
   - Both *Asparagus* proteins (family Asparagaceae, order **Asparagales** — the same monocot order as Iridaceae) **already conserve the rare pre-heme `Ser`** (`S368` / `S361`, `SFGS`, present in only `1/236` UniProt `CYP736`s in `MIN-R02`) plus `I-helix Thr` (`T242`/`T236`) and `SRS6 Thr` (`T417`/`T410`) (`6/12` `BcIFS` landmarks), **while lacking the `BcIFS` `SRS2`/`SRS5` active-site suite** (`M145`/`M139` vs. `L222`; `N303–I306–F307` / `S297–M300–F301` vs. `L391–V394–I395`). This supports a testable `H`-tier evolutionary hypothesis: pre-heme `Ser` arose earlier in Asparagales `CYP736` evolution before Iridaceae `CYP736D` acquired the `L222` + `L391–V394–I395` pocket architecture.
2. **Exact SHA-256 Alias Resolution of *Iris pallida* `KAJ6793393.1`:**
   - Live `clustered_nr` returned **`KAJ6793393.1`** (*Iris pallida*, `88.32%` BLAST local identity over `531` gapped columns) as a distinct 90%-cluster representative separate from `BcIFS` (`WYV92565.1`). Direct SHA-256 verification confirms `KAJ6793393.1` (`514 aa`, `sha256=e50d8d3d7739`, `92.61%` ungapped `BLOSUM62`, `12/12` landmarks) is an **exact protein-sequence duplicate of `KAJ6813203.1` / `A0AAX6DNM9`**, confirming `2` distinct public *I. pallida* `CYP736D` protein sequences across `3` GenBank records (`KAJ6813203.1` = `KAJ6793393.1` = `A0AAX6DNM9`; `KAJ6793392.1` = `A0AAX6DNI0`).
3. **Three Contrasting Evolutionary Radiations:**
   - **`CYP93C` (`GeCYP93C2`):** Deep, sharp subfamily conservation across `27` legume species (`36` clusters `>70%` and `36` `>60%`, then jumping to `67` `>50%`).
   - **`CYP71F53` (`TaCYP71F53`):** Narrow Triticeae ortholog core (`8` clusters `>70%` across `4` species) embedded in a dense Pooideae `60–70%` paralog cloud (`101` clusters `>60%` across `16` grass species).
   - **`CYP736D` (`BcIFS`):** Extreme isolation (`0` hits `>60%` across `13,028` uncapped ColabFold UniRef + BFD/MGnify30/MetaEuk30/SMAG30 hits; only `2` clusters `>60%` in live `clustered_nr`, restricted to *Iris domestica* and *Iris pallida*, bridged to Asparagaceae via *Asparagus* at `52.1–54.6%` `BLOSUM62`).

---

## Glossary

- **`BFD / MGnify30 / MetaEuk30 / SMAG30`:** ColabFold environmental protein databases (`mode=env`) spanning prokaryotic and eukaryotic metagenomes/metatranscriptomes.
- **`clustered_nr` (`nr_cluster_seq`):** NCBI non-redundant protein database clustered at `90%` sequence identity and `90%` length coverage via MMseqs2, enabling rapid broad taxonomic searches.
- **`qcov`:** Query alignment coverage percentage relative to full query sequence length.
- **Stepping-stone homolog (`H`-tier):** Sequence intermediate sharing a subset of derived landmarks (`6/12`, including pre-heme `Ser`) in a sister family within the same plant order (Asparagales), without implied IFS catalytic activity.

---

## Reproduction

All scripts carry PEP 723 inline dependencies (`uv run`):

```bash
uv run ORTH-3WAY/scripts/run_colabfold_env_3way.py --base-dir . --out-dir ORTH-3WAY/results
uv run ORTH-3WAY/scripts/run_clustered_nr_3way.py --base-dir . --out-dir ORTH-3WAY/results --email <your-email>
uv run ORTH-3WAY/scripts/verify_asparagales_landmarks.py --base-dir . --out-dir ORTH-3WAY/results
```
