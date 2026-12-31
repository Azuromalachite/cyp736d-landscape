# Phase V Expanded 261-Taxon Panel: Provenance, Symmetric QC & Taxonomic Sampling Audit

**Bottom line.** All `261` unique protein sequences in [`expanded_combined.fasta`](expanded_combined.fasta) reconcile directly against committed repository sources (`219` neighborhood representatives + `42` curated/genome-pilot additions; `0` unresolved): `252` match exact full 64-character SHA-256 digests, `8` match exact 12-character source `sha256_12` digests, and `1` (*Iris germanica* `TSA_GIQU01019354.1`) carries a documented 35-residue N-terminal offset (`552 aa` in the ML panel vs. `517 aa` in the trimmed TSA manifest) whose `[35:]` suffix matches the manifest digest verbatim. Applying `<450 aa` length QC symmetrically across all `261` sequences flags `0/219` neighborhood sequences and `4/42` additions (`XP_020270790.1`, `TSA_GKZS01012360.1`, and both *Tigridia tuitensis* WGS fragments). Taxonomic diversity analysis quantifies pronounced paralog concentration in the `CYP736`-heavy neighborhood (`44` genera, effective genus count `14.14`, top-6 share `52.05%`) and expanded panel (`60` genera, effective genus count `18.41`, top-6 share `45.59%`).

Machine-readable outputs: [`expanded_panel_provenance.tsv`](expanded_panel_provenance.tsv) and [`expanded_panel_provenance_summary.json`](expanded_panel_provenance_summary.json), generated deterministically offline by [`../audit_expanded_panel_provenance.py`](../audit_expanded_panel_provenance.py) using [`../../src/cyp_landscape/provenance.py`](../../src/cyp_landscape/provenance.py).

## 1. Source Reconciliation (`261 = 219 + 42`)

| Cohort | Sequences | Committed Source | Verification Mode | Exact Matches | Disputed |
| --- | ---: | --- | --- | ---: | ---: |
| `neighborhood` | 219 | [`../cyp736_neighborhood.fasta`](../cyp736_neighborhood.fasta) + [`../neighborhood_manifest.tsv`](../neighborhood_manifest.tsv) | `exact_sha256` | 219 | 0 |
| `reference` | 22 | [`../reference_retrieval_manifest.json`](../reference_retrieval_manifest.json) + [`../reference-targets.tsv`](../reference-targets.tsv) | `exact_sha256` | 22 | 0 |
| `orth_3way_asparagus` | 2 | [`../../ORTH-3WAY/results/asparagales_cyp736d_landmarks.tsv`](../../ORTH-3WAY/results/asparagales_cyp736d_landmarks.tsv) | `exact_sha256_12` | 2 | 0 |
| `iris_tsa` | 7 | [`../../MIN-R02/genome_pilot/iris_tsa_cyp736_candidates_msa.tsv`](../../MIN-R02/genome_pilot/iris_tsa_cyp736_candidates_msa.tsv) | `exact_sha256_12` (6) / `suffix_offset_35_sha256_12_match` (1) | 6 | 1 |
| `wave2_iridaceae_wgs` | 11 | [`../../MIN-R02/genome_pilot/wave2_iridaceae_wgs/iridaceae_wgs_cyp736_candidates.faa`](../../MIN-R02/genome_pilot/wave2_iridaceae_wgs/iridaceae_wgs_cyp736_candidates.faa) + [`.tsv`](../../MIN-R02/genome_pilot/wave2_iridaceae_wgs/iridaceae_wgs_cyp736_candidates.tsv) | `exact_sha256` | 11 | 0 |
| **Total** | **261** | **9 committed input files** | **252 full + 8 prefix + 1 offset-35 suffix** | **260** | **1** |

- All `261` sequences are unique (`261` distinct full SHA-256 digests) and contain only standard 20 amino-acid characters.
- Three neighborhood anchors (`WYV92565.1`, `Q9SXS3`, `A0A072UMR6`) also appear in [`../reference_retrieval_manifest.json`](../reference_retrieval_manifest.json) and match both sources at full SHA-256 (`A1IGU8` is omitted as an exact SHA-256 duplicate of `A0A0N7KM29`, yielding `26 - 3 - 1 = 22` added references).

## 2. Symmetric QC Flags Across All 261 Sequences

Every QC rule is evaluated symmetrically across the full `261`-taxon panel (never restricted only to newly added sequences):

| QC Flag | Total (`n = 261`) | Neighborhood (`n = 219`) | Additions (`n = 42`) | Flagged Sequence IDs |
| --- | ---: | ---: | ---: | --- |
| `len_lt_450` | 4 | 0 (min `455 aa`) | 4 (min `206 aa`) | `XP_020270790.1` (`428 aa`), `TSA_GKZS01012360.1` (`398 aa`), `WGS_GCA_056904815.1_09_Tigridia_tuitensis` (`209 aa`), `WGS_GCA_056904815.1_17_Tigridia_tuitensis` (`206 aa`) |
| `tsa_partial` | 1 | 0 | 1 | `TSA_GKZS01012360.1` (`partial_flag = 1`, `starts_M = 0`) |
| `frameshift_source` | 1 | 0 | 1 | `WGS_GCA_036927545.1_03_Iris_macrosiphon` (`miniprot` `frameshifts = 1`) |
| `internal_stop_source` | 1 | 0 | 1 | `WGS_GCA_036927545.1_12_Iris_macrosiphon` (`miniprot` `stops = 1`) |
| `processing_offset_35_dispute` | 1 | 0 | 1 | `TSA_GIQU01019354.1` (`552 aa` vs. `517 aa` manifest; offset `+35 aa`) |
| `taxonomy_synonym_pisum_lathyrus` | 1 | 0 | 1 | `AAG44132.1` (*Lathyrus oleraceus* = *Pisum sativum*) |

- **Rows with any sequence-QC or processing-dispute flag:** `7/261` (`TSA_GKZS01012360.1` carries both `len_lt_450` and `tsa_partial`), leaving **`254` clean sequence-QC rows**.
- **Rows with any flag (including taxonomy synonym):** `8/261`, leaving **`253` zero-flag rows**.

## 3. `TSA_GIQU01019354.1` Processing-Offset Dispute (`552 aa` vs. `517 aa`)

`TSA_GIQU01019354.1` (*Iris germanica* Step-1 `SLF` paralog) is **not** conflated with an exact manifest match:

- **In `expanded_combined.fasta`:** `552 aa`, `sha256_12 = c06768e8449d` (the longest sequence in the entire 261-taxon panel; all other `260` sequences span `206–539 aa`).
- **In `iris_tsa_cyp736_candidates_msa.tsv`:** `517 aa`, `seq_sha256_12 = f5e6ef1b89af`, `raw_orf_sha256_12 = 74e7753c0238`.
- **Verified exact correspondence:** Dropping the leading `35` residues (`MYVPIYCVSIRVIIHSFLLSSSPSVRPSIRSNRSI`) yields a `517 aa` suffix starting at the downstream initiator methionine `MSSEFVIVLI...` whose SHA-256 prefix is `f5e6ef1b89af` — an exact 12-character digest match to `seq_sha256_12` in the TSA pilot manifest. The panel sequence retained an upstream in-frame methionine (`+35 aa` N-terminal leader) prior to the semiglobal N-terminal Met-trimming step recorded in the TSA table.

## 4. `AAG44132.1` Taxonomy Synonym & Sensitivity (`60` vs. `59` Genera)

- **Synonym record (`AAG44132.1`, `CYP92A6`):** [`../reference-targets.tsv`](../reference-targets.tsv) lists `expected_organism = Pisum sativum|Lathyrus oleraceus`, and [`../reference_retrieval_manifest.json`](../reference_retrieval_manifest.json) records the live NCBI header `>AAG44132.1 cytochrome P450 [Lathyrus oleraceus]` (`matched_organism_term = Lathyrus oleraceus`).
- **Sensitivity across the 261-taxon panel:** Neither `Pisum` nor any second `Lathyrus` sequence appears elsewhere in the `261`-taxon panel (`other_pisum_rows = 0`, `other_lathyrus_rows = 0`). Consequently:
  - **Raw `261`-taxon panel** (*Lathyrus oleraceus*): **`60` genera** (`88` organism strings).
  - **Synonym-relabeled `261`-taxon panel** (*Lathyrus oleraceus* -> *Pisum sativum*): **`60` genera** (`88` organism strings; identical `HHI`, `inverse_simpson`, and rarefaction curves because the singleton label renames 1-to-1 without colliding with another genus).
  - **Excluding the synonym-flagged row (`n = 260`):** **`59` genera**.
  - **Symmetric length gate (`len >= 450`, `n = 257`) or clean sequence-QC slice (`n = 254`):** **`59` genera** — dropping both short *Tigridia tuitensis* WGS fragments (`209 aa`, `206 aa`) is the sole genus loss (`Tigridia`).
  - **Zero-flag slice (`n = 253`):** **`58` genera** (drops `Tigridia` and `Lathyrus`).

## 5. Taxonomic Concentration & Exact Hypergeometric Rarefaction

Because `cyp736_neighborhood.fasta` derives from a `250`-entry capped UniProt `CYP736` query (`MIN-R01`), paralog-rich genera dominate sequence counts. Exact without-replacement rarefaction (`exact_rarefaction`, Heck–van Belle–Simberloff expectation and variance) quantifies this skew across cohorts:

| Cohort Slice (Genus Level) | `n` | Distinct Genera | HHI | Inverse Simpson (`1/HHI`) | Top-6 Share | Tied at 6th | `E[S_25] ± SD` | `E[S_50] ± SD` | `E[S_100] ± SD` | `E[S_150] ± SD` | `E[S_200] ± SD` |
| --- | ---: | ---: | ---: | ---: | ---: | --- | --- | --- | --- | --- | --- |
| Neighborhood (`219`) | 219 | 44 | 0.070703 | 14.14 | 52.05% (`114/219`) | `Momordica`, `Prunus` (`9` each) | 15.12 ± 1.93 | 23.15 ± 2.30 | 32.75 ± 2.27 | 38.62 ± 1.87 | 42.73 ± 1.04 |
| Expanded (`261`, raw & *Pisum*-relabeled) | 261 | 60 | 0.054330 | 18.41 | 45.59% (`119/261`) | none | 16.54 ± 1.98 | 26.13 ± 2.53 | 38.58 ± 2.78 | 47.07 ± 2.60 | 53.58 ± 2.10 |
| Non-disputed (`260`) | 260 | 60 | 0.054349 | 18.40 | 45.38% (`118/260`) | none | 16.56 ± 1.98 | 26.18 ± 2.53 | 38.66 ± 2.78 | 47.16 ± 2.59 | 53.67 ± 2.09 |
| Clean sequence QC (`254`) | 254 | 59 | 0.055769 | 17.93 | 45.28% (`115/254`) | none | 16.47 ± 1.97 | 25.99 ± 2.51 | 38.25 ± 2.75 | 46.59 ± 2.56 | 53.09 ± 2.03 |

- **Largest six genera in `neighborhood` (`219`):** `Trifolium` (`41`, `18.72%`), `Gossypium` (`27`, `12.33%`), `Cucurbita` (`13`, `5.94%`), `Nicotiana` (`13`, `5.94%`), `Picea` (`11`, `5.02%`), and `Momordica` (`9`, `4.11%`, ahead of tied `Prunus` `9` by deterministic alphabetical tie-breaking).
- **Largest six genera in `expanded` (`261`):** `Trifolium` (`41`, `15.71%`), `Gossypium` (`27`, `10.34%`), `Iris` (`14`, `5.36%`), `Cucurbita` (`13`, `4.98%`), `Nicotiana` (`13`, `4.98%`), and `Picea` (`11`, `4.21%`).
- **Implication for downstream analyses:** Effective genus diversity is less than one-third of nominal genus richness (`18.41 / 60 = 30.7%`), and rarefaction has not plateaued by `n = 200` (`53.58 ± 2.10` of `60`). Treat `expanded_combined.fasta` as a targeted `CYP736`-plus-Asparagales phylogenetic panel (`H` tier), not an unbiased angiosperm-wide `CYP71`-clan sample.

## 6. Offline Reproduction

```bash
python3 PHASE-V/audit_expanded_panel_provenance.py
```
