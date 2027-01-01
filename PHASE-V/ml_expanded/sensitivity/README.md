# PHASE-V `evolution-run.md` Trimming, Model-Selection & Clustering Sensitivity Audit (`H`)

## Plain Summary

Across **7 independent sensitivity regimes** spanning catalytic-core trimming (`BcIFS` residues `35–510`, `≤ 50%` gaps), free ModelFinder substitution-model selection (`-m MFP`, selecting **`Q.PLANT+I+R6`** by BIC), strict column-gap filtering (`≤ 30%` gaps), and `MMseqs2` sequence-identity clustering (`90%`, `70%`, `50%`, `40%` ID with focal anchors retained, reducing `261 → 25` taxa), the two-step evolutionary reconstruction holds consistently (`evidence_tier = H`; never catalytic proof):

- **Ancestral `S456` at `Asparagales_CYP736_MRCA` (`7/7` regimes):** Clade support stays **`100 / 100`** (`SH-aLRT / UFBoot`) across all 7 runs, with **`S456 PP = 0.9899–0.9912`** across trimming and free ModelFinder schemes and **`0.9335–0.9885`** even after aggressive clustering down to `25` taxa (`40%` ID).
- **Ancestral `S456` at `Iris_CYP736D_MRCA` (`7/7` regimes):** **`S456 PP = 0.9959–0.9969`** across trimming and `90%/70%` clustering (`0.9893–0.9909` at `50%/40%` ID). Honest topological nuance: `Iris_CYP736D_MRCA` UFBoot stays `95–99%` across full, trimmed, and `90%`-clustered panels, dropping to `71–73%` under aggressive `≤ 70%` thinning (while `SH-aLRT` spans `20.0–54.0%` along the short stem branch).
- **Derived subgenus *Limniris* `Y456` (`7/7` regimes):** **`Y456 PP = 0.9999–1.0000`** with `99.6–100%` support across every regime.

## Seven-Regime Sensitivity Summary (`IQ-TREE 3.1.4`, `MAFFT v7.526`, `MMseqs2 16.747c6`)

| Regime | Taxa | Cols | Model (BIC) | `Asparagales_CYP736_MRCA` (`SH-aLRT/UFB`, `456`) | `Iris_CYP736D_MRCA` (`SH-aLRT/UFB`, `456`) | `Iris_Limniris_Y456_MRCA` (`SH-aLRT/UFB`, `456`) |
|---|---:|---:|---|---|---|---|
| `trim_catcore` | `261` | `479` | `Q.PLANT+I+R7` | `100/100` · `S` (`PP = 0.9912`) | `50.8/97` · `S` (`PP = 0.9961`) | `99.9/100` · `Y` (`PP = 1.0000`) |
| `trim_catcore_mfp` | `261` | `479` | `Q.PLANT+I+R6` | `100/100` · `S` (`PP = 0.9909`) | `54/99` · `S` (`PP = 0.9959`) | `99.9/100` · `Y` (`PP = 1.0000`) |
| `trim_gap30` | `261` | `486` | `Q.PLANT+I+R7` | `100/100` · `S` (`PP = 0.9899`) | `51.3/98` · `S` (`PP = 0.9960`) | `99.9/100` · `Y` (`PP = 1.0000`) |
| `clust_90` | `169` | `861` | `Q.PLANT+I+R7` | `100/100` · `S` (`PP = 0.9885`) | `40.9/95` · `S` (`PP = 0.9969`) | `100/100` · `Y` (`PP = 1.0000`) |
| `clust_70` | `97` | `809` | `Q.PLANT+I+R7` | `100/100` · `S` (`PP = 0.9875`) | `20/73` · `S` (`PP = 0.9961`) | `99.6/100` · `Y` (`PP = 1.0000`) |
| `clust_50` | `34` | `741` | `Q.PLANT+I+R7` | `100/100` · `S` (`PP = 0.9524`) | `34.6/71` · `S` (`PP = 0.9909`) | `99.8/100` · `Y` (`PP = 0.9999`) |
| `clust_40` | `25` | `698` | `Q.PLANT+I+R7` | `100/100` · `S` (`PP = 0.9335`) | `49.1/73` · `S` (`PP = 0.9893`) | `99.9/100` · `Y` (`PP = 0.9999`) |

## Provenance

- **Combined FASTA SHA-256 (`expanded_combined.fasta`):** `039706645dd05726ef4c2ffd6ecd1bc346d39ac18d59c989addbdd8dc10e2b26`
- **Full Alignment SHA-256 (`expanded_full.aln.fasta`):** `ff9634a8d3d3d15498e3f271f65f4140f02ae0d6b4548a75bd197844e5979889`
- **Site-456 coordinate anchor:** Exact 1-based column of `S` immediately preceding `FGSGRRICIG` in `WYV92565.1` inside each alignment (recorded per regime in [`s456_asr_sensitivity.json`](s456_asr_sensitivity.json)).
- **Machine-readable summaries:** [`sensitivity_summary.json`](sensitivity_summary.json) and [`s456_asr_sensitivity.json`](s456_asr_sensitivity.json). Raw `.state`, `.ckp.gz`, and intermediate alignment archives remain outside Git.
