# README claim audit

Adversarial pass over every quantitative claim the top-level `README.md` makes.
The first pass (C1–C14, F1–F13) was run against the README it replaced and
revised once after the audit itself was reviewed. A second pass (C15–C29,
F14–F21) covers the numbers in the rewritten README that the first pass never
gave a row. A third pass (C30–C33, F22–F25) covers the `ORTH-3WAY` three-way
homology audit added in PR #17. Labels: `[V]` verified verbatim in the artifact, `[M]` measured
independently here, `[L]` checked against a live external source, `[I]` inferred
from verified facts, `[U]` not verifiable.

Every `[M]` figure below is recomputed by
[`readme_claim_audit_checks.py`](readme_claim_audit_checks.py), which exits
non-zero if any differs from the value quoted here:

```bash
python docs/readme_claim_audit_checks.py
```

It reads `STR-R02/str_r02_heme_atlas.csv` and the other committed tables, and
re-implements the repository's `dedup_by_uniprot` rule and both rank tests
rather than importing them. Counts over the whole repository (F8) are dated:
when later work adds data files the script prints a `note` with the current
count instead of failing. Figures marked `[V]` are read from the repository's
own reports and were not recomputed.

For the checks mapped in `README_CLAIMS` (`132` of `188` checks across `154`
excerpts at `675cf2df`), the script also checks `README.md`: it exits non-zero
if the README's number differs from the derived value at its printed precision
(rejecting truncated integers for non-integer floats) or if the matching excerpt
is missing or ambiguous. Numbers outside `README_CLAIMS` are not checked. The
script prints a non-failing note counting unchecked numeric tokens across the
whole README (including version numbers, residue IDs, and repeated mentions):
`137 of 295` at `675cf2df` (`2026-12-10`), among them every `[V]` figure and
the `8E83` values themselves (`41.6°`, `3.56 Å`, `2.561 Å`).

---

## Corrections to the first version of this audit

The first version contained errors of its own. They are listed here rather
than silently replaced, because three of them reached the README.

| First version said | Correct | Where |
|---|---|---|
| F4: `\|no SO4\| = 137`, union `145` | **`136`**, union **`144`**. The empty accession string had been counted as an enzyme. The README's `136` was right; there was never a 136/137 discrepancy. The 7 shared enzymes stand. | F4 |
| F2: truncating by E-value "can and did drop higher-identity sequences" | **Withdrawn.** Not established, and unlikely for the two *I. pallida* proteins: a full-length `92%` hit outranks everything in the export by E-value. F2 is MEDIUM, not HIGH. | F1, F2 |
| C4: INADMISSIBLE; "No claim is UNRESOLVED" | C4 is **NARROWER CLAIM REQUIRED**; *why* the first search missed the congeners is **UNRESOLVED**. | F1, §4 |
| C8 permitted reading: "nothing held out scores positive"; verdict: "2 true positives" | The two contradicted each other. **Two** held-out sequences have a positive margin. They are sequence-assigned candidates, `H`-tier, not verified positives. | C8 |
| F8: tier is a column in "7 of 79 data files, under three names" | **5 of 79, under two names.** The first count matched column headers containing a keyword, not columns holding tier values. | F8 |
| C11 permitted reading: the AF3 panel's divergence from `8E83` "is not circular" | Too strong. Zero `8E83` templates excludes copying `8E83`. The panel is still guided by canonical templates. | F11 |
| F5: under a first-chain rule "`p99` tilt `18.6° → 16.8°`" | **Withdrawn.** Not reproduced under any of five representative rules; `p99` tilt ranges `17.1°–18.6°`. The `p95 Fe–Sγ` shift (`2.511 → 2.525 Å`) does reproduce. Found in the second pass, when the hand measurement was scripted. | F5 |
| C3: SUPPORTED, "`SO4` alone does not explain `8E83`" | The test had only been run on `Fe–Sγ`, the one measurement on which `8E83` is ordinary, and a non-significant test is not equivalence. Now measured on tilt and Fe shift and stated as a bound. | F10 |

---

## 1. Claim contract

One row per claim the README makes to a reader. The "prohibited reading" column
is the conclusion a reader reaches that the evidence does not support; it is the
column that decides the verdict.

| # | Claim as written | Evidence | Transformation | Permitted reading | Prohibited reading |
|---|---|---|---|---|---|
| C1 | `8E83` is shifted `3.56 Å` and tilted `41.6°`, unmatched across the atlas | `str_r02_heme_atlas.csv`, 511 chains / 279 entries | 16-residue `Cys-2..Cys+13` core onto `5YLW` chain A; background = 159 best-resolution chains, one per UniProt, `8E83` excluded | `8E83` is a geometric outlier against this background under this frame | that the tilt is evidence of catalytic specialization; that any RMSD elsewhere in the repo is on this scale |
| C2 | Background `Fe–Sγ`: median `2.342 Å`, `p95 = 2.511 Å` | same | same dedup rule | where `8E83`'s `2.561 / 2.622 Å` sits in the distribution | that the percentiles are over all 511 chains |
| C3 | Proximal `SO4` does not systematically stretch `Fe–Sγ` | 11 enzymes observed both with and without proximal `SO4`; 15 vs 136 enzymes unpaired | within-enzyme paired differences; Mann–Whitney U | in those 11 enzymes, proximal `SO4` moved `Fe–Sγ`, tilt and Fe position by far less than `8E83` differs from the background | that `SO4` has no effect; that `p = 0.894` shows equivalence; that `SO4` is excluded as a contributor in `8E83` itself; that the unpaired groups are independent |
| C4 | Highest-identity hit to `BcIFS` is `49.7%` | ColabFold MMseqs2 UniRef100, `6,947` raw hits, database build date not exposed | **top 300 by E-value only**, `hitlist_saturated = True` | the best identity *returned by that search* | that `BcIFS` has no closer relative; that the export cap is why closer relatives were missed |
| C5 | `43–50%` gap matches the family/subfamily boundary | C4 plus Nelson & Werck-Reichhart 2011 | — | that the hits returned by that search fall outside the subfamily band | that `CYP736D` is an isolated subfamily |
| C6 | `2` *I. pallida* `CYP736D` homologs at `92.61% / 92.23%` | `cyp71f_r05_iridaceae_cyp736d_landmarks.tsv` | live UniProtKB/NCBI, 2026 | two close congeneric homologs exist, `H`-tier | that they are characterized isoflavone synthases |
| C7 | `29/29 = 100.0%` multi-seed LOOCV across `6` profiles | `orth_r03_hmm_loocv.tsv` | leave-one-seed-out | the four multi-seed profiles separate their own seeds | that the `CYP736D` profile was cross-validated |
| C8 | `0 / 2,267` held-out false positives | `orth_r03_hmm_benchmark_scores.tsv` | `D_minus_nonD_bits > 0` | 2 of 2,269 held-out sequences have a positive margin, both *I. pallida* and both sequence-assigned candidates; none of the other 2,267 does | that the two are verified true positives; that `0 / 2,267` calibrates a threshold for an open-world search |
| C9 | `0/204` true rice `L–V–T` triads | `rice_cypome_anchor_screen.tsv`, `rice-lvt-audit.tsv`; 204 of 385 rice `PF00067` sequences retained as full-length (`450–600 aa`) with a heme motif | regex screen, then MSA K-helix verification | the triad is absent from the 204 retained sequences | that the 181 excluded sequences were screened; that the motif is functionally diagnostic |
| C10 | `26/26` verified reference targets | `PHASE-V/reference-targets.tsv` | live UniProt/NCBI | 26 targets resolved | that the whole panel resolved |
| C11 | All `11` AF3 jobs retrieved `5YLW`/`6VBY`/`6B82`, zero retrieved `8E83` | `STR-R03/template_manifest.tsv` | — | no model was shown `8E83`; the panel's canonical geometry is template-guided | that AF3 independently reproduces the canonical geometry; that the models are independent of canonical templates or of training exposure |
| C12 | `IgCYP736D1` `Km = 2.5 µM`, `Vmax = 18.7` | Akashi et al. 2026 | literature curation | reported values from one publication | that these were measured here |
| C13 | `8E83`'s heme and Cys-loop are well resolved (`RSCC 0.975 / 0.972`) | wwPDB validation report | — | the deposited model fits the density where the argument needs it | that the conformation is not induced by crystallization |
| C15 | The seven longest `Fe–Sγ` chains (`2.707–2.956 Å`) lack a `_struct_conn FE–SG` link; `8E83` has one | `str_r02_heme_atlas.csv`, column `fe_sg_struct_conn` | sort all 511 chains by `Fe–Sγ` | the longest bonds in the atlas are unannotated ones; `8E83`'s is annotated in both chains | that an annotated link means the bond is chemically normal |
| C16 | `8E83` is about twice the background maximum on tilt and `2.8×` on Fe shift | same | chain A value over the 159-enzyme maximum | `2.04×` and `2.83×` under the best-resolution rule | that the ratio is independent of the representative rule (F5) |
| C17 | Cys449, the Cys-loop and the proximal sulfate are well resolved; `11.16%` RSRZ outliers; 12 unmodeled meander residues | `wwpdb_density_audit_8e83_vs_5ylw.json`, `cyp93c20_8e83_crosswalk.tsv` | — | chain A values as quoted; chain B is weaker at the loop and much weaker at the sulfate | that both chains support the proximal sulfate equally |
| C18 | Pre-heme `Ser456` is rare: `232 / 236` motif-matching `CYP736` entries carry `Pro` | `cyp736_boundary_audit.json`, `MIN-R01/uniprot_cyp736_250.json` | first 250 results of a UniProt text query requested with `size=250`; 236 match the heme motif | rare within that capped sample | that the sample is every `CYP736` entry; that the serine is rare among `CYP736D` proteins |
| C19 | The *I. pallida* proteins conserve "the exact `T314`/`L375`/`I379` coordinates" | `cyp71f_r05_iridaceae_cyp736d_landmarks.tsv`; Akashi et al. 2026 Fig 2a via `MECH/README.md` | 12-landmark alignment crosswalk | those are *I. pallida* residue numbers, equal to `BcIFS` `T330`/`L391`/`I395` | that `BcIFS` has a Thr at 314 |
| C20 | A 37-residue deletion removes `EXXR` and `SRS5`; RefSeq restores `L–R–T`; `8/204` accessions at `7` loci | `rice-lvt-audit.tsv`, `rice-audit.md` | MSA at the K-helix `EXXR` | as stated; the RefSeq record is flagged low quality | that the RefSeq sequence is a verified protein |
| C21 | All 11 AF3 jobs (55 models) diverge from `8E83` by `35.19°–45.73°` | `af3_heme_panel_metrics.csv` | median of 5 models per job, atlas core | the range of per-job medians | that it is the range over the 55 models |
| C22 | `MtCYP93C20` is `99.80%` identical to `8E83` across the catalytic core | `cyp93c20_8e83_crosswalk.tsv` | residues `35–522`, tags excluded | 487 of 488, one substitution (`D265E`) | that the deposited construct is `99.80%` identical overall |
| C23 | Boltz-2.1 elongates `Fe–Sγ` in `7 of 7` models (`3.006–3.059 Å`), about `0.7 Å` above AF3 and the PDB median | `boltz21_rice_fu04_summary.json`, `boltz21_8panel_summary.json` | — | every Boltz-2.1 model in either panel | that 7 is all of them; that the offset is the same against both references |
| C24 | AF3 and AlphaFold DB disagree by `12.5–25.0%` on `Distal_10A` composition | `next_e_pilot_summary.json` | `3Di` state identity over 16 distal positions, two sequences | 2 and 4 of 16 positions differ in `3Di` state | that amino-acid composition differs; that the method is the only difference (one model has heme, the other does not) |
| C25 | Trees are NJ with 100 bootstraps; deep splits at `17–58%`; 14 Kimura-saturated pairs | `rice_cyp84_placement_clades.tsv`, `PHASE-V/README.md` | — | as stated | that the placement is resolved at depth |
| C26 | `STR-R02`'s `3.56 Å` and `LANDSCAPE/D`'s `11.30 Å` are not on the same scale | `str_r02_heme_atlas.csv`, `LANDSCAPE/D/README.md` | — | they cannot be compared | that only the frame differs: one is an Fe shift, the other a Cys-loop RMSD |
| C27 | Aligned-column and aligned-residue identity differ by 3–5 points | `LANDSCAPE/B2/*_features_executed.tsv` | 17 pairs reporting both | the two differ by `2.6–5.8` points | — |
| C28 | 3 of 282 selected entries were skipped; entries are `≤ 2.8 Å`; `8E83` is `2.00 Å` | `selected_entries.json`, `skipped_entries.json`, atlas | — | as stated | — |
| C29 | Directory map counts: 55 AF3 models, 8 Boltz complexes, 27-entry plant screen, 6 HMMs, 10 bundles / 60 tasks, one test suite | the files named | row and file counts | as stated | — |
| C14 | `2,561` unique full-length CYPs screened in 7 taxon sets | `cyp71f_r05_taxon_completeness.tsv`, `orth_r03_hmm_benchmark_scores.tsv` | per-set deduplication, then summed | 2,561 is the sum of seven per-set unique counts | that 2,561 distinct sequences were screened |
| C30 | ColabFold `mode=env` full A3M counts across the three `E2` anchors (`BcIFS` 0/1 UniRef, 0/0 BFD/Env; `TaCYP71F53` 73/104, 11/18; `GeCYP93C2` 23/41, 2/4 at `>60%`/`>50%`, `qcov ≥ 80%`) | `three_way_colabfold_env_curves.tsv`, `three_way_colabfold_env_summary.json` | full parsing of `uniref.a3m` and `bfd.mgnify30.metaeuk30.smag30.a3m`, reported separately | per-archive counts without `MIN-R02`'s 300-hit export cap | that UniRef + BFD/Env sums (`84`, `25`, `13,028`) are deduplicated unique hits; that BFD/Env is purely metagenomic; that the server itself is uncapped |
| C31 | NCBI `clustered_nr` (`nr_cluster_seq`, top-500 90%-clusters, `qcov ≥ 80%`): `BcIFS` 2/2/3 (`2` spp.), `TaCYP71F53` 8/101/177 (`15` spp., `16` organism strings; `3` spp. / `4` strings `>70%`), `GeCYP93C2` 36/36/67 (`27` spp.) | `clustered_nr_hits_{BcIFS,TaCYP71F53,GeCYP93C2}.tsv`, `three_way_clustered_nr_curves.tsv` | raw 500-hit QBLAST tables filtered by identity and `qcov ≥ 80%`, binomial species deduplicated | representative-cluster counts and species spans with self-hits and 500-cluster bit-score floors stated | that `BcIFS` has 2 non-self clusters `>60%`; that `>50%` counts are unaffected by the 500-cluster cap; that `H. vulgare` + `subsp. vulgare` are 2 species; that *Astragalus* passes `qcov ≥ 80%` |
| C32 | `KAJ6793393.1` is identical to `KAJ6813203.1` / `A0AAX6DNM9` (`sha256_12 = e50d8d3d7739`, `92.61%`, `12/12` landmarks) | `asparagales_cyp736d_landmarks.tsv` | SHA-256 and Biopython global `BLOSUM62` (`−10/−0.5`) aligned-residue identity | 2 distinct public *I. pallida* `CYP736D` protein sequences across 3 GenBank records | that `92.61%` is gapped-column identity or matches `MIN-R02`'s `−11/−1` policy |
| C33 | *Asparagus officinalis* `ONK66679.1` (`== A0A5P1EPE4`, `471 aa`, `54.55%`) and `XP_020270790.1` (`428 aa`, `52.10%`) share pre-heme `Ser` (`S368`/`S361`, `6/12` `BcIFS` landmarks) while lacking `SRS2`/`SRS5` | `asparagales_cyp736d_landmarks.tsv`, `clustered_nr_hits_BcIFS_WYV92565.tsv` | Biopython global `BLOSUM62` (`−10/−0.5`) aligned-residue identity over 440 / 428 pairs | two Asparagaceae (order Asparagales) sequences share pre-heme `Ser` plus 5 generic P450 residues (`GeCYP93C2` shares `7/12`) | that Asparagaceae is sister family to Iridaceae; that `6/12` are derived `BcIFS` landmarks; that ancestry vs. convergence is resolved |

---

## 2. Findings

### F1 — A claim the README itself supersedes, four sections later · **HIGH**

`[V]` §3 states the highest-identity relative of `BcIFS` is `49.7%`, and builds the
family/subfamily boundary argument on it. `[V]` §6 reports two *Iris pallida*
proteins at `92.61%` and `92.23%` identity, conserving `12/12 BcIFS` landmarks.
`[M]` Both figures are correct in their own files
(`orth_r01_r02_uniref100_summary.json`: `max_pct_identity = 49.7`;
`cyp71f_r05_iridaceae_cyp736d_landmarks.tsv`: `92.61`, `92.23`).

Neither sentence mentions the other. A reader who stops at §3 — which is where
the sequence argument is made — leaves believing `CYP736D` has no close relative.
`[V]` The reconciliation exists in `CYP71F/README.md`, which calls it "acute
database-date sensitivity", but it never reaches the top-level README.

**Why the first search missed them is not established.** `[L]` Both proteins
(`A0AAX6DNM9`, `A0AAX6DNI0`) were first public in UniProtKB on `2024-11-27`
(UniProt REST, retrieved `2026-12-10`). `[V]` The search summary records
`db_build_date = unexposed_by_colabfold_api`. `[I]` A database built before that
date could not have returned them, which fits the "database-date" reading; it
cannot be confirmed while the build date is unknown.

**Claim status C4: NARROWER CLAIM REQUIRED** — `49.7%` is the best identity that
search returned. **C5: NARROWER CLAIM REQUIRED** — the gap characterises those
hits, not the subfamily. **Mechanism: UNRESOLVED.**

*Correction:* state both numbers in one sentence, in the order they were found,
say which search produced each, and do not name a cause.
*Validation:* establish the build date of the database that was searched, or
test directly whether `A0AAX6DNM9` is a member of it. If it is a member and was
not returned, the export is at fault; if it is not, the database is.

### F2 — The `49.7%` comes from a capped export · **MEDIUM**

`[V]` `orth_r01_r02_uniref100_summary.json` records `exported_hit_cap = 300`,
`hitlist_saturated = True`, `raw_uniref100_total_if_known = 6947`, and its own
caveat string: *"Counts at lower identity thresholds are lower bounds due to
E-value rank truncation."* `[V]` The README reports `49.7%` with no qualifier.
`[M]` `4.3%` of the hit list was examined (300 of 6,947).

The cap makes every count below the top of the list a lower bound, as the JSON
says. It does **not** explain the missing congeners. `[V]` The export is ranked
by E-value and its first hit is `42.8%` identical at `5.79e-146`. `[I]` A
full-length hit at `92%` identity would rank above it, so a top-300 cap would
have kept it. The first version of this audit claimed the opposite; see
Corrections.

*Correction:* every use of `49.7%` carries the search it came from and the cap;
threshold counts are stated as lower bounds.
*Validation:* as F1.

### F3 — The cross-validation never tests the profile that makes the discovery · **HIGH**

`[M]` `orth_r03_hmm_loocv.tsv` has 29 rows, all `correct_loocv = 1`, drawn from
four groups: `CYP71F53_clade` (8), `CYP71_clan_decoy` (8), `CYP736_nonD_control`
(9), `CYP93C` (4). `[M]` `CYP736D_singleton` appears **zero** times in the LOOCV,
and `[M]` `orth_r03_hmm_seed_manifest.tsv` gives it exactly **one** seed, so it
cannot be cross-validated. `[M]` `CYP736_family` (10 seeds) is also absent from
the LOOCV.

`[I]` The discovery criterion is `D_minus_nonD_bits`, the singleton profile's
score minus the non-D control's. One of its two terms comes from the profile the
`100%` figure does not cover.

`[M]` The smallest LOOCV margin is `184.5` bits and the largest `725.5`. A task
with a minimum margin of 184 bits is trivially separable; `29/29` measures that
the groups are far apart, not that the criterion is calibrated.

**Claim status C7: NARROWER CLAIM REQUIRED** — "29 held-out seeds across the four
multi-seed profiles; the single-seed `CYP736D` profile is not cross-validated."

`[M]` The held-out screen (C8) is the only evidence for the `CYP736D` profile,
and it is thin in the same way: of 2,269 held-out sequences, 2 have a positive
margin (`+522.9`, `+521.9` bits), 2,255 have a negative one (largest `−17.1`),
and 12 have no margin because one of the two profiles did not hit them. A gap of
539 bits with nothing inside it says the two candidates are easy, not where a
threshold belongs.

**Claim status C8: NARROWER CLAIM REQUIRED** — report the two positive margins as
candidates and the 2,267 as a closed benchmark.

*Correction:* report the LOOCV scope and the margin range together, and say that
the evidence for the `CYP736D` profile is the held-out screen, not the LOOCV.
*Validation:* add a second `CYP736D` seed when one is released, and re-run.

### F4 — The `SO4` groups share enzymes · **MEDIUM**

`[M]` Under the README's own group definitions, the two Mann–Whitney samples
share **7 enzymes**: `|SO4 near Cys-loop| = 15`, `|no SO4| = 136`, union `144`,
not `151`. An enzyme crystallized both with and without proximal `SO4` is the
representative of both groups. `[V]` The README presents them as
"`n = 15` vs `n = 136`".

`[M]` On disjoint groups — 8 enzymes seen only with proximal `SO4`, 129 never
with any — the same test gives `p = 0.485`, against `p = 0.098` as reported
(`0.097` recomputed). The hint of a difference in the reported test does not
survive removing the shared enzymes, though 8 is a small group.

`[V]` The repository already contains the better design — the within-enzyme
paired comparison over the 11 enzymes with both states (median `Δ = −0.008 Å`,
`p = 0.894`). `[M]` An exact signed-rank test written independently gives
`p = 0.898`; the repository's hand-rolled statistics reproduce.

*Correction:* lead with the paired comparison; report the U test as a
non-independent comparison or drop it. See F10 for what the paired comparison
can and cannot carry.

### F5 — The percentile denominator has an unstated rule · **MEDIUM**

`[M]` Every distributional figure in §2 reproduces **exactly** — `p05 = 2.215`,
`p25 = 2.300`, median `2.342`, `p75 = 2.398`, `p95 = 2.511`, `p99 = 2.721`; tilt
median `6.8°`, `p95 = 13.8°`, `p99 = 18.6°`, max `20.4°`; eukaryote max `11.8°` —
under `dedup_by_uniprot`, which keeps **one best-resolution chain per UniProt**,
tie-broken by PDB id then chain (`build_str_r02_atlas.py:431`).

`[V]` The README says only "non-redundant … mapped strictly to the proximal `Cys`
polymer chain". `[M]` Across five defensible representative rules (best
resolution, first chain, last chain, worst resolution, best R-free) `p95`
`Fe–Sγ` ranges `2.511–2.541 Å`, `p99` tilt `17.1°–18.6°` and the maximum tilt
`19.0°–20.4°`. Under the first-chain rule `p95` `Fe–Sγ` is `2.525 Å`. The `p95`
figure is the one `8E83`'s `2.561 Å` is compared against; it stays above `p95`
under all five. `8E83`'s tilt is `2.0×–2.2×` the maximum under any of them.

**Claim status C2: NARROWER CLAIM REQUIRED** — name the representative rule.

### F6 — The background Fe-shift maximum is wrong · **LOW**

`[V]` README: background Fe shift "`p99 = 1.15 Å`, max `1.24 Å`".
`[M]` `p99 = 1.15 Å` ✓. `[M]` The maximum is **`1.256 Å`** (`6UEZ` chain A,
`Q16850`, `1.98 Å`); `1.235 Å` (`6G5O` chain A) is second. The README appears to
quote the runner-up.

`[I]` The conclusion is unaffected: `8E83`'s `3.46–3.56 Å` is about `2.8×` the
true maximum. But it is the one number in that sentence a reader would check.

*Correction:* `1.26 Å`.

### F7 — `26/26` excludes the two that failed · **MEDIUM**

`[M]` `PHASE-V/reference-targets.tsv` has **28** rows; **2** carry status
`manual_pending`. `26/26` is 26 of the 26 that resolved. `[V]` The same README
bullet discloses the two pending targets, so this is arithmetic presentation,
not concealment — but `26/26` reads as a complete panel.

**Claim status C10: NARROWER CLAIM REQUIRED** — "26 of 28".

### F8 — The evidence ladder is declared and barely used · **MEDIUM**

`[V]` The README defines `E1 / E2 / M2 / H` prominently, as the repository's
epistemic spine. `[M]` A column whose values are tier labels exists in **5 of
79** tracked data files (75 TSV, 4 CSV; `main` at `97d8302`, `2026-12-10`),
under two names: `evidence_tier` in
four and `evidence` in `MECH/accession_register.tsv`. `curation_tier`
(`M-T1..3`) and `identification_evidence` (free text) in
`NEXT-I-III/metabolites.tsv` are different vocabularies and are not counted.
Everywhere else the tier lives in prose, where it cannot be filtered or checked.

*Correction:* either make it a required column in the registers or stop
presenting it as a schema.

### F9 — The load-bearing publication is uncitable from the README · **MEDIUM**

`[V]` §6's kinetics (`Km = 2.5 µM`, `Vmax = 18.7 mol/min/mol P450`) are curated
from Akashi et al. 2026. `[V]` `MECH/README.md` gives the full citation with DOI
`10.1093/pcp/pcag151`, names which figures and tables were inspected, and states
that Supplemental Data S1–S6 were **not** inspected. `[V]` The top-level README
gives none of this, and `[V]` all four *Iris* accessions from that work are
unreleased on INSDC (live `ENA 404 / NCBI 400`, `2026-12-09 UTC`).

`[I]` A reader of the README alone cannot reach any underlying evidence for the
whole of Package VII.

*Correction:* carry the DOI and the "curated, not measured here" label into the
README.

### F10 — The sulfate test was run on the one measurement where `8E83` is ordinary · **HIGH**

`[V]` Both sulfate tests in `STR-R02` are on `Fe–Sγ`. `[M]` `8E83`'s `Fe–Sγ`
sits between the background p95 and p99 (F5); what makes it an outlier is the
tilt and the Fe shift (C1), and neither was tested against sulfate. The first
rewrite of the README nonetheless headed the section "Proximal sulfate does not
explain it" — a statement about measurements nobody had compared.

`[M]` The same within-enzyme pairing, applied to all three measurements over
the 11 enzymes observed both with and without proximal `SO4`
(per enzyme: median with, minus median without):

| paired effect of proximal `SO4` | median | range over the 11 enzymes | `8E83` chain A | background max (159 enzymes) |
|---|---|---|---|---|
| heme tilt vs `5YLW` | `+0.35°` | `−2.33°` to `+3.15°` | `41.6°` | `20.4°` |
| Fe shift vs `5YLW` | `−0.008 Å` | `−0.079` to `+0.147 Å` | `3.56 Å` | `1.26 Å` |
| `Fe–Sγ` | `−0.008 Å` | `−0.124` to `+0.086 Å` | `2.561 Å` | `2.803 Å` |

`[M]` The largest tilt among all 90 background chains with proximal `SO4` is
`15.4°`. `[M]` `8E83`'s `Fe–Sγ` exceeds the background median by `0.219 Å`
(chain A) and `0.280 Å` (chain B).

This replaces a null result with a bound. `p = 0.894` on 11 pairs cannot show
that sulfate does nothing; the table shows how much it did in the enzymes where
it can be measured, and that is an order of magnitude short of `8E83` on tilt
and Fe shift.

Limits: 11 enzymes; `[M]` `8E83`'s own enzyme is not among them; the comparison
is observational, so whatever else differs between the with- and without-sulfate
crystals of an enzyme is in the difference; and it cannot exclude sulfate acting
together with something specific to `8E83`.

**Claim status C3: NARROWER CLAIM REQUIRED** — state the bound and its `n`, not
"no effect".

### F11 — "Not circular" overstates what the template record shows · **MEDIUM**

`[M]` `STR-R03/template_manifest.tsv` has 11 rows and none lists `8E83`.
`[M]` All 11 list `5YLW`, `6VBY` or `6B82` among their templates — canonical-geometry structures.
`[I]` A template-guided model given canonical templates is expected to return
canonical geometry, so agreement with `5YLW` does not discriminate between the
two readings of `8E83`. The record establishes one thing: the models were not
copied from `8E83`. It says nothing about training exposure.

**Claim status C11: NARROWER CLAIM REQUIRED.**

*Correction:* describe the panel as template-guided and name the templates; do
not call the agreement independent.
*Validation:* a template-free run of the same 11 jobs, if the server allows it.

### F12 — Density quality answers one artefact hypothesis, not the other · **LOW**

`[V]` `RSCC 0.975 / 0.972` for the heme shows the deposited model fits the
density. `[I]` That rules out a model-building error. It does not bear on a
crystallization-induced conformation — the rival reading the README opens with —
because a real, well-ordered, crystal-specific conformation also gives good
density.

**Claim status C13: SUPPORTED**, as a statement about model-to-density fit only.

### F13 — "`2,561` unique" is a sum of per-set counts · **LOW**

`[M]` The seven per-set unique counts (`1139 + 209 + 189 + 204 + 247 + 290 +
283`) sum to `2,561`. `[M]` The screened table holds `2,299` distinct sequences;
the two Iridaceae sets, one from UniProtKB and one from NCBI, overlap.

**Claim status C14: NARROWER CLAIM REQUIRED** — `2,299` distinct sequences, or
"2,561 summed over seven sets".

### F14 — Density is quoted for the better chain only · **MEDIUM**

`[V]` The README gives the Cys-loop as "mean `RSCC 0.947` with no chain A RSRZ
outliers" and the proximal sulfate as "`A:SO4 601` at `0.980`". Both are chain A.
`[M]` Chain B:

| | chain A | chain B |
|---|---|---|
| heme `RSCC` | `0.975` | `0.972` |
| `Cys449` `RSCC` | `0.969` | `0.931` |
| Cys-loop mean `RSCC` (11 residues) | `0.947` | `0.922` |
| Cys-loop RSRZ outliers | 0 | 1 (`Phe442`) |
| proximal `SO4 601` `RSCC` | `0.980` | **`0.753`** |
| residues unmodeled just upstream of the loop | 12 (`422–430`, `435–437`) | 10 (`421–430`) |

`[V]` The repository's own density summary reports the asymmetry in a paragraph
of its own. It was dropped on the way to the README, whose sulfate section says
the sulfate is bound "in both chains".

`[M]` The two chains have the same heme geometry: tilt `41.6°` and `41.3°`, Fe
shift `3.56` and `3.46 Å`. `[I]` So the chain whose proximal sulfate is poorly
supported by density shows the same displacement. That is an observation about
one crystal, not a test: a low `RSCC` at full modeled occupancy can mean partial
occupancy or disorder, and both chains sit in the same lattice.

**Claim status C17: NARROWER CLAIM REQUIRED** — quote both chains.

### F15 — The 250-entry `CYP736` set is a capped query · **MEDIUM**

`[M]` `232 / 236` (`98.3%`), `2` Leu, `1` Ser and `1` Ala reproduce; the Ser and
both Leu entries are *Picea glauca*, the Ala *Ziziphus jujuba*; `BcIFS`'s motif
starts at residue 456.

`[V]` The set is built by `MIN-R01/fetch_seeds.py` as
`uniprot_search("CYP736 AND xref:pfam-PF00067", size=250)`, and `[M]` holds
exactly 250 entries — the size of the request. It is the first 250 results of a
text search, not every `CYP736` entry, and the README's "a 250-entry UniProt
`CYP736` set" does not say so. `[L]` On `2026-12-10` (UniProt release `2026_04`)
the wildcard form `CYP736* AND xref:pfam-PF00067` returned 662 entries and the
query exactly as written returned none, so the stored set cannot be re-fetched
with the committed command and its coverage of the family is unknown. This is
the same kind of limit as the MMseqs2 export cap (F2), without a
`hitlist_saturated` field to record it.

`[M]` Neither *I. pallida* homolog is in the 250-entry file, and both carry Ser
at the aligned position (`S440`). "Rare" therefore describes a capped sample of
annotated `CYP736` entries; among the three public `CYP736D`-like sequences the
serine is 3 of 3.

**Claim status C18: NARROWER CLAIM REQUIRED** — "of the 236 motif-matching
entries among the first 250 returned by a capped UniProt query".

*Validation:* page through the full result set and recount.

### F16 — `T314`/`L375`/`I379` are not `BcIFS` coordinates · **LOW**

`[M]` In `BcIFS` numbering the three landmarks are `T330`, `L391`, `I395`. `T314`,
`L375`, `I379` are the same positions in the *I. pallida* proteins, and `[V]`
the numbering Akashi et al. give for `IgCYP736D1` against `GeCYP93C2` `S310`,
`L371`, `K375`. The README sentence reads as though they were `BcIFS` residues.

**Claim status C19: NARROWER CLAIM REQUIRED** — say whose numbering.

### F17 — The AF3 range is a range of medians · **LOW**

`[M]` 55 models in 11 jobs of 5. `35.19°–45.73°` is the range of the per-job
median tilt against `8E83`; over all 55 models it is `35.00°–46.04°`. `[M]`
`99.80%` is 487 of 488 over residues `35–522`, one substitution (`D265E`).

**Claim status C21: NARROWER CLAIM REQUIRED. C22: SUPPORTED.**

### F18 — "7 of 7" is one of two Boltz-2.1 panels · **LOW**

`[M]` The 7 models are the `NEXT-E` panel (6 ternary, 1 heme-only). `COFOLD`
holds 8 more, 4 of them the same predictions (identical values to three
decimals). Across both: **11 distinct models, all `3.006–3.059 Å`.** `[M]` "About
`0.7 Å` above both" covers two different offsets: `0.66–0.72 Å` above the PDB
median (`2.342 Å`) and `0.79–0.84 Å` above the AF3 median (`2.218 Å`).

**Claim status C23: NARROWER CLAIM REQUIRED** — 11 of 11, and each offset against
its own reference.

### F19 — "`12.5–25.0%` on `Distal_10A` composition" names the wrong quantity · **MEDIUM**

`[M]` The figure is `1 −` identity of `3Di` structural-alphabet states over 16
distal positions, for the two sequences modelled both ways (`GeCYP93C2` `0.875`,
`MtCYP93C20` `0.750`): 2 and 4 of 16 positions. It is not amino-acid
composition; the sequences are identical. `[V]` The two models also differ in
ligand state: the AF3 models contain heme and the AlphaFold DB models do not,
which `NEXT-E/README.md` itself labels "apo" vs "holo" and says needs matched
controls.

**Claim status C24: INADMISSIBLE as written** — the sentence names a different
quantity from the one measured. Supported replacement (C24a): "for two
sequences, a heme-bound AF3 model and a heme-free AlphaFold DB model differ in
`3Di` state at 2 and 4 of 16 distal positions."

### F20 — Two of the README's own reading rules were loosely worded · **LOW**

`[V]` Rule 1 contrasts `3.56 Å` with `11.30 Å` as the same measurement in two
frames. `[V]` `3.56 Å` is an Fe shift; `11.30 Å` is a proximal Cys-loop RMSD.
They differ in quantity as well as frame. `[M]` Rule 2 says the two identity
metrics differ by "3–5 points"; over the 17 pairs in `LANDSCAPE/B2` that report
both, the gap is `2.6–5.8` points.

**Claim status C26, C27: NARROWER CLAIM REQUIRED.**

### F21 — The RefSeq record that "restores" the rice segment is flagged · **LOW**

`[M]` 9 regex hits re-audited, 8 accessions with a verified `EXXR+8 = L` at 7
loci, 0 `L–V–T`. `[V]` `XP_015642625.2` is annotated `LOW QUALITY PROTEIN` and
its restored 37-residue segment ends in an undetermined residue (`X`).

**Claim status C20: NARROWER CLAIM REQUIRED** — carry the flag.

### F22 — ColabFold `UniRef + Env` combined counts double-count UniProt accessions · **HIGH**

`[M]` `ORTH-3WAY/scripts/run_colabfold_env_3way.py` concatenates `uniref.a3m`
and `bfd.mgnify30.metaeuk30.smag30.a3m` (`combined = uh + eh`) without
deduplicating accessions across archives. `[M]` In
`three_way_colabfold_env_summary.json`, `UniRef100_M8A217` and `M8A217`
(`TaCYP71F53`, `>70%`, `qcov ≥ 80%`) and `UniRef100_Q3HNP6` and `Q3HNP6`
(`GeCYP93C2`, `>90%`, `qcov ≥ 50%`) are counted twice, and 9/10 (`BcIFS`),
9/10 (`TaCYP71F53`), and 10/10 (`GeCYP93C2`) of `top10_env_by_id` are UniProt
accessions bundled in BFD rather than metagenomic `MGYP*` sequences. In
addition, `BcIFS` has 0 self-hits in ColabFold UniRef while `TaCYP71F53`
(`99.8%`) and `GeCYP93C2` (`100.0%`) include self/near-self hits.

**Claim status C30: NARROWER CLAIM REQUIRED** — report `UniRef` and `BFD/Env`
separately (not as deduplicated combined sums), drop "uncapped" for server-side
MSA filtering, and disclose BFD UniProt content and self-hit asymmetry.

### F23 — `TaCYP71F53` subspecies double-counting and absent *Astragalus* in `clustered_nr` · **MEDIUM**

`[M]` Re-deriving organism counts from `clustered_nr_hits_TaCYP71F53_ON108661.tsv`
shows `unique_orgs_qcov80` counts `Hordeum vulgare` and `Hordeum vulgare subsp.
vulgare` as two separate entries: `>70%` spans **3** Triticeae species (4 NCBI
organism strings), not 4 species, and `>60%` spans **15** Pooideae species (16
organism strings), not 16 species. `[M]` In
`clustered_nr_hits_GeCYP93C2_Q9SXS3.tsv`, *Astragalus* has zero entries at
`qcov ≥ 80%` (both *A. mongholicus* hits have `qcov` `58.70%` and `64.63%`), so
listing *Astragalus* under `>60%` (`qcov ≥ 80%`) was erroneous.

**Claim status C31: NARROWER CLAIM REQUIRED** — report species vs. NCBI
organism strings separately and drop *Astragalus* from `qcov ≥ 80%` examples.

### F24 — `clustered_nr` 500-cluster cap sits 6.2 bits below `XP_020270790.1` and hides self-hit asymmetry · **MEDIUM**

`[M]` All three `clustered_nr` searches saturate at 500 clusters ranked by bit
score, placing the rank-500 floor at `420.6` bits (`E = 1.12e-138`) for `BcIFS`,
`422.9` bits (`E = 8.79e-140`) for `TaCYP71F53`, and `431.4` bits (`E =
1.03e-142`) for `GeCYP93C2`. `[M]` In `clustered_nr_hits_BcIFS_WYV92565.tsv`,
`XP_020270790.1` (`428 aa`, `50.62%` ID, `qcov = 75.89%`) sits at rank 337
(`426.8` bits — only `6.2` bits above rank 500), contradicting the earlier claim
that `>50%` counts are unaffected by the cap. `[M]` `BcIFS` (`WYV92565.1`) and
`TaCYP71F53` (`XP_044399918.1`) include their own `100.00%` self-clusters,
whereas `GeCYP93C2` (*Glycyrrhiza echinata*) is collapsed under *Caragana
arborescens* (`AEQ39026.1`, `90.84%`).

**Claim status C31: NARROWER CLAIM REQUIRED** — state self-cluster inclusion,
representative-only taxon understatement, and the rank-500 bit-score floor.

### F25 — `asparagales_cyp736d_landmarks.tsv` identity denominator, taxonomy, and `7/12` baseline · **MEDIUM**

`[M]` `verify_asparagales_landmarks.py` computes Biopython global `BLOSUM62`
(`−10/−0.5`) **aligned-residue identity** (`matches / ungapped aligned pairs`),
storing the denominator under column `aligned_cols` (`440` for 471-aa
`ONK66679.1`, `428` for 428-aa `XP_020270790.1`). Calling `54.55%` and `52.10%`
unqualified "global `BLOSUM62` identity" omits the policy and denominator (Rule
2). `[M]` Of the `6/12` `BcIFS` landmarks matched by both *Asparagus* proteins,
five (`D322`, `D329`, `T330`, `C464`, `T507`) are broadly conserved P450
positions; the unrelated legume `GeCYP93C2` in the same TSV scores **`7/12`**.
`[L]` Live sequence verification (`2026-12-10`) confirms both *Asparagus*
proteins carry `SFGSGRRMCAG` (`S368`/`S361`) and canonical K-helix `ETLR`.
Calling Asparagaceae the "sister family to Iridaceae" overstates APG IV
taxonomy (both are in order Asparagales).

**Claim status C32: SUPPORTED** (with alignment policy stated). **C33: NARROWER
CLAIM REQUIRED** — state aligned-residue policy, the `GeCYP93C2` `7/12`
baseline, and Asparagaceae as same order (not sister family).

---

## 3. Break manifest

Discontinuities a reader must know about before comparing numbers across the
repository.

| Break | Date / commit | Affected | Consequence |
|---|---|---|---|
| Superposition frame | throughout | `STR-R01/R02/R03` use `Cys-2..Cys+13` onto `5YLW` A; `LANDSCAPE/D` uses two other frames; `NEXT-E` a third | RMSD and tilt figures are not comparable across these directories |
| Alignment stack | Phase II → III | stdlib Gotoh with BLOSUM62 (`−10/−0.5`, and `−11/−1` in `MIN-R02`) → Biopython `PairwiseAligner` with BLOSUM62 (`−10/−0.5`); `STR-R03/crosswalk_8e83.py` scores match `2` / mismatch `−1` with no matrix, gaps `−5/−0.5` | identity percentages compare only under one whole alignment policy, not one gap setting |
| Identity metric | `LANDSCAPE/B2` onward | aligned-residue vs aligned-column identity | the two differ by 3–5 points on the same pair |
| Search database | `MIN-R02` (ColabFold UniRef100, build date not exposed, export capped at 300) → `CYP71F-R05` (live 2026 UniProtKB/NCBI) | the `49.7%` vs `92.61%` reversal, F1 | the earlier search's conclusion does not survive the later one; the cause is unresolved |
| One pair, three identities | `STR-R03`, `LANDSCAPE/D` | `MtCYP93C20` vs `8E83`: `99.80%` (488-residue core), `98.40%` (491 of 499, crosswalk aligner), `99.1%` (`LANDSCAPE/D`) | the denominator and aligner are part of the figure |
| Model ligand state | `NEXT-E` | AF3 models are heme-bound, AlphaFold DB models heme-free | an AF3-vs-AlphaFold DB difference is not a pure method difference (F19) |
| Rice `L–V–T` call | `NEXT-E` → `PHASE-V` | `1/204` regex hit → `0/204` verified | the earlier count was a regex false positive on a deleted helix |

---

## 4. Verdicts

| Claim | Status | Reason |
|---|---|---|
| C1 | SUPPORTED | `[M]` reproduced exactly; frame stated |
| C2 | NARROWER CLAIM REQUIRED | representative rule unstated (F5) |
| C3 | NARROWER CLAIM REQUIRED | a bound over 11 enzymes, not "no effect" (F4, F10) |
| C4 | NARROWER CLAIM REQUIRED | a property of one search, superseded by C6 (F1, F2) |
| C5 | NARROWER CLAIM REQUIRED | holds for the returned hits, not the subfamily |
| C6 | SUPPORTED | `[M]` `92.61 / 92.23`, `12/12` landmarks, `H`-tier |
| C7 | NARROWER CLAIM REQUIRED | LOOCV excludes the discovery profile (F3) |
| C8 | NARROWER CLAIM REQUIRED | `[M]` 2 of 2,269 held-out margins positive, both candidates; not a calibration (F3) |
| C9 | SUPPORTED | `[M]` 204 retained of 385; 9 regex hits re-audited; 8 accessions / 7 loci |
| C10 | NARROWER CLAIM REQUIRED | 26 of 28 (F7) |
| C11 | NARROWER CLAIM REQUIRED | excludes copying `8E83`, not template guidance (F11) |
| C12 | SUPPORTED | with the DOI and the curation label (F9) |
| C13 | SUPPORTED | model-to-density fit only (F12) |
| C14 | NARROWER CLAIM REQUIRED | summed per-set counts (F13) |
| C15 | SUPPORTED | `[M]` all seven lack the link; both `8E83` chains have it |
| C16 | SUPPORTED | `[M]` `2.04×`, `2.83×`; `2.0×–2.2×` on tilt across five representative rules |
| C17 | NARROWER CLAIM REQUIRED | chain A only; chain B sulfate `RSCC 0.753` (F14) |
| C18 | NARROWER CLAIM REQUIRED | a capped sample of 250; both congeners share the serine (F15) |
| C19 | NARROWER CLAIM REQUIRED | *I. pallida* numbering, not `BcIFS` (F16) |
| C20 | NARROWER CLAIM REQUIRED | RefSeq record flagged low quality (F21) |
| C21 | NARROWER CLAIM REQUIRED | range of per-job medians (F17) |
| C22 | SUPPORTED | `[M]` 487 of 488 |
| C23 | NARROWER CLAIM REQUIRED | 11 of 11 across two panels; two offsets (F18) |
| C24 | INADMISSIBLE | names composition, measures `3Di` state; confounded with heme (F19) |
| C24a | SUPPORTED | `[M]` 2 and 4 of 16 positions, two sequences, stated with the ligand difference |
| C25 | SUPPORTED | `[M]` 8 clades at `17–58%`; the 14 saturated pairs are `[V]` only |
| C26 | NARROWER CLAIM REQUIRED | different quantities, not only frames (F20) |
| C27 | NARROWER CLAIM REQUIRED | `2.6–5.8` points over 17 pairs (F20) |
| C28 | SUPPORTED | `[M]` 282 selected, 3 skipped, worst resolution `2.8 Å` |
| C29 | SUPPORTED | `[M]` every count in the directory map |
| C30 | NARROWER CLAIM REQUIRED | `[M]` UniRef and BFD/Env must be reported separately; BFD includes UniProt IDs; self-hits asymmetric (F22) |
| C31 | NARROWER CLAIM REQUIRED | `[M]` `TaCYP71F53` has 15/3 species (16/4 organism strings); no *Astragalus* at `qcov ≥ 80%`; 500-cluster floor `420.6–431.4` bits; self-clusters included (F23, F24) |
| C32 | SUPPORTED | `[M]` `sha256_12 = e50d8d3d7739`, `92.61%` aligned-residue `BLOSUM62` (`−10/−0.5`), `12/12` landmarks |
| C33 | NARROWER CLAIM REQUIRED | `[M]` aligned-residue denominator (`440`/`428`), `GeCYP93C2` `7/12` baseline, same order Asparagales not sister family (F25) |

One question is **UNRESOLVED**: why the first search did not return the
*I. pallida* proteins (F1). The README must not name a cause until it is.

---

## 5. What the repository got right

The hardest correct decisions, checked rather than assumed:

- **Per-UniProt deduplication exists at all.** `dedup_by_uniprot` kills
  redox-partner double-counting, which is the failure mode that would have
  manufactured an outlier out of nothing.
- **`8E83` is excluded from its own background.** Explicit in the code
  (`# Background excluding 8E83 (no self-leakage)`), and `[M]` confirmed: the
  159-enzyme background contains no `8E83` chain.
- **The pseudo-replication remedy was built before anyone asked.** The
  within-enzyme pairing is the right design and it is already there.
- **The hand-rolled statistics are correct.** `[M]` An independent exact
  signed-rank test and an independent Mann–Whitney agree with the repository's
  to `0.004` and `0.001` in `p`.
- **The AF3 templates were recorded.** `[M]` Zero of 11 jobs retrieved `8E83`.
  Without the manifest F11 could not have been bounded at all.
- **The directory reports are more careful than the README was.** The density
  summary reports the chain A / chain B asymmetry in its own paragraph, and
  `NEXT-E/README.md` labels the AF3-vs-AlphaFold DB comparison "apo" vs "holo"
  and asks for matched controls. Both second-pass findings F14 and F19 are
  details lost in summarising, not errors in the analysis.
- **The truncation was recorded where it happened** — for the MMseqs2 export. `hitlist_saturated`,
  `exported_hit_cap`, the caveat string and the unexposed build date are in the
  JSON. The limitation was known and logged; it only failed to propagate upward.
- **`MECH/README.md` states what was not inspected.** Naming the uninspected
  supplements is rarer than it should be.
- **The repository falsified its own published finding.** `NEXT-E`'s rice
  `L–V–T` hit was withdrawn by `PHASE-V`'s own MSA re-audit, in the open.
- **The nomenclature threshold is cited**, with a DOI (Nelson &
  Werck-Reichhart 2011).

## 6. The one thing to do first

Reconcile `49.7%` and `92.61%` in a single sentence, without naming a cause.
Every downstream statement about how isolated `CYP736D` is depends on which of
the two a reader believes, and the README supplied both without comment.
