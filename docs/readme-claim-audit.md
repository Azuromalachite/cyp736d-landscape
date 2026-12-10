# README claim audit

Adversarial pass over every quantitative claim the top-level `README.md` makes,
run before the README was rewritten and revised once after the audit itself was
reviewed. Labels: `[V]` verified verbatim in the artifact, `[M]` measured
independently here, `[L]` checked against a live external source, `[I]` inferred
from verified facts, `[U]` not verifiable.

The `[M]` figures in F4, F8, F10 and C8 are recomputed by
[`readme_claim_audit_checks.py`](readme_claim_audit_checks.py), which exits
non-zero if any differs from the value quoted here:

```bash
python docs/readme_claim_audit_checks.py
```

It reads `STR-R02/str_r02_heme_atlas.csv` and the other committed tables, and
re-implements the repository's `dedup_by_uniprot` rule and both rank tests
rather than importing them. Counts over the whole repository (F8) are dated:
when later work adds data files the script prints a `note` with the current
count instead of failing. The percentile figures in F5 and F6 were measured
once by hand and are not in that script.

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
| C14 | `2,561` unique full-length CYPs screened in 7 taxon sets | `cyp71f_r05_taxon_completeness.tsv`, `orth_r03_hmm_benchmark_scores.tsv` | per-set deduplication, then summed | 2,561 is the sum of seven per-set unique counts | that 2,561 distinct sequences were screened |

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
polymer chain". `[M]` Under a different defensible rule — first chain per enzyme —
`p95` `Fe–Sγ` moves `2.511 → 2.525 Å` and `p99` tilt `18.6° → 16.8°`. The `p95`
figure is the one `8E83`'s `2.561 Å` is compared against.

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
- **The truncation was recorded where it happened.** `hitlist_saturated`,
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
