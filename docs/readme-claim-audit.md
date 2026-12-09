# README claim audit

Adversarial pass over every quantitative claim the top-level `README.md` makes,
run before the README was rewritten. Labels: `[V]` verified verbatim in the
artifact, `[M]` measured independently here, `[I]` inferred from verified facts,
`[U]` not verifiable.

Reproduce the measurements with the scripts named in each row; the atlas
recomputations use `STR-R02/str_r02_heme_atlas.csv` and the repository's own
`dedup_by_uniprot` rule.

---

## 1. Claim contract

One row per claim the README makes to a reader. The "prohibited reading" column
is the conclusion a reader reaches that the evidence does not support; it is the
column that decides the verdict.

| # | Claim as written | Evidence | Transformation | Permitted reading | Prohibited reading |
|---|---|---|---|---|---|
| C1 | `8E83` is shifted `3.56 Å` and tilted `41.6°`, unmatched across the atlas | `str_r02_heme_atlas.csv`, 511 chains / 279 entries | 16-residue `Cys-2..Cys+13` core onto `5YLW` chain A; background = 159 best-resolution chains, one per UniProt, `8E83` excluded | `8E83` is a geometric outlier against this background under this frame | that the tilt is evidence of catalytic specialization; that any RMSD elsewhere in the repo is on this scale |
| C2 | Background `Fe–Sγ`: median `2.342 Å`, `p95 = 2.511 Å` | same | same dedup rule | where `8E83`'s `2.561 / 2.622 Å` sits in the distribution | that the percentiles are over all 511 chains |
| C3 | Proximal `SO4` does not systematically stretch `Fe–Sγ` | 15 vs 136 enzymes; 11 paired enzymes | Mann–Whitney U; within-enzyme paired Wilcoxon | that `SO4` alone does not explain `8E83` | that the two groups are independent samples |
| C4 | Highest-identity hit to `BcIFS` is `49.7%` | ColabFold MMseqs2 UniRef100, `6,947` raw hits | **top 300 by E-value only**, `hitlist_saturated = True` | the best identity *within the exported 300* | that `BcIFS` has no closer relative |
| C5 | `43–50%` gap matches the family/subfamily boundary | C4 plus Nelson & Werck-Reichhart 2011 | — | that the exported hits fall outside the subfamily band | that `CYP736D` is an isolated subfamily |
| C6 | `2` *I. pallida* `CYP736D` homologs at `92.61% / 92.23%` | `cyp71f_r05_iridaceae_cyp736d_landmarks.tsv` | live UniProtKB/NCBI, 2026 | two close congeneric homologs exist, `H`-tier | that they are characterized isoflavone synthases |
| C7 | `29/29 = 100.0%` multi-seed LOOCV across `6` profiles | `orth_r03_hmm_loocv.tsv` | leave-one-seed-out | the four multi-seed profiles separate their own seeds | that the `CYP736D` profile was cross-validated |
| C8 | `0 / 2,267` held-out false positives | `orth_r03_hmm_benchmark_scores.tsv` | `D_minus_nonD_bits > 0` | nothing held out scores positive | that the threshold is calibrated near a boundary |
| C9 | `0/204` true rice `L–V–T` triads | `rice_cypome_anchor_screen.tsv`, `rice-lvt-audit.tsv` | regex screen, then MSA K-helix verification | the motif is absent from the rice CYPome | that the motif is therefore functionally diagnostic |
| C10 | `26/26` verified reference targets | `PHASE-V/reference-targets.tsv` | live UniProt/NCBI | 26 targets resolved | that the whole panel resolved |
| C11 | All `11` AF3 jobs retrieved `5YLW`/`6VBY`/`6B82`, zero retrieved `8E83` | `STR-R03/template_manifest.tsv` | — | the panel's divergence from `8E83` is not circular | that AF3 independently reproduces the canonical geometry |
| C12 | `IgCYP736D1` `Km = 2.5 µM`, `Vmax = 18.7` | Akashi et al. 2026 | literature curation | reported values from one publication | that these were measured here |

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

**Claim status C4: INADMISSIBLE as written.** **C5: NARROWER CLAIM REQUIRED** —
the gap characterises the exported UniRef100 hits, not the subfamily.

*Correction:* state both numbers in one sentence, in the order they were found,
and say which search produced each.
*Validation:* re-run `compute_mmseqs2_discovery_curves.py` without the export cap,
or query UniProtKB directly for Iridaceae `CYP736`; if the uncapped search returns
the *I. pallida* pair, the `49.7%` figure is a search artefact and should be
reported only as a property of that search.

### F2 — The `49.7%` is a maximum over a truncated list · **HIGH**

`[V]` `orth_r01_r02_uniref100_summary.json` records `exported_hit_cap = 300`,
`hitlist_saturated = True`, `raw_uniref100_total_if_known = 6947`, and its own
caveat string: *"Counts at lower identity thresholds are lower bounds due to
E-value rank truncation."* `[V]` The README reports `49.7%` with no qualifier,
and notes the hit is "rank #12 by E-value" — which establishes that identity rank
and export rank differ, so truncating at 300 by E-value can and did drop
higher-identity sequences.

`[M]` `4.3%` of the hit list was examined (300 of 6,947).

*Correction:* every use of `49.7%` carries "within the top 300 of 6,947 hits
exported by E-value".
*Validation:* an uncapped search; the field for it already exists in the JSON.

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

*Correction:* report the LOOCV scope and the margin range together, and say that
the evidence for the `CYP736D` profile is the held-out screen (F4's C8), not the
LOOCV.
*Validation:* add a second `CYP736D` seed when one is released, and re-run.

### F4 — The `SO4` groups share enzymes · **MEDIUM**

`[M]` Under the README's own group definitions, the two Mann–Whitney samples
share **7 enzymes**: `|SO4 near Cys-loop| = 15`, `|no SO4| = 137`, union `145`,
not `152`. An enzyme crystallized both with and without proximal `SO4` is the
representative of both groups. `[V]` The README presents them as
"`n = 15` vs `n = 136`".

`[V]` The repository already contains the right test — the within-enzyme paired
Wilcoxon over the 11 enzymes with both states — and `[V]` its result (median
`Δ = −0.008 Å`, `p = 0.894`) is the one that supports the conclusion.

**Claim status C3: SUPPORTED**, on the paired test alone.

*Correction:* lead with the paired test; report the U test as a non-independent
comparison or drop it.
*Validation:* recompute the U test on disjoint groups (enzymes with `SO4` in
every deposited chain vs enzymes with none) and see whether `p = 0.098` survives.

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
epistemic spine. `[M]` It is a column in **7 of 79** data files, under three
different names (`evidence_tier`, `curation_tier`, `identification_evidence`).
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

---

## 3. Break manifest

Discontinuities a reader must know about before comparing numbers across the
repository.

| Break | Date / commit | Affected | Consequence |
|---|---|---|---|
| Superposition frame | throughout | `STR-R01/R02/R03` use `Cys-2..Cys+13` onto `5YLW` A; `LANDSCAPE/D` uses two other frames; `NEXT-E` a third | RMSD and tilt figures are not comparable across these directories |
| Alignment stack | Phase II → III | stdlib Gotoh (`−10/−0.5`, and `−11/−1` in `MIN-R02`) → Biopython `PairwiseAligner` (`−10/−0.5`, `−5/−0.5` in one script) | identity percentages compare only within a parameter set |
| Identity metric | `LANDSCAPE/B2` onward | aligned-residue vs aligned-column identity | the two differ by 3–5 points on the same pair |
| Database vintage | `MIN-R02` (capped UniRef100) → `CYP71F-R05` (live 2026 UniProtKB/NCBI) | the `49.7%` vs `92.61%` reversal, F1 | the earlier search's conclusion does not survive the later one |
| Rice `L–V–T` call | `NEXT-E` → `PHASE-V` | `1/204` regex hit → `0/204` verified | the earlier count was a regex false positive on a deleted helix |

---

## 4. Verdicts

| Claim | Status | Reason |
|---|---|---|
| C1 | SUPPORTED | `[M]` reproduced exactly; frame stated |
| C2 | NARROWER CLAIM REQUIRED | representative rule unstated (F5) |
| C3 | SUPPORTED | on the paired test; drop or relabel the U test (F4) |
| C4 | INADMISSIBLE | truncated search, superseded by C6 (F1, F2) |
| C5 | NARROWER CLAIM REQUIRED | holds for the exported hits, not the subfamily |
| C6 | SUPPORTED | `[M]` `92.61 / 92.23`, `12/12` landmarks, `H`-tier |
| C7 | NARROWER CLAIM REQUIRED | LOOCV excludes the discovery profile (F3) |
| C8 | SUPPORTED | `[M]` `2,269` held out, `2` true positives, `2,267` negatives, `0` positive |
| C9 | SUPPORTED | `[M]` 204 rows; 9 regex hits re-audited; 8 accessions / 7 loci |
| C10 | NARROWER CLAIM REQUIRED | 26 of 28 (F7) |
| C11 | SUPPORTED | `[M]` 11 rows, zero `8E83` |
| C12 | SUPPORTED | with the DOI and the curation label (F9) |

No claim is UNRESOLVED. The README is publishable once C4, C5, C7 and C10 carry
their narrower wording and C2 names its rule.

---

## 5. What the repository got right

The hardest correct decisions, checked rather than assumed:

- **Per-UniProt deduplication exists at all.** `dedup_by_uniprot` kills
  redox-partner double-counting, which is the failure mode that would have
  manufactured an outlier out of nothing.
- **`8E83` is excluded from its own background.** Explicit in the code
  (`# Background excluding 8E83 (no self-leakage)`), and `[M]` confirmed: the
  159-enzyme background contains no `8E83` chain.
- **The pseudo-replication remedy was built before anyone asked.** The paired
  Wilcoxon is the right test and it is already there.
- **The circularity check on the AF3 panel.** `[M]` zero of 11 jobs retrieved
  `8E83` as a template. Someone thought to ask whether the comparison was
  independent.
- **The truncation was recorded where it happened.** `hitlist_saturated`,
  `exported_hit_cap` and the caveat string are in the JSON. The limitation was
  known and logged; it only failed to propagate upward.
- **`MECH/README.md` states what was not inspected.** Naming the uninspected
  supplements is rarer than it should be.
- **The repository falsified its own published finding.** `NEXT-E`'s rice
  `L–V–T` hit was withdrawn by `PHASE-V`'s own MSA re-audit, in the open.
- **The nomenclature threshold is cited**, with a DOI (Nelson &
  Werck-Reichhart 2011).

## 6. The one thing to do first

Reconcile `49.7%` and `92.61%` in a single sentence. Every downstream statement
about how isolated `CYP736D` is depends on which of the two a reader believes,
and right now the README supplies both without comment.
