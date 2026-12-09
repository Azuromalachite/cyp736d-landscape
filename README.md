# cyp736d-landscape

A 2.00 Å crystal structure of the legume isoflavone synthase `CYP93C`
(PDB [`8E83`](https://www.rcsb.org/structure/8E83), *Medicago truncatula*) shows
a heme that is displaced and steeply tilted, with a long proximal `Fe–Sγ` bond.
Two readings have been proposed: an evolved catalytic specialization for
oxidative aryl migration, or a crystallization-induced inactive conformation
associated with proximal sulfate. Both are plausible from one structure.

**This repository does not settle that question. It builds the background the
question needs** — how unusual `8E83` actually is against every comparable
experimental P450 in the PDB, and what the sequence neighbourhood of the
independently evolved monocot isoflavone synthase `CYP736D`
(`BcIFS` / `WYV92565.1`, *Iris domestica*) looks like.

Isoflavone biosynthesis via 1,2-aryl migration of flavanones arose at least
three times: in legumes (`CYP93C`), in the iris family (`CYP736D`), and in wheat
(`TaCYP71F53`). Flavanone 6-hydroxylases such as safflower `CtF6H` act on the
same substrate without migrating the aryl group. That spread of outcomes over
one substrate is what makes the comparison worth measuring rather than arguing.

---

## What was found, and how far each finding reaches

Every number below carries the set it was computed over. Numbers from different
sets are not interchangeable — see [Reading the numbers](#reading-the-numbers).

### `8E83` is a geometric outlier, and the margin is large

Superposing the 16-residue proximal Cys-loop + L-helix Cα core (`Cys-2 .. Cys+13`)
onto canonical plant P450 `5YLW` chain A, across **511 heme chains from 279
experimental PDB entries (≤ 2.8 Å)**, reduced to **159 non-redundant UniProt CYP
enzymes** by keeping the best-resolution chain per enzyme and excluding `8E83`
itself:

| | background (n = 159 enzymes) | `8E83` chain A / B |
|---|---|---|
| heme tilt vs `5YLW` | median `6.8°`, p95 `13.8°`, **max `20.4°`** (`11.8°` among eukaryotes) | **`41.6°` / `41.3°`** |
| Fe shift vs `5YLW` | p99 `1.15 Å`, **max `1.26 Å`** | **`3.56 Å` / `3.46 Å`** |
| `Fe–Sγ` | p05 `2.215`, median `2.342`, p95 `2.511`, p99 `2.721 Å` | `2.561` / `2.622 Å` |

The tilt and the Fe shift are the discriminating measurements: `8E83` is roughly
twice the background maximum on tilt and `2.8×` on Fe displacement. The `Fe–Sγ`
elongation is real but ordinary — it sits between p95 and p99, and the seven
longest `Fe–Sγ` chains in the atlas (`2.707–2.956 Å`) all lack an explicit
`_struct_conn FE–SG` link, which `8E83` has.

→ [`STR-R02/str_r02_summary.md`](STR-R02/str_r02_summary.md),
[`STR-R02/str_r02_heme_atlas.csv`](STR-R02/str_r02_heme_atlas.csv) · tier `E1`

### Proximal sulfate does not explain it

`8E83` has a sulfate hydrogen-bonded to the proximal Cys-loop in both chains, so
the obvious alternative is that `SO4` stretches the bond. Across the atlas it
does not. **Among the 11 enzymes crystallized both with and without proximal
`SO4`, the within-enzyme paired difference in `Fe–Sγ` is a median `−0.008 Å`
(Wilcoxon signed-rank, `p = 0.894`)** — the wrong sign and no effect.

The paired test is the one that carries this claim. An unpaired comparison of
15 `SO4` enzymes against 136 without is also reported in the summary, but the
two groups **share 7 enzymes**, so it is not a comparison of independent samples
and should not be read as one.

→ [`STR-R02/str_r02_summary.md`](STR-R02/str_r02_summary.md) · tier `E1`

### The density is good, so the geometry is not a modelling artefact

Official wwPDB real-space density puts `8E83`'s heme at `RSCC 0.975 / 0.972`,
`Cys449` at `0.969 / 0.931`, the proximal Cys-loop at mean `RSCC 0.947` with no
chain A RSRZ outliers, and `A:SO4 601` at `0.980`. The entry is not uniformly
clean — `11.16%` global RSRZ outliers, 12 unmodeled meander residues — but the
atoms the argument depends on are resolved.

→ [`STR-R01/wwpdb_density_summary.md`](STR-R01/wwpdb_density_summary.md) · tier `E1`

### How isolated `CYP736D` is depends entirely on which database you search

This is the one place where two findings in this repository point in opposite
directions, and the order matters.

A ColabFold MMseqs2 search of UniRef100 returned **6,947 hits for `BcIFS`, of
which the top 300 by E-value were exported**. Within those 300, the highest
identity to `BcIFS` is **`49.7%`**, and nothing exceeds `50%`. On that evidence
`CYP736D` looks like an isolated subfamily, with the `43–50%` band sitting at the
family/subfamily boundary of
[Nelson & Werck-Reichhart 2011](https://doi.org/10.1111/j.1365-313X.2011.04529.x).

**A later live search of UniProtKB and NCBI found two public *Iris pallida*
proteins at `92.61%` and `92.23%` identity to `BcIFS`**, conserving all `12/12`
`BcIFS` active-site landmarks and the exact `T314`/`L375`/`I379` coordinates.

The second result supersedes the first. The `49.7%` figure is a maximum over
`4.3%` of a hit list truncated by E-value rather than by identity — the repo's
own export records `hitlist_saturated = True` — and it describes that search, not
the protein. **Do not quote `49.7%` as the identity of `BcIFS`'s closest
relative.** The two *I. pallida* proteins are `H`-tier: sequence homology with no
individual enzymatic assay.

→ [`CYP71F/results/cyp71f_r05_iridaceae_cyp736d_landmarks.tsv`](CYP71F/results/cyp71f_r05_iridaceae_cyp736d_landmarks.tsv),
[`MIN-R02/min_r02_summary.md`](MIN-R02/min_r02_summary.md) · tiers `H`, `E1`

### `BcIFS` carries a rare pre-heme serine

`WYV92565.1` (531 aa) has `SFGSGRRICIG` — `Ser456` where the heme-binding motif
almost always has proline. Across the **236 motif-matching entries in a 250-entry
UniProt `CYP736` set, 232 (98.3%) carry `Pro`**; the four exceptions are 2 Leu,
1 Ser (*Picea glauca*) and 1 Ala (*Ziziphus jujuba*). Whether this matters
catalytically is untested here.

→ [`MIN-R02/cyp736_boundary_audit.json`](MIN-R02/cyp736_boundary_audit.json) · tier `H`

### A six-profile HMM screen finds the *Iris* congeners and nothing else

Six `pyhmmer` profiles were built and screened against 2,299 sequences. Of the
**2,269 held out of training, the two-stage `D_minus_nonD_bits > 0` criterion
returns exactly the two *I. pallida* proteins and zero of the remaining 2,267**.
The separation is not marginal: `+522.9` and `+521.9` bits against a next-best
held-out score of `−17.1`.

Two bounds on that result. **Leave-one-seed-out cross-validation covers 29 seeds
across the four multi-seed profiles** (`CYP71F53_clade`, `CYP71_clan_decoy`,
`CYP736_nonD_control`, `CYP93C`) and is `29/29` correct — but with a smallest
margin of `184.5` bits, which says the groups are far apart rather than that the
threshold is calibrated. **The `CYP736D` profile itself has one seed and is
therefore not cross-validated at all**, and it supplies half of the discovery
criterion. And a profile built from one *Iris domestica* protein recovering two
*Iris pallida* proteins at `>92%` identity is a weak test of the profile.

→ [`CYP71F/results/orth_r03_hmm_loocv.tsv`](CYP71F/results/orth_r03_hmm_loocv.tsv),
[`CYP71F/results/orth_r03_hmm_benchmark_scores.tsv`](CYP71F/results/orth_r03_hmm_benchmark_scores.tsv) · tier `H`

### A shared motif in the rice CYPome: withdrawn by this repository

`CYP93C` and `BcIFS` share an `SRS5`/`SRS6` `L–V–T` triad that same-substrate rice
enzymes lack. A regex screen of **204 full-length rice CYPs** initially returned
one hit, `A0A0N7KM29` / `OsF5HL`. MSA verification at the true K-helix `EXXR`
showed that protein carries a **37-residue internal deletion removing `EXXR` and
all of `SRS5`**; the regex had matched the upstream J-helix `ELKR`. RefSeq
`XP_015642625.2` restores the segment as `L–R–T`.

Corrected result: **`0/204` true `L–V–T` triads**, with `8/204` accessions across
`7` loci carrying a genuine `EXXR+8 = L`. The original call is in `NEXT-E/`; the
correction is in `PHASE-V/`.

→ [`PHASE-V/rice-lvt-audit.tsv`](PHASE-V/rice-lvt-audit.tsv),
[`PHASE-V/rice-audit.md`](PHASE-V/rice-audit.md) · tier `H`

### Models agree with the canonical geometry, and that agreement is not circular

All **11 AlphaFold 3 Server jobs (55 models)** align closely to `5YLW` under the
atlas core and diverge from `8E83` by `35.19°–45.73°` — including full-length
`MtCYP93C20`, which is `99.80%` identical to `8E83` across the catalytic core.
The check that makes this evidence rather than assumption: **all 11 jobs
retrieved `5YLW`/`6VBY`/`6B82` as templates and zero retrieved `8E83`**.

→ [`STR-R03/template_manifest.tsv`](STR-R03/template_manifest.tsv),
[`COFOLD/af3_11panel_report.md`](COFOLD/af3_11panel_report.md) · tier `M2`

### Published kinetics for a `CYP736D` enzyme

`IgCYP736D1` is `(2S)`-naringenin selective, with reported `Km = 2.5 µM` and
`Vmax = 18.7 mol/min/mol` total P450. **These are curated from
[Akashi et al. 2026](https://doi.org/10.1093/pcp/pcag151), not measured here**,
from the main text and Figs 1–6 only; Supplemental Data S1–S6 were not inspected.
All four *Iris* accessions in that work are **unreleased on INSDC** — live `ENA
404` / `NCBI 400` on `2026-12-09 UTC` — so their sequences cannot be checked.

→ [`MECH/README.md`](MECH/README.md) · tier `E2`

---

## What this cannot tell you

- **Whether `8E83`'s conformation is catalytically meaningful.** The atlas
  establishes that it is unlike every other deposited P450 under one measurement
  frame. "Unusual" is not "inactive" and not "specialized".
- **Anything about reaction barriers.** No MD, no Compound I, no transition
  states. Boltz-2.1 co-folding elongates `Fe–Sγ` in **7 of 7 models**
  (`3.006–3.059 Å`, about `0.7 Å` above both AF3 and the PDB median) because it
  carries no explicit covalent restraint — a property of the method, not of the
  enzymes, and a reason never to start MD from those coordinates.
- **Whether a motif is functionally diagnostic.** `0/204` says rice lacks the
  triad. It does not say the triad causes aryl migration.
- **Anything below the model-noise floor.** AF3 and AlphaFold DB disagree with
  each other by `12.5–25.0%` on `Distal_10A` composition; differences smaller
  than that are not results.
- **The four unreleased *Iris* sequences.** Verified absent from INSDC, not
  inferred.
- **Phylogenetic relationships at depth.** The trees here are Kimura-distance
  neighbour-joining with 100 bootstraps, explicitly exploratory. The rice
  `CYP84A` placement has deep inter-family splits at `17–58%` support and 14
  Kimura-saturated pairs. ML (`IQ-TREE2`) is pending.

---

## Reading the numbers

Four rules, each of which the repository currently depends on and a reader can
break without noticing.

1. **The superposition frame is part of the number.** `STR-R01`, `STR-R02` and
   `STR-R03` measure tilt and Fe shift in the 16-residue `Cys-2 .. Cys+13` core
   onto `5YLW` chain A. `LANDSCAPE/D` uses two different frames and `NEXT-E` a
   third. `STR-R02`'s `3.56 Å` and `LANDSCAPE/D`'s `11.30 Å` are **not** on the
   same scale.
2. **Alignment identities compare only at equal gap parameters.** Three settings
   are in use — `−10/−0.5`, `−11/−1` (`MIN-R02`) and `−5/−0.5` (one script) —
   across a hand-rolled stdlib aligner and Biopython's `PairwiseAligner`.
   Aligned-column and aligned-residue identity also differ by 3–5 points on the
   same pair.
3. **Distributional figures are per-enzyme, best-resolution chain.** The atlas
   percentiles come from one representative chain per UniProt accession, chosen
   by resolution. Under a different representative rule the tails move
   (`p95 Fe–Sγ` `2.511 → 2.525 Å`).
4. **Evidence tier travels with the claim.** `E1` experimental structure or
   density · `E2` direct biochemical assay (`E2_in_vivo` whole-cell,
   `E2_partner` redox-partner-dependent) · `M2` computational model,
   hypothesis-generating and never catalytic proof · `H` homology or phylogeny
   without individual assay. The tier is currently a column in only **7 of 79**
   data files; elsewhere it is in prose, where it cannot be filtered.

---

## What is here

```text
STR-R01/      8E83 vs 5YLW/4G46/4G47/7TEF/1DT6 structural audit; wwPDB density
STR-R02/      the 511-chain / 279-entry / 159-enzyme heme geometry atlas
STR-R03/      55-model AF3 heme-bound panel, templates, propionate contacts
COFOLD/       holo-AF3 core/IDR/pocket audit; 8-complex Boltz-2.1 ternary panel
MIN-R01/      PF00067-validated seed panel across CYP736, CYP93C and externals
MIN-R02/      UniRef100 MMseqs2 search, top-4 audit, pre-heme Ser456 scan
SEED-R01/     CYP736D seed register: verified anchors and pending targets
SEED-R02/     live provenance for the nearest UniRef100 hits; OP413819 crosswalk
PROFILE-R01/  fixed and iterative profile mining, baseline audit, unit tests
LANDSCAPE/    B2 motif atlas · C monocot resource audit · D structural comparison
NEXT-I-III/   reaction assays, chemotaxonomic atlas, CYP736 snapshot audit
NEXT-E/       blind 3Di/SRS falsification pilot; rice CYPome screen; Boltz-2.1
MECH/         Akashi 2026 IgCYP736D1 curation; live INSDC accession audit
CYP71F/       TaCYP71F53 verification, grass/Iridaceae screens, NJ tree, 6 HMMs
PHASE-V/      wwPDB density gate, 27-entry plant screen, rice CYP84A placement
ACT/          active-site architecture proposal; naringenin atom map
ACT-BENCH/    heme-aware docking/co-folding benchmark; R01 coordinate pre-audit
proposals/    NEXT roadmap: 10 bundles, 60 tasks, with a crosswalk to the above
docs/         the README claim audit
```

Directory names come from five parallel vocabularies — phases (I–V), packages
(A, B, I–XVI), workstreams (B2, C, D), round codes (`STR-R01`, `ORTH-R03`, …) and
roadmap bundles (`NEXT-A`…`NEXT-J`). A name may be a topic, a method round, a
phase or a container.
[`proposals/NEXT-existing-work-crosswalk.tsv`](proposals/NEXT-existing-work-crosswalk.tsv)
maps between them; [`CLAUDE.md`](CLAUDE.md) records the rules that hold across
them.

Raw `.cif` / `.cif.gz` coordinates are gitignored and fetched reproducibly from
RCSB.

---

## Reproduction

Two runtimes, and the split is not cosmetic. Phases I–II are **Python 3.10+,
standard library only**; Phases III–V run under **`uv` with PEP 723 inline
dependencies**.

```bash
# Phase I-II - stdlib only
python STR-R01/audit_str_r01.py --download
python STR-R02/fetch_atlas_metadata.py && python STR-R02/build_str_r02_atlas.py --download
python MIN-R01/fetch_seeds.py && python MIN-R01/fetch_seed_fastas.py
python MIN-R02/analyze_cyp736_boundary.py && python MIN-R02/investigate_top4_hits.py

# Phase III-V - uv + PEP 723
uv run STR-R01/audit_8e83_wwpdb_density.py --cache-dir STR-R01/wwpdb_validation \
  --out-json STR-R01/wwpdb_density_audit_8e83_vs_5ylw.json
uv run NEXT-E/scripts/run_next_e_pilot.py --base-dir .
uv run MECH/calculate_rates.py && uv run MECH/fetch_accessions.py --out results/mech-accessions
uv run CYP71F/scripts/build_package_viii_all.py --base-dir .
uv run PHASE-V/build_phase_v_panels.py --base-dir . --out-dir PHASE-V

# the only tests
python3 -m unittest discover -s PROFILE-R01/tests -v
```

On Windows PowerShell set `$env:PYTHONIOENCODING="utf-8"` first. Several commands
write into a top-level `results/`, which is not gitignored; do not commit it.

---

## Provenance

- **Structural data:** RCSB PDB and wwPDB validation reports, retrieved live by
  the audit scripts; entry selection is `PF00067`/`IPR001128`, `≤ 2.8 Å`.
  3 of 282 selected entries lacked a canonical `HEM`–`CYS` pair and are logged
  in [`STR-R02/skipped_entries.json`](STR-R02/skipped_entries.json).
- **Sequence data:** UniProtKB, NCBI and UniRef100 via ColabFold MMseqs2. The
  MMseqs2 export is capped at 300 hits by E-value and is saturated for `BcIFS`;
  identity counts from it are lower bounds.
- **Reference panel:** **26 of 28** targets in
  [`PHASE-V/reference-targets.tsv`](PHASE-V/reference-targets.tsv) were verified
  live against UniProt/NCBI, including one accepted NCBI synonym. The remaining
  2 — `AB538229` and fern `CYP981F5` — are `manual_pending`.
- **Models:** AlphaFold 3 Server, AlphaFold DB v6, Boltz-2.1. All `M2`; all
  Boltz-2.1 ternary runs are `n = 1`.
- **Literature:** curated with DOIs in
  [`proposals/NEXT-literature.tsv`](proposals/NEXT-literature.tsv) and the
  directory READMEs. No PDFs are redistributed.
- **Retrieval dates** are recorded with HTTP status codes in the retrieval
  manifests, because an absence is only evidence if it is dated.

Every quantitative claim above was re-derived from the committed data files and
is logged, with its verdict and its bound, in
[`docs/readme-claim-audit.md`](docs/readme-claim-audit.md). Four claims in the
previous version of this README were narrowed or withdrawn there; the audit says
which and why.
