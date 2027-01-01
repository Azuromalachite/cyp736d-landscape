# cyp736d-landscape

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25857282.svg)](https://doi.org/10.5281/zenodo.25857282) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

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

### Quick navigation

- **Key results & bounds:** [What was found, and how far each finding reaches](#what-was-found-and-how-far-each-finding-reaches) · [What this cannot tell you](#what-this-cannot-tell-you) · [Reading the numbers](#reading-the-numbers)
- **Primary datasets:** [159-enzyme PDB P450 heme atlas](STR-R02/str_r02_summary.md) (`STR-R02/`) · [ACBC experimental geometry & crystal packing](ACBC/README.md) (`ACBC/`) · [CYP736D sequence & profile audits](MIN-R02/README.md) (`MIN-R02/`, `ORTH-3WAY/`, `PHASE-V/`) · [Co-folding & ternary panel](COFOLD/README.md) (`COFOLD/`)
- **Reproducibility, FAIR & license:** [What is here](#what-is-here) · [Reproduction](#reproduction) · [Claim audit](docs/readme-claim-audit.md) · [FAIR & license](#fair-and-license) · [Citation](CITATION.cff) · [CodeMeta](codemeta.json) · [MIT License](LICENSE)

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

### Proximal sulfate moves the heme far less than `8E83` is displaced

`8E83` has a sulfate modeled at the proximal Cys-loop in both chains (well
supported by density in chain A, weakly in chain B; see the next section), so
the obvious alternative is that `SO4` causes the distortion. The atlas holds
**11 enzymes crystallized both with and without proximal `SO4`**. Within each,
taking the median with sulfate minus the median without:

| paired effect of proximal `SO4` | median | range over the 11 enzymes | `8E83` chain A | background max (159 enzymes) |
|---|---|---|---|---|
| heme tilt vs `5YLW` | `+0.35°` | `−2.33°` to `+3.15°` | `41.6°` | `20.4°` |
| Fe shift vs `5YLW` | `−0.008 Å` | `−0.079` to `+0.147 Å` | `3.56 Å` | `1.26 Å` |
| `Fe–Sγ` | `−0.008 Å` | `−0.124` to `+0.086 Å` | `2.561 Å` | `2.803 Å` |

In those enzymes sulfate tilted the heme by at most `3.15°` and moved Fe by at
most `0.147 Å`. Across all 90 background chains with proximal sulfate, the
largest tilt is `15.4°`.

**This is a bound from 11 enzymes, not a demonstration that sulfate does
nothing.** `8E83`'s own enzyme is not among the 11, the comparison is
observational, and it cannot exclude sulfate acting together with something
particular to `8E83`. The repository's signed-rank test on the `Fe–Sγ`
differences (`p = 0.894`) agrees with the bound but a non-significant test on 11
pairs does not show equivalence. The summary also reports an unpaired
comparison of 15 `SO4` enzymes against 136 without; those groups **share 7
enzymes**, so it is not a comparison of independent samples.

→ [`STR-R02/str_r02_heme_atlas.csv`](STR-R02/str_r02_heme_atlas.csv),
[`docs/readme-claim-audit.md`](docs/readme-claim-audit.md) F4 and F10 · tier `E1`

### The heme is where the density says it is

Official wwPDB real-space density supports the heme in both chains and the
proximal sulfate in one:

| `RSCC` | chain A | chain B |
|---|---|---|
| heme | `0.975` | `0.972` |
| `Cys449` | `0.969` | `0.931` |
| proximal Cys-loop, mean of 11 residues | `0.947`, no RSRZ outlier | `0.922`, one (`Phe442`) |
| proximal `SO4 601` | `0.980` | **`0.753`** |

The entry is not uniformly clean: `11.16%` global RSRZ outliers, and 12 residues
immediately upstream of the Cys-loop are unmodeled in chain A (10 in chain B).
The atoms the argument depends on are resolved.

That rules out a model-building error. It does not address whether the
conformation is induced by crystallization: a well-ordered, crystal-specific
conformation gives good density too. The two chains have the same heme
geometry (`41.6°` and `41.3°`) although the sulfate is well supported only in
chain A; that is an observation about one crystal, not a test of the sulfate
hypothesis.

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
`BcIFS` active-site landmarks. Among them are `BcIFS` `T330`/`L391`/`I395`
(`T314`/`L375`/`I379` in *I. pallida* numbering), the three positions the
published `IgCYP736D1` alignment sets against `GeCYP93C2` `S310`/`L371`/`K375`.

The second result supersedes the first. `49.7%` describes that search, not the
protein. **Why the first search missed the congeners is unresolved**: both
*I. pallida* entries first became public in UniProtKB on `2024-11-27`, the build
date of the database ColabFold searched is not exposed by its API, and the
export kept the top 300 hits by E-value. A `92%` hit would have ranked first by
E-value, so the cap alone is an unlikely cause; the cap does make every
identity-threshold count from that search a lower bound. **Do not quote `49.7%`
as the identity of `BcIFS`'s closest relative.** The two *I. pallida* proteins
are `H`-tier: sequence homology with no individual enzymatic assay.

A **three-way follow-up (`ORTH-3WAY/`)** parsed the complete ColabFold
`mode=env` A3M archives (removing `MIN-R02`'s 300-hit export cap; `6,437–7,663`
UniRef rows and `6,120–7,191` BFD/environmental rows at `E ≤ 1e-5` per query,
reported separately because BFD incorporates UniProt accessions) and ran NCBI
`clustered_nr` (`nr_cluster_seq`, top-500 90%-identity / 90%-length clusters)
across all three `E2` aryl-migration anchors (`qcov` = query coverage):

| `E2` anchor | ColabFold `mode=env` (`>60%` / `>50%`, `qcov ≥ 80%`) | NCBI `clustered_nr` (`>70%` / `>60%` / `>50%`, `qcov ≥ 80%`) | `clustered_nr` `>60%` span (`qcov ≥ 80%`) |
|---|---|---|---|
| `BcIFS` (`CYP736D`) | UniRef `0` / `1`; BFD/Env `0` / `0` | `2` / `2` / `3` (incl. self) | Iridaceae (2 species: *Iris domestica*, *Iris pallida*) |
| `TaCYP71F53` (`CYP71F`) | UniRef `73` / `104`; BFD/Env `11` / `18` | `8` / `101` / `177` (incl. self) | Pooideae grasses (15 species, 16 NCBI organism strings) |
| `GeCYP93C2` (`CYP93C`) | UniRef `23` / `41`; BFD/Env `2` / `4` | `36` / `36` / `67` | Papilionoideae legumes (27 species) |

In `BcIFS`'s full ColabFold A3M output, the highest-identity hits (`qcov ≥ 80%`)
are `52.0%` in UniRef (`A0A5P1EPE4`) and `45.1%` in BFD/Env (`K4BSI1`), with 0
self-hits (whereas `TaCYP71F53` and `GeCYP93C2` include `99.8%` and `100.0%`
hits). In `clustered_nr`, `BcIFS`'s 2 clusters `>60%` are the query itself
(`WYV92565.1`) plus one *I. pallida* cluster (`KAJ6793393.1`); SHA-256
verification confirms `KAJ6793393.1` is identical to `KAJ6813203.1` /
`A0AAX6DNM9`, leaving two distinct public *I. pallida* `CYP736D` sequences
across three GenBank records. For `TaCYP71F53`, 8 clusters `>70%` span 3
Triticeae species (4 NCBI organism strings, counting *Hordeum vulgare* and
*H. vulgare subsp. vulgare* once). All three `clustered_nr` searches hit the
500-cluster cap (`420.6–431.4` bits, `E ≤ 1.12e-138`), making `>50%` and `>40%`
counts lower bounds for shorter hits, and representative-only cluster labels
understate member species (for `GeCYP93C2`, *Glycyrrhiza echinata* itself is
clustered under *Caragana arborescens*). Cross-clade count differences also
reflect sequencing depth in Iridaceae vs. grasses and legumes.

→ [`CYP71F/results/cyp71f_r05_iridaceae_cyp736d_landmarks.tsv`](CYP71F/results/cyp71f_r05_iridaceae_cyp736d_landmarks.tsv),
[`ORTH-3WAY/README.md`](ORTH-3WAY/README.md),
[`MIN-R02/min_r02_summary.md`](MIN-R02/min_r02_summary.md) · tiers `H`, `E2`

### `BcIFS` carries a rare pre-heme serine — also present in *Asparagus* (Asparagales)

`WYV92565.1` (531 aa) has `SFGSGRRICIG` — `Ser456` where the heme-binding motif
almost always has proline. Across the **236 motif-matching entries among the
first 250 results of a UniProt `CYP736` text query, 232 (98.3%) carry `Pro`**; the four exceptions are 2 Leu,
1 Ser (*Picea glauca*) and 1 Ala (*Ziziphus jujuba*). The query was capped at
250 results, so this is a sample of annotated `CYP736` entries and not the
family. It does not contain the two *I. pallida* homologs, and both of them
carry the same serine (`S440`). So the serine is rare in that sample and shared
by all three public `CYP736D`-like sequences.

In `ORTH-3WAY/`, full parsing of ColabFold's UniRef A3M (`A0A5P1EPE4`) and live
NCBI `clustered_nr` (`ONK66679.1`, `qcov = 83.62%`) both return the same
**471-aa *Asparagus officinalis* protein** (`sha256_12 = 46bda5a1c1cc`; `54.55%`
aligned-residue identity over 440 residue pairs to `BcIFS`, Biopython global
`BLOSUM62`, open `−10` / extend `−0.5`), alongside a second *A. officinalis*
protein, `XP_020270790.1` (428 aa, `52.10%` over 428 residue pairs; `qcov =
75.89%` in `clustered_nr`, outside the `qcov ≥ 80%` curve count of 3). Both
sequences (family Asparagaceae, same monocot order Asparagales as Iridaceae)
carry `SFGSGRRMCAG` (`S368`/`S361`) and canonical K-helix `ETLR`, matching 6/12
`BcIFS` landmarks — five of which (`D322`, `D329`, `T330`, `C464`, `T507`) are
broadly conserved P450 residues (`GeCYP93C2` itself matches 7/12) — while
lacking `BcIFS`'s `SRS2`/`SRS5` residues (`L222`, `L391–V394–I395`). Whether
pre-heme `Ser` arose once in Asparagales or independently, and whether it
affects catalysis, are untested here.

→ [`MIN-R02/cyp736_boundary_audit.json`](MIN-R02/cyp736_boundary_audit.json),
[`ORTH-3WAY/results/asparagales_cyp736d_landmarks.tsv`](ORTH-3WAY/results/asparagales_cyp736d_landmarks.tsv) · tier `H`

### A six-profile HMM screen flags the two *Iris* congeners and nothing else in its benchmark

Six `pyhmmer` profiles were built and screened against 2,299 distinct sequences.
Of the **2,269 held out of training, the two-stage `D_minus_nonD_bits > 0`
criterion gives a positive margin to exactly two, the *I. pallida* proteins**
(`+522.9` and `+521.9` bits). Of the other 2,267, 2,255 have a negative margin
(largest `−17.1`) and 12 have none because one of the two profiles did not hit
them.

Three bounds on that result. **The two are sequence-assigned candidates, not
verified positives**, and a closed benchmark with a 539-bit empty gap does not
calibrate a threshold for an open search. **Leave-one-seed-out cross-validation
covers 29 seeds across the four multi-seed profiles** (`CYP71F53_clade`,
`CYP71_clan_decoy`, `CYP736_nonD_control`, `CYP93C`) and is `29/29` correct — but
with a smallest margin of `184.5` bits, which says the groups are far apart
rather than that the threshold is calibrated. **The `CYP736D` profile itself has
one seed and is therefore not cross-validated at all**, and it supplies half of
the discovery criterion; a profile built from one *Iris domestica* protein
recovering two *Iris pallida* proteins at `>92%` identity is a weak test of it.

→ [`CYP71F/results/orth_r03_hmm_loocv.tsv`](CYP71F/results/orth_r03_hmm_loocv.tsv),
[`CYP71F/results/orth_r03_hmm_benchmark_scores.tsv`](CYP71F/results/orth_r03_hmm_benchmark_scores.tsv) · tier `H`

### A shared motif in the rice CYPome: withdrawn by this repository

`CYP93C` and `BcIFS` share an `SRS5`/`SRS6` `L–V–T` triad that same-substrate rice
enzymes lack. A regex screen of the **204 rice CYPs retained as full-length
(`450–600 aa`, heme motif) out of 385 `PF00067` sequences** initially returned
one hit, `A0A0N7KM29` / `OsF5HL`. MSA verification at the true K-helix `EXXR`
showed that protein carries a **37-residue internal deletion removing `EXXR` and
all of `SRS5`**; the regex had matched the upstream J-helix `ELKR`. RefSeq
`XP_015642625.2` restores the segment as `L–R–T`, in a record RefSeq itself
flags `LOW QUALITY PROTEIN` and whose restored segment ends in an undetermined
residue.

Corrected result: **`0/204` true `L–V–T` triads**, with `8/204` accessions across
`7` loci carrying a genuine `EXXR+8 = L` among the `9` regex-flagged hits
(`PHASE-V/rice-lvt-audit.tsv`). Extending the `pyfamsa` MSA (including `5YLW`) to
all `385` `UP000059680` `PF00067` entries (`2026-12-17 UTC`) confirms **`0/293`
evaluable (`0/385` total)** `L–V–T` triads and recovers `10/204` (`9` loci) +
`8/181` = `18/385` (`16` loci) with verified `EXXR+8 = L`. The original call is in
`NEXT-E/`; the correction and full-proteome closure are in `PHASE-V/`.

→ [`PHASE-V/rice-lvt-audit.tsv`](PHASE-V/rice-lvt-audit.tsv),
[`PHASE-V/rice_385_msa_audit.tsv`](PHASE-V/rice_385_msa_audit.tsv),
[`PHASE-V/rice-audit.md`](PHASE-V/rice-audit.md) · tier `H`

### AF3 models follow their canonical templates; none was shown `8E83`

All **11 AlphaFold 3 Server jobs (55 models, 5 per job)** align closely to `5YLW`
under the atlas core and diverge from `8E83`: the per-job median tilt against
`8E83` is `35.19°–45.73°` (`35.00°–46.04°` over all 55 models). That includes
full-length `MtCYP93C20`, identical to `8E83` at 487 of the 488 residues of the
catalytic core (`99.80%`; the crystal construct also carries tags).
**Every job retrieved `5YLW`, `6VBY` or `6B82` among its templates and none
retrieved `8E83`.**

That rules out the models having copied `8E83`. It does not make them an
independent test: a template-guided model given canonical templates is expected
to return canonical geometry, so this panel cannot discriminate between the two
readings of `8E83`, and the record says nothing about training exposure.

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

### Expanded Asparagales/Iridaceae phylogenomics, 261-taxon ML/ASR, and PLM site-456 audit

Expanding beyond the `7/7` public Iridaceae TSAs (`6` *Iris* + `1` *Freesia* `GIYA01`), WS2 mining of **`16` non-Iridaceae Asparagales TSAs** (`15` genera, `4` families) and **`8` of `49` unannotated Iridaceae WGS assemblies** (`miniprot 0.18-r281` + `5`-seq `pyfamsa` MSA aligned-residue identity), combined with a **`261`-taxon `IQ-TREE 3.1.4` `Q.PLANT+I+R7` ML + ASR phylogeny** (`LogL = −95,260.01`, `250` base + `11` Wave 2 WGS loci; unrooted Newick evaluated via exact outgroup bipartition `Node29` [`SlCYP85A1` + `CrCYP72A1`], excluding Wave 1 TSAs), resolves a two-step evolutionary trajectory (`H` tier):

- **Step 1 (`Asparagales18` MRCA `Node6`, stem edge `Node7 = 98.4/100` `SH-aLRT/UFBoot`, `S456 PP = 0.989`, `M222 PP = 0.964`):** Pre-heme `S456` on an `M222 / A326–S327 / S391–L394` scaffold (site `395` ambiguous at `Node6`: `I/F/V`; `F395` resolves at `Node249`, `PP = 0.955`) spans core Asparagales — recovered as full/near-full-length `S456` in Asparagaceae (*Asparagus*, *Lomandra* `449 aa`, `qcov 91.5%` to `ONK66679.1`) and Iridoideae Tigridieae (`99.9/100`: `495–501 aa` loci in *Eleutherine latifolia* `85.22%` and *Herbertia lahue* `82.04%` to *Iris* `SLF` with `S456`; *Nemastylis tenuis* `80.64%` with `T456`), plus full-length `AS|DT|SLF|TCT` (`T456`) in Asphodelaceae (*Aloe vera* `523 aa`). Chromosome-level *Crocus tommasinianus* (Crocoideae, `502 aa`, `70.43%` to *Iris* `SLF`) nests inside `Iridaceae_SLF + Crocus` (`Node251`, `99.7/100`, ancestral `S456 PP = 0.993`), indicating secondary `S456 → P456` reversion (alongside derived `T330→P330`). Parent `Node7` already reconstructs `S456` (`PP = 0.761`), leaving exact stem polarity (`Node8→Node7` vs. `Node7→Node6`) open.
- **Step 2 (`Iris_CYP736D` MRCA `Node5`, stem edge `Node6 = 100/100`):** Distal active-site remodeling (`M222L` `PP = 0.990`, `V326–F327` `0.996–0.999`, `L391–V394–I395` `0.984–0.997`) is restricted to *Iris* among sampled Iridaceae clades (unsampled sister genus *Moraea*, `Sisyrinchieae`, and five southern-hemisphere subfamilies remain open) while retaining `S456` (`PP = 0.996`), splitting into bearded/*Pardanthopsis* `S456` (`Node5` edge `67.6/99`, below the `80%` `SH-aLRT` threshold) and subgenus *Limniris* `Y456` (`Node259`, `99.7/100`, `Y456 PP = 1.000`, independently confirmed by a `23 kb` inverted-tandem `509 aa` pair in *Iris macrosiphon* `GCA_036927545.1` at `82.09%` `pyfamsa` / `82.41%` `MAFFT` identity to `BcIFS`, `11/12` landmarks conserved).
- **PEINT / `ESM-2 150M` epistasis & site-456 scan (`M2` tier):** On `BcIFS` (`L = 531`), directed PEINT transition models (`peint.ckpt`, `vep.ckpt`, `t = 0.1–1.0`) yield small forward Step-2 coupling `dd_epistasis_S_minus_P = +0.0001` to `+0.0002` per site (`+0.05` to `+0.11` total nats), while the reciprocal `P→S` contrast spans `+0.0008` (`+0.42` total nats) to `−0.0007` (`−0.37` total nats). Base `ESM-2 150M` masked-marginal scans penalize `Y456` strongly (`−7.64` to `−8.64` nats vs. `P456`, rank `#15–#16`) across all four orthologs, whereas unmasked PEINT retains WT `Y456` at rank `#1–#2` on *I. macrosiphon*.

→ [`MIN-R02/genome_pilot/README.md`](MIN-R02/genome_pilot/README.md), [`PHASE-V/README.md`](PHASE-V/README.md), [`PHASE-V/ml_expanded/ml_expanded_focal_asr.tsv`](PHASE-V/ml_expanded/ml_expanded_focal_asr.tsv), [`PHASE-V/peint_epistasis/peint_epistasis_summary.json`](PHASE-V/peint_epistasis/peint_epistasis_summary.json) · tiers `H`, `M2`

---

## What this cannot tell you

- **Whether `8E83`'s conformation is catalytically meaningful.** The atlas
  establishes that it is unlike every other deposited P450 under one measurement
  frame. "Unusual" is not "inactive" and not "specialized".
- **Anything about reaction barriers.** No MD, no Compound I, no transition
  states. Boltz-2.1 co-folding elongates `Fe–Sγ` in **all 11 distinct models
  across its two panels** (`3.006–3.059 Å`: `0.66–0.72 Å` above the PDB median
  and `0.79–0.84 Å` above the AF3 median), consistent with the absence of an
  explicit `Fe–Sγ` covalent restraint. Treat it as a modelling artefact of
  these panels, not a property of the enzymes, and never start MD from those
  coordinates.
- **Whether a motif is functionally diagnostic.** `0/204` says the 204 retained
  rice sequences lack the triad (and the full-385 `pyfamsa` MSA in
  `PHASE-V/rice_385_msa_audit.tsv` closes the 181 excluded entries to `0/293`
  evaluable / `0/385` total, with `92` fragments missing `EXXR` or `SRS5`/`SRS6`).
  It does not say the triad causes aryl migration.
- **What a small model-to-model difference means.** For the two sequences
  modelled both ways, a heme-bound AF3 model and a heme-free AlphaFold DB model
  of the same protein differ in `3Di` structural state at 2 and 4 of 16 distal
  positions (`12.5%` and `25.0%`). That is two sequences, and the models differ
  in ligand as well as method, so it is an observed range and not a calibrated
  noise floor. A difference of that size between two models should not be read
  as a finding.
- **Whether sulfate contributes in `8E83` itself.** The bound above comes from
  other enzymes.
- **The four unreleased *Iris* sequences.** Verified absent from INSDC, not
  inferred.
- **Phylogenetic relationships at depth.** The earlier `30`-tip rice `CYP84A` placement trees are Kimura-distance neighbour-joining with 100 bootstraps (deep inter-family splits at 17–58% support and 14 Kimura-saturated pairs). The new `261`-taxon WS2 `IQ-TREE 3.1.4` `Q.PLANT+I+R7` ML + ASR tree in `PHASE-V/ml_expanded/` resolves `Asparagales18` and `Iris_CYP736D` cleanly (`H` tier), while deep outgroup root branches (`Q43147`, `Q05047`) remain long and `evolution-run.md` trimming/clustering sensitivity checks remain pending.

---

## Reading the numbers

Four rules, each of which the repository currently depends on and a reader can
break without noticing.

1. **The superposition frame is part of the number.** `STR-R01`, `STR-R02` and
   `STR-R03` measure tilt and Fe shift in the 16-residue `Cys-2 .. Cys+13` core
   onto `5YLW` chain A. `LANDSCAPE/D` uses two different frames and `NEXT-E` a
   third. `STR-R02`'s `3.56 Å` (an Fe shift) and `LANDSCAPE/D`'s `11.30 Å` (a
   Cys-loop RMSD in another frame) are different quantities and are **not** on
   the same scale.
2. **Alignment identities compare only under one whole alignment policy.**
   Backend, substitution matrix, gap penalties and identity denominator each
   differ somewhere in the repository: a hand-rolled stdlib aligner and
   Biopython's `PairwiseAligner`, both with BLOSUM62 at `−10/−0.5`; `−11/−1` in
   `MIN-R02`; and one script (`STR-R03/crosswalk_8e83.py`) that scores
   match/mismatch `2/−1` with no matrix. Aligned-column and aligned-residue
   identity also differ by `2.6–5.8` points on the same pair, and one pair
   (`MtCYP93C20` vs `8E83`) is quoted at `99.80%`, `98.40%` and `99.1%` in three
   directories under three denominators.
3. **Distributional figures are per-enzyme, best-resolution chain.** The atlas
   percentiles come from one representative chain per UniProt accession, chosen
   by resolution. Under four other representative rules the tails move: `p95
   Fe–Sγ` `2.511–2.541 Å`, maximum tilt `19.0°–20.4°`. `8E83` stays above `p95`
   on `Fe–Sγ` and at least `2.0×` the maximum tilt under all of them.
4. **Evidence tier travels with the claim.** `E1` experimental structure or
   density · `E2` direct biochemical assay (`E2_in_vivo` whole-cell,
   `E2_partner` redox-partner-dependent) · `M2` computational model,
   hypothesis-generating and never catalytic proof · `H` homology or phylogeny
   without individual assay. When this was audited (`2026-12-10`) the tier was a
   column in only **5 of 79** data files; elsewhere it is in prose, where it
   cannot be filtered.

---

## What is here

```text
STR-R01/      8E83 vs 5YLW/4G46/4G47/7TEF/1DT6 structural audit; wwPDB density
STR-R02/      the 511-chain / 279-entry / 159-enzyme heme geometry atlas
ACBC/         experimental heme geometry, sulfate contacts, and crystal packing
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
ORTH-3WAY/    three-way full-A3M ColabFold (mode=env) and NCBI clustered_nr audit
ACT/          active-site architecture proposal; naringenin atom map
ACT-BENCH/    heme-aware docking/co-folding benchmark; R01 coordinate pre-audit
proposals/    NEXT roadmap: 10 bundles, 60 tasks, with a crosswalk to the above
docs/         README claim audit script, MS1 notes, ADRs, and lane rules
src/          shared stdlib package (`cyp_landscape`)
tests/        unit tests for `src/cyp_landscape`, guards, contracts, and claim audit
tools/        self-testing repo, hook, and mutation guards
contracts/    machine-checked study directory registry (`studies.json`)
schemas/      Draft 2020-12 JSON schemas for run receipts and source manifests
```

Directory names come from five parallel vocabularies — phases (I–V), packages
(A, B, I–XVI), workstreams (B2, C, D), round codes (`STR-R01`, `ORTH-R03`, …) and
roadmap bundles (`NEXT-A`…`NEXT-J`). A name may be a topic, a method round, a
phase or a container.
[`proposals/NEXT-existing-work-crosswalk.tsv`](proposals/NEXT-existing-work-crosswalk.tsv)
maps between them; [`AGENTS.md`](AGENTS.md) records the rules that hold across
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
uv run ORTH-3WAY/scripts/run_colabfold_env_3way.py --base-dir . --out-dir ORTH-3WAY/results
uv run ORTH-3WAY/scripts/run_clustered_nr_3way.py --base-dir . --out-dir ORTH-3WAY/results --email <your-email>
uv run ORTH-3WAY/scripts/verify_asparagales_landmarks.py --base-dir . --out-dir ORTH-3WAY/results

# unit tests: the shared package, then PROFILE-R01
PYTHONPATH=src python3 -m unittest discover -s tests -v
python3 -m unittest discover -s PROFILE-R01/tests -v

# replay the MIN-R02 alignments offline; must match the committed audit byte for byte
python3 MIN-R02/analyze_cyp736_boundary.py --out-json /tmp/r.json && cmp /tmp/r.json MIN-R02/cyp736_boundary_audit.json

# re-derive the audited README figures from the committed tables (stdlib only)
python docs/readme_claim_audit_checks.py
```

On Windows PowerShell set `$env:PYTHONIOENCODING="utf-8"` first. Root-anchored
`/results/` is gitignored and rejected by `tools/check_repo.py`; do not commit
scratch outputs.

---

## Provenance

- **Structural data:** RCSB PDB and wwPDB validation reports, retrieved live by
  the audit scripts; entry selection is `PF00067`/`IPR001128`, `≤ 2.8 Å`.
  3 of 282 selected entries lacked a canonical `HEM`–`CYS` pair and are logged
  in [`STR-R02/skipped_entries.json`](STR-R02/skipped_entries.json).
- **Sequence data:** UniProtKB, NCBI (`clustered_nr` / `nr_cluster_seq`, capped
  at 500 clusters, `E ≤ 1e-5` in `ORTH-3WAY/`), and UniRef/BFD-environmental
  databases via ColabFold MMseqs2. The `CYP736` motif scan uses the first 250
  results of a capped UniProt query. The earlier `MIN-R02` MMseqs2 export is
  capped at 300 hits by E-value and saturated for `BcIFS`; `ORTH-3WAY/` parses
  the complete `mode=env` A3M archives (`uniref.a3m` and
  `bfd.mgnify30.metaeuk30.smag30.a3m`, reported separately because BFD contains
  UniProt accessions).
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
[`docs/readme-claim-audit.md`](docs/readme-claim-audit.md). A first pass
narrowed nine claims of the previous README; a second pass over this version
narrowed eight more and withdrew one; a third pass audited the `ORTH-3WAY`
additions (`C30–C33`, `F22–F25`). The audit says which and why, and lists the
corrections made to its own first version.

---

## FAIR and license

This repository is organized to align with the **FAIR4RS** (Findable,
Accessible, Interoperable, Reusable for Research Software and Data) guidelines:

- **Findable:** Rich machine-readable metadata in [`CITATION.cff`](CITATION.cff)
  (CFF 1.2.0), [`codemeta.json`](codemeta.json) (CodeMeta 2.0), and
  [`pyproject.toml`](pyproject.toml), a machine-checked study registry in
  [`contracts/studies.json`](contracts/studies.json), and persistent upstream
  accession identifiers (PDB, UniProtKB, INSDC/NCBI, Pfam/InterPro, DOIs).
- **Accessible:** Publicly hosted over HTTPS with open retrieval scripts for
  RCSB PDB, wwPDB validation reports, UniProtKB, and NCBI; dated retrieval
  manifests log HTTP status codes and explicitly mark unavailable accessions as
  `manual_pending`.
- **Interoperable:** Plain-text community formats (`CSV`, `TSV`, `JSON`,
  `FASTA`, `Newick`, `SVG`) validated against Draft 2020-12 JSON Schemas in
  [`schemas/`](schemas/) (`receipt.schema.json`, `source_manifest.schema.json`)
  and explicit alignment/superposition frame contracts in [`AGENTS.md`](AGENTS.md).
- **Reusable:** Code and original documentation are released under the
  [**MIT License**](LICENSE), with offline CI regression guards
  (`tools/check_repo.py`, `tools/check_mutants.py`, `docs/readme_claim_audit_checks.py`)
  and explicit evidence-tier / non-claim boundaries. Upstream public database
  records remain subject to their respective source terms.
