# cyp736d-landscape — repository operating guidance

Read this before changing anything. It records what the measurements mean,
which comparisons are legitimate, and which defects have already shipped once
so they are not reintroduced.

## What this is

A structural and sequence audit around one question: is the displaced heme in
the legume isoflavone synthase crystal structure `8E83` (`CYP93C`,
*Medicago truncatula*, 2.00 Å) an evolved catalytic specialization, or a
crystallization artefact? Everything else in the repository exists to give
that question a background — a global PDB P450 heme-geometry atlas, the
convergently evolved monocot IFS `CYP736D` (`BcIFS` / `WYV92565.1`,
*Iris domestica*) and its sequence neighbourhood, co-folding panels, and the
rice CYPome screens that test whether a shared motif is really shared.

**Status: research code under active audit.** Correctness of the recorded
numbers matters more than anything else here. There is no API to keep stable
and no downstream consumer: if a signature is wrong, change it. (During active
script migration, see `proposals/MOD-modularization-roadmap.md` for entry-point
compatibility rules.)

## Run it

Two Python runtimes are in use, and the split is not cosmetic:

- **Phases I–II** (`STR-R01`, `STR-R02`, `MIN-R01`, `MIN-R02`, `LANDSCAPE`,
  `PROFILE-R01`, `SEED-*`): **Python 3.10+, standard library only.** No
  numpy in the alignment path; the Gotoh affine-gap aligner is hand-rolled.
- **Phases III–V** (`STR-R03`, `COFOLD`, `NEXT-E`, `MECH`, `CYP71F`,
  `PHASE-V`, `ORTH-3WAY`, and `STR-R01/audit_8e83_wwpdb_density.py`):
  **`uv run` with PEP 723 inline dependencies** (22 scripts carry
  `# /// script` headers). Biopython, numpy, pyhmmer, pyfamsa.

```bash
python STR-R01/audit_str_r01.py --download        # fastest structural signal
uv run PHASE-V/build_phase_v_panels.py --base-dir . --out-dir PHASE-V
PYTHONPATH=src python3 -m unittest discover -s tests -v   # src/cyp_landscape
python3 -m unittest discover -s PROFILE-R01/tests -v
python3 docs/readme_claim_audit_checks.py          # committed-table checks
python3 MIN-R02/analyze_cyp736_boundary.py --out-json /tmp/r.json && cmp /tmp/r.json MIN-R02/cyp736_boundary_audit.json
```

`.github/workflows/offline-regression.yml` runs these offline on every pull
request; `docs/ms1-foundation.md` says what has moved into `src/cyp_landscape/`.

The full command list is in `README.md` under Reproduction. On Windows
PowerShell set `$env:PYTHONIOENCODING="utf-8"` first.

Scripts write generated files **beside themselves** in most directories, and
into `results/` in `CYP71F/`, `NEXT-E/`, and `ORTH-3WAY/`. Root-anchored
`/results/` is ignored in `.gitignore` and rejected by `tools/check_repo.py`;
never commit scratch outputs.

Local protected-branch hooks live in `.githooks/` (opt-in per clone, verified
in CI):

```bash
git config core.hooksPath .githooks
python3 -I -X utf8 tools/check_local_main_guard.py --check-config
```

## Five vocabularies, one repository

The same work is addressed five different ways, and all five appear in file
names, commit messages and prose. This is the single biggest obstacle to
reading the repository; until a reorganization lands, keep this crosswalk in
mind rather than guessing.

| vocabulary | values in use |
| --- | --- |
| phases | I, II, III, IV, V-A, V-B |
| packages | A, B, I–III, VII, VIII, X, XIII, XVI |
| workstreams | B2, C, D (all inside `LANDSCAPE/`) |
| round codes | `STR-R01..R03`, `MIN-R01..R02`, `SEED-R01..R02`, `PROFILE-R01`, `ACT-R01/R02`, `ORTH-R01..R03`, `ORTH-3WAY`, `CYP71F-R01..R06`, `RICE-R02..R04`, `FU04` |
| roadmap bundles | `NEXT-A` … `NEXT-J` (10 bundles, 60 tasks, in `proposals/`) |

A top-level directory name may be a topic (`COFOLD`, `MECH`, `CYP71F`,
`ACT`), a method round (`STR-R01`, `MIN-R02`, `ORTH-3WAY`), a phase (`PHASE-V`,
`NEXT-E`, `NEXT-I-III`), or a container (`LANDSCAPE`, `proposals`). Nothing
in the name says which. `proposals/NEXT-existing-work-crosswalk.tsv` is the
nearest thing to a map.

The README directory map covers all current top-level directories. Update that
map when a real research directory is added or moved; do not maintain another
parallel map here.

## Invariants — do not regress these

1. **The comparison frame is part of the number.** `Fe shift` and `heme tilt`
   in `STR-R01`, `STR-R02` and `STR-R03` are computed by superposing the
   **16-residue proximal Cys-loop + L-helix Cα core (`Cys-2 .. Cys+13`,
   `range(-2, 14)`) onto `5YLW` chain A**. `LANDSCAPE/D/compare_models.py`
   uses two *different* frames (`--alignment-mode anchor`, residues 60–520
   with three excluded windows; `--alignment-mode direct`, an I–K core), and
   `NEXT-E` builds its own `core_anchor` plus a heme-centred `Distal_10A`
   mask. These measure different things. `STR-R02`'s `3.56 Å` Fe shift and
   `LANDSCAPE/D`'s `11.30 Å` proximal Cys-loop RMSD differ in both physical
   quantity and superposition frame and must never be quoted against each
   other. Any new RMSD or tilt states its frame in the same sentence.
2. **A motif hit from a regex is a hypothesis until an alignment confirms
   it.** `NEXT-E`'s sole rice `L–V–T` hit was a false positive — see Defects
   below. Positional motifs (`EXXR+8`, `EXXR+11`, `SRS5`/`SRS6`, pre-heme
   `FxxGxRxCxG`) are defined relative to structural landmarks, and an
   internal deletion moves every downstream index. Verify at the true K-helix
   `EXXR` by MSA (`pyfamsa`), not by offset from a regex match.
3. **One record per accession/version; deduplicate sequence bytes separately and preserve aliases.** Today 23 sequences appear in
   more than one FASTA, under three incompatible header conventions
   (`BcIFS_CYP736D_Iris`, `BcIFS_CYP736D|WYV92565.1|CYP736D`,
   `CYP736D_E2_BcIFS_WYV92565`), and seven accession registers exist with
   seven different schemas (`SEED-R01/seed_register.tsv`,
   `SEED-R01/resource_register.tsv`, `MECH/accession_register.tsv`,
   `NEXT-I-III/sequence_resources.tsv`, `LANDSCAPE/C/resources.tsv`,
   `MIN-R01/min_r01_seed_manifest.csv`, `PHASE-V/reference-targets.tsv`).
   Do not add an eighth. When a run needs a sequence, take it from an
   existing register and record the SHA-256, as `CYP71F/` and `PHASE-V/`
   already do. SHA-256 crosswalks are what caught the `A0A0N7KM29` defect.
4. **Alignment identities require matched alignment policies, not just gap parameters.**
   Two BLOSUM62 gap settings are live (`−10 / −0.5` in `CYP71F`, `NEXT-E`, `PHASE-V`,
   `ORTH-3WAY/scripts/verify_asparagales_landmarks.py`, `STR-R03/af3_heme_panel_audit.py`;
   `−11 / −1` in `MIN-R02`) across two stacks
   (hand-rolled stdlib Gotoh in Phases I–II, Biopython `PairwiseAligner` in III–V),
   plus one non-BLOSUM62 aligner (`STR-R03/crosswalk_8e83.py`, scoring
   `match = 2 / mismatch = −1` with no substitution matrix, gaps `−5 / −0.5`). State
   the parameters with any identity percentage, as `MIN-R02` does. Do not
   place a `−11/−1` identity and a `−10/−0.5` identity in the same table
   without saying so. Also record algorithm/backend, substitution matrix,
   denominator, terminal-gap policy and coverage.
5. **Aligned-column identity and aligned-residue identity are different
   numbers.** `LANDSCAPE/B2` reports both and they differ by `2.6–5.8` points
   over the 17 pairs reporting both (`identity_aligned 45.8–51.7%` vs
   `identity_columns 41.3–47.9%`). Note also that
   `ORTH-3WAY/results/asparagales_cyp736d_landmarks.tsv` computes aligned-residue
   identity (`matches / ungapped pairs`) while storing the denominator in column
   `aligned_cols`. Always state which denominator a percentage uses.
6. **Evidence tier travels with the claim.** `E1` experimental structure or
   density; `E2` direct biochemical assay (`E2_in_vivo` whole-cell,
   `E2_partner` requires a redox partner); `M2` computational model,
   hypothesis-generating and never catalytic proof; `H` / `H_function`
   homology or phylogeny without individual assay. A model-derived distance
   is `M2` however precise it looks. As audited at `97d8302` (`2026-12-10`),
   the tier was a column in 5 of 79 data files (75 TSV + 4 CSV), under two
   names (`evidence_tier` ×4, and `evidence` in `MECH/accession_register.tsv`),
   and `docs/readme_claim_audit_checks.py` reports any tier-column files added
   since (including `ORTH-3WAY/results/asparagales_cyp736d_landmarks.tsv`) —
   when you touch one of those files, do not drop the column, and prefer
   `evidence_tier`.
7. **Ligand density qualifies a structure before it is docked into.** Package
   X exists because `8X3E` looked usable and was not (`RSCC = 0.485`,
   `RSR = 0.234`, 3 clashes). `7CB9` failed the same gate
   (`RSCC = 0.574`). Run the wwPDB validation-XML check
   (`PHASE-V/audit_density_wwpdb.py`) before a structure enters a docking or
   benchmark panel, not after.
8. **The AF3 panel is template-guided; record which templates it used.** All 11 AF3
   Server jobs retrieved `5YLW`/`6VBY`/`6B82` and **zero retrieved `8E83`**
   (`STR-R03/template_manifest.tsv`). This excludes direct use of `8E83` as a retrieved template, not dependence
   on canonical templates or other training exposure. If a future panel retrieves
   `8E83`, agreement cannot count as independent corroboration.
9. **One geometry, one chain, one record.** `8E83` chains A and B differ
   materially (`Arg446.NH1`–propionate `O1D`: `2.65 Å` in A, `5.49 Å` in B).
   Per-chain numbers stay per-chain; do not average them into an entry-level
   figure.

## Known model artefacts — do not read these as findings

- **Boltz-2.1 elongates `Fe–Sγ` across both modeled panels.** All 11 distinct
  Boltz-2.1 models across `NEXT-E` (7 models) and `COFOLD` (8 models, 4 shared)
  sit at `3.006–3.059 Å`: `0.66–0.72 Å` above the PDB median (`2.342 Å`) and
  `0.79–0.84 Å` above the AF3 median (`2.218 Å`), with Fe displaced `+0.217` to
  `+0.269 Å` distally — consistent with no explicit `Fe–Sγ` covalent restraint.
  This is a modeling artifact consistent with a method limitation, not evidence
  of an enzyme-specific structural property. `STR-R03-FU04/06` and `RICE-R03`
  are `partial` for this reason. **Never initialize MD from these coordinates.**
- **Boltz-2.1 ternary runs are `n = 1`.** Every substrate-distance comparison
  from them is a single sample. Multi-seed verification is outstanding.
- **AF3 and AlphaFold DB models differ in `3Di` state and ligand state.** For
  the two sequences modeled both ways in `NEXT-E` (`GeCYP93C2`, `MtCYP93C20`),
  a heme-bound AF3 model and a heme-free AlphaFold DB model differ in `3Di`
  structural-alphabet state at 2 and 4 of 16 distal positions (`12.5–25.0%`),
  not amino-acid composition. Treat this as a ligand-confounded sensitivity
  observation, not a calibrated universal noise floor or significance threshold.

## Deliberately absent

- **No `8E83` mechanism claim.** The repository establishes background and
  bounds; it does not adjudicate between a catalytic-specialization reading
  (Wang et al.) and a crystallization-artefact reading (Poulos). Phrasing that
  implies a verdict does not belong in a results file.
- **No MD, no Compound I, no reaction barriers.** Recorded as a later branch
  in `PHASE-V/docking-run.md`, gated on ferric benchmarks passing first.
- **Four *Iris* accessions (`AB538229`, `LC177363`, `LC942400`, `LC942401`)
  are unreleased on INSDC** and verified so by live query (ENA 404 / NCBI
  400). They stay `manual_pending`. Do not infer their sequences.
- **No ML phylogeny.** The trees are Kimura-distance NJ with 100 bootstraps,
  explicitly exploratory; `IQ-TREE2` ML is pending on the remote compute host
  (`WS2`). Deep inter-family
  splits in the rice `CYP84A` placement sit at 17–58% support with 14
  Kimura-saturated pairs — that tree places a sequence, it does not resolve a
  family.

## Conventions

- Distances in **Å**, angles in **degrees**, potentials and energies not used.
- Statuses are a closed set, and the repository currently breaks its own:
  `complete` (`NEXT-I-III`) and `completed` (four other manifests) are the
  same state. Use `completed`. There are 11 distinct status column names
  across the data files; prefer plain `status` in anything new.
- File naming is snake_case for data and scripts. `PHASE-V/` mixes
  conventions for the same prefix (`rice-anchor-ranks.tsv` beside
  `rice_cyp84_crosswalk.tsv`); do not extend the kebab-case set.
- Every directory that holds analysis gets a `README.md`. Currently 10 of 18
  analysis directories do (`ACT`, `ACT-BENCH`, `MIN-R01`, `MIN-R02`,
  `SEED-R01`, `SEED-R02`, `STR-R01`, `STR-R02` still lack one).
- Live database queries record the **date and the response code** (the
  INSDC audit's value is entirely in `ENA 404 / NCBI 400 on 2026-12-09 UTC`).

## Defects already found

Multiple merged PRs are multi-persona audit (EGM) fixes, so assume a reviewer
will look. These are the ones with teeth:

1. **Regex false positive on a deleted helix (Phase IV → corrected in Phase
   V-B).** `NEXT-E` reported `A0A0N7KM29` / `OsF5HL` as the sole rice
   `SRS5`/`SRS6` `L–V–T` triad. `PHASE-V`'s MSA re-audit showed the protein
   carries a **37-aa internal deletion removing the canonical K-helix `EXXR`
   and all of `SRS5`**; the regex had matched the upstream J-helix `ELKR`.
   RefSeq `XP_015642625.2` (annotated `LOW QUALITY PROTEIN`, with a terminal
   undetermined residue `X`) restores the segment as `EVLR` → `L–R–T`. The
   corrected count is **0/204 true triads** in the rice CYPome. Reproduction:
   `PHASE-V/rice-lvt-audit.tsv`, `PHASE-V/rice-audit.md`. See Invariant 2.
2. **A structure that passed inspection and failed density.** `8X3E` entered
   a docking shortlist and was removed only after live wwPDB validation
   (`RSCC = 0.485`). See Invariant 7.
3. **Stale derived files surviving a fix.** Commit `5004635` had to "remove
   stale pre-PR#6 TSVs" — outputs regenerated in one directory while an
   earlier copy stayed in another. This is what the duplicate-FASTA problem
   in Invariant 3 will cause again.

`PHASE-V/rice-audit.md` originally linked a nonexistent
`../NEXT-I-III/chemotaxonomy_atlas.tsv`; this link was fixed to point to
`../NEXT-I-III/rice_genistein.tsv` and is now guarded by `tools/check_repo.py`.

## If you change a number

Any change to the superposition frame, gap parameters, grid of structures in
the atlas, or evidence tiering invalidates figures quoted in `README.md`,
in the relevant directory `README.md`, and often in a second directory that
cited them. Search across the repository before assuming a figure lives in one
place, update `docs/readme-claim-audit.md` as needed, and run
`python docs/readme_claim_audit_checks.py` (it must exit 0) before pushing.

## Operating scope and maintenance

- Make the smallest sufficient change for the authorized objective. State the
  minimum evidence, stopping condition and budget for nontrivial work. Finding a
  limitation does not authorize a successor implementation or PR.
- Prefer existing software and existing repository code; one maintained owner per
  responsibility. Retire duplicates after dependency and parity checks. Keep
  unique scientific findings and provenance recoverable.
- Keep this file concise. One authoritative home per durable artifact; PR-local
  rationale stays in the PR, temporary outputs outside Git. Record consequential
  failures and unresolved results with their limitations.
- Do not weaken QC, tests or evidence standards to make a change pass. Use
  explicit, reviewed policy changes (recording reason, scope, and expiry for any
  temporary exception); demonstrate that new guards can fail. For nontrivial
  scientific review, work from committed artifacts, independently re-derive a
  claim, state verification boundaries, and distinguish author checks from
  independent reproduction.
- Only authorized public inputs, methods, fixtures and references belong in
  this repository or its PRs/CI. Review tracked files, ignore rules, and diffs
  before pushing.

## Reorganization

The implementation roadmap lives in `proposals/MOD-modularization-roadmap.md`.
It owns package naming (`src/cyp_landscape/`), registry, and migration order.
`docs/readme-claim-audit.md` and `docs/readme_claim_audit_checks.py` (passes
1–3, `C1–C33`; must exit 0) own the dated README claim audit, not another
implementation queue. Keep legacy paths until parity is established.
Any eventual path-only move should preserve bytes, references and reproduction
commands and be reviewed separately. Do not create empty scaffold directories
or duplicate reports.

See `proposals/MOD-duplication-audit.tsv` for the targeted code-duplication
inventory (originally baselined at `97d8302` and refreshed at `e0b0baee` to
include `ORTH-3WAY/`). These are inventory observations, not instructions to
build a new abstraction for every call site; see `proposals/MOD-modularization-roadmap.md`
for migration gates.

## Existing follow-up candidates (not automatic authorization)

- Give `STR-R01`, `STR-R02`, `MIN-R01`, `MIN-R02`, `SEED-R01`, `SEED-R02`,
  `ACT` and `ACT-BENCH` a `README.md` saying what question each answers.
- Qualify heme-aware modeling before any multi-seed Boltz-2.1 follow-up;
  an explicit restraint is a proposal requiring validation, not a demonstrated fix.
- Run the pending `IQ-TREE2` ML placement for rice `CYP84A` on `WS2`.
