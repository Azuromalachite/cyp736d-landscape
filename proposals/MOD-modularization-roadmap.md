# MOD — modular computational infrastructure before scientific expansion

Date: `2026-12-10`. Baseline: `main` at `e0b0baee29304e942f70ccbec41786b767f5b027`
(PRs #1–13, #15–18 merged). At this baseline, `main` holds **213 tracked files**,
**41 Python files** (22 with PEP 723 `# /// script` headers), **86 data files**
(`.tsv`/`.csv`), **20 top-level directories**, one unit-test suite
(`PROFILE-R01/tests`, 8 tests), and the 174-check committed-table audit script
(`docs/readme_claim_audit_checks.py`).

This document owns the modularization architecture and migration gates. The first
MS1 sequence/CI implementation slice is described in [MS1 foundation](../docs/ms1-foundation.md);
full MS1 acceptance and function-level inventory remain open (see
[`MOD-task-register.tsv`](MOD-task-register.tsv)).

---

## Decision and scope

- **Priority:** Complete the P0 protein-infrastructure and minimal-governance
  milestones (`MS1`–`MS3`: `MOD-R01`–`R08`, offline CI in `MOD-R12`, and core
  governance contracts in `MOD-R14`/`R16`/`R17`/`R20`/`R25`) before scaling
  proposed discovery expansions (e.g., scaled `CYP736D` discovery, catalytic
  representation, and clan ML phylogeny in `proposals/NEXT-*`).
- **Preservation:** Existing reports, results, scripts, task IDs, and evidence
  tiers are unchanged by this proposal. During active script migration,
  preserve legacy entry points and output contracts until parity passes (or
  explicitly review and document any intentional change). Small independent
  audits and missing source retrievals may continue; do not start another
  monolithic pipeline.
- **Document ownership:** This file is the sole implementation roadmap. Root
  [`../AGENTS.md`](../AGENTS.md) owns operating guidance (imported by
  [`../CLAUDE.md`](../CLAUDE.md)); [`../docs/readme-claim-audit.md`](../docs/readme-claim-audit.md)
  owns the dated README claim audit (passes 1–3, `C1`–`C33`).
- **Design principle:** Research packages document *what* was investigated;
  `src/cyp_landscape/` implements *how*. Keep one maintained implementation per
  operation with explicit named scientific policies rather than forcing
  incompatible methods to agree.

---

## Target layout and migration crosswalk

Start small: create an installable package with only the modules consumed by
the first migrated workflow. Expand modules into subpackages only when concrete
consumers justify it. Do not create empty scaffold directories.

```text
AGENTS.md                     # canonical operating guidance
CLAUDE.md                     # imports AGENTS.md
README.md                     # current scientific synthesis and navigation
pyproject.toml                # package metadata, optional extras, tool config
uv.lock                       # reproducible Python dependency lock
src/cyp_landscape/
  sequence.py                 # FASTA, hashes, alignment, landmark mapping (stdlib-first)
  retrieval.py                # injectable transport, cache keys, source receipts
  search.py                   # hit records, adapters, discovery curves
  registry.py                 # canonical sequence/structure/reference records & aliases
  provenance.py               # input hashes, run receipts, comparison compatibility
  ...                         # phylogeny, structure, features, statistics as needed
analyses/                     # eventual domain grouping (only after src/ parity)
  heme_geometry/
  homolog_discovery/
  phylogenetics/
  catalytic_architecture/
  substrate_chemistry/
  chemotaxonomy/
  model_qualification/
registry/                     # canonical curated entities and alias crosswalks
config/                       # versioned method policies and panels
manifests/                    # source and artifact provenance
tests/                        # offline unit, regression, and differential parity tests
docs/                         # claim audits and architectural decisions
proposals/                    # research and implementation registers
.github/workflows/            # ordinary offline CI and opt-in integration
```

### Runtime and packaging rules (`pyproject.toml` vs. PEP 723)

- **Stdlib core vs. optional extras:** Keep `sequence.py` (FASTA, SHA-256,
  stdlib Gotoh), `retrieval.py`, and basic geometry stdlib-only so Phase I–II
  compatibility wrappers need zero third-party installs. Place `biopython`,
  `numpy`, `gemmi`, `pyhmmer`, and `pyfamsa` under optional extras in
  `pyproject.toml` (with OS/wheel markers where C extensions require Linux/macOS
  or explicit extras in CI).
- **PEP 723 isolation:** `uv run` executes scripts containing `# /// script`
  headers in an isolated environment that ignores root `pyproject.toml` and
  `uv.lock`. Migrated Phase III–V scripts must therefore either run through the
  root project (`uv run --project .` / console entry points) or drop inline
  `# /// script` headers once migrated; keep legacy wrappers runnable during
  transition.
- **Outputs and `.gitignore`:** Root scratch `/results/` and raw downloaded
  coordinates stay local and gitignored with a root-anchored `/results/` rule
  (never unanchored `results/`, which would hide retained `CYP71F/results/`,
  `NEXT-E/results/`, and `ORTH-3WAY/results/`).
- **External executables:** Pin non-Python tool versions (`hmmsearch`,
  `IQ-TREE2`, etc.) in manifests rather than assuming `uv.lock` captures them.

### Eventual domain crosswalk (not an immediate move authorization)

Keep legacy top-level paths until `src/cyp_landscape/` parity and reference
audits pass. When a domain move is authorized, separate the mechanical move PR
from any scientific change, record old-to-new paths and byte hashes, verify all
reproduction commands, and check for dangling links.

| Legacy location | Eventual primary owner / split |
|---|---|
| `STR-R01`, `STR-R02` | `heme_geometry`; density qualification evidence linked from `model_qualification` |
| `STR-R03` | `heme_geometry` (geometry/contacts); `model_qualification` (AF3 panel, templates, archives) |
| `MIN-R01/02`, `SEED-R01/02`, `PROFILE-R01` | `homolog_discovery`; canonical curated inputs/aliases in `registry/`; tests in `tests/` |
| `CYP71F` | `homolog_discovery` (retrieval, curves, HMMs); `phylogenetics` (MSA/tree/support) |
| `ORTH-3WAY` | `homolog_discovery` (ColabFold `mode=env` & `clustered_nr` adapters); alias/landmark evidence linked to `registry/` and `catalytic_architecture` |
| `ACT` | `catalytic_architecture`; curated atom map linked to `substrate_chemistry` / `registry/` |
| `NEXT-E` | `catalytic_architecture` (3Di/SRS, rice screen); `model_qualification` (ternary-panel QC) |
| `MECH` | `substrate_chemistry` (kinetics/curation); references/accessions in `registry/` |
| `ACT-BENCH`, `COFOLD` | `model_qualification`; heme/pocket observations linked from `heme_geometry` / `catalytic_architecture` |
| `NEXT-I-III` | `chemotaxonomy` (metabolites); `substrate_chemistry` (assays); `homolog_discovery` (sequence resources) |
| `LANDSCAPE` | `catalytic_architecture` (`B2` motifs, `D` structural comparisons); `homolog_discovery` (`C` resource audit) |
| `PHASE-V` | `model_qualification` (density/docking); `homolog_discovery` (reference targets, rice screen); `phylogenetics` (rice placement) |

---

## Interface contracts

- **Sequence records:** Store accession/version, source, taxon, original header,
  normalized sequence, full SHA-256, alias list, and retrieval provenance. Keep
  exact-sequence deduplication distinct from locus/orthology deduplication and
  preserve historical 12-char short hashes as display fields.
- **Alignment:** Require an explicit named scoring policy (`backend`, matrix,
  `open`/`extend` gaps, terminal-gap policy, and denominator). Return aligned
  strings, match count, ungapped residue-pair count, alignment-column count,
  both lengths, and coverage. Never label ungapped pair counts as gapped
  columns (`F25`) or mix incompatible gap policies.
- **QC and landmarks:** Report reason-coded exclusions and counts, keep
  full-length vs. fragment searches distinct, and verify K-helix `EXXR` in a
  mapped MSA context (`pyfamsa`) rather than an unrestricted regex.
- **Database retrieval:** Injectable transport, offline/cache-only mode, cache
  keys covering exact query bytes + request parameters + backend, HTTP status
  code, UTC retrieval date (distinct from replay date), response hash,
  truncation/cap flags, and explicit empty vs. failed states.
- **Search adapters (`CYP71F`, `PROFILE-R01`, `ORTH-3WAY`):** Emit a common
  typed hit schema while retaining raw outputs, backend build metadata (or
  explicit `"unexposed"`), self-hit policy, cap/bit-score floor, parse-rejection
  counts, and per-archive vs. deduplicated counts (never silently sum
  overlapping `UniRef + BFD/Env` archives, `F22`, or equate raw NCBI organism
  strings with biological species, `F23`). Keep missing HMM scores as `NA`,
  never biological negatives.
- **Phylogeny:** Fixed input IDs, MSA/trim policy, model, seed, rooting,
  support method, and saturation flags. Keep NJ and ML separate; never equate
  their support values.
- **Structure:** Explicit model/chain/residue/atom IDs, altloc/occupancy rules,
  units (`Å`, degrees), named superposition frame, heme atom ordering, and
  signed Fe displacement. Never pool incompatible frames (`STR-R02` vs.
  `LANDSCAPE/D` vs. `NEXT-E`).
- **Provenance and tiers:** Record config hash, input/output hashes, tool
  versions, command, seed, execution status, and evidence tier using
  [`../AGENTS.md`](../AGENTS.md)'s canonical tier list (`E1` experimental
  structure/density, `E2` direct assay [`E2_in_vivo`, `E2_partner`], `M2`
  computational model, `H` / `H_function` homology/phylogeny without assay).

---

## Migration sequence and milestones

Implementation uses one non-colliding milestone sequence (**`MS1`–`MS5`**) for
the active protein/structure refactor, plus clearly separated **deferred**
tracks (`chemistry`, `esp`, `convergence`) so there is no collision with
historical `Package A, B, I–XVI` names or evidence tiers. See
[`MOD-task-register.tsv`](MOD-task-register.tsv) for the full task table.

| Milestone / Track | Priority | Tasks | Goal & Exit Condition |
|---|---|---|---|
| **MS1 — Foundation & Offline CI** | `P0` | `MOD-R01`–`R04`, `MOD-R07` (init), `MOD-R12` (offline CI), `MOD-R14`, `MOD-R16`, `MOD-R17`, `MOD-R20`, `MOD-R21` (`completed`), `MOD-R25` (`completed`) | Function inventory; minimal `pyproject.toml` + `src/cyp_landscape/{sequence,retrieval,registry}`; root `/results/` ignore; offline GitHub Actions running `docs/readme_claim_audit_checks.py` (must exit 0) + `PROFILE-R01/tests` (`8` tests). Split into narrow PRs (inventory → package/CI/sequence → retrieval). |
| **MS2 — Homolog Discovery** | `P0` | `MOD-R05`, `MOD-R07` (expand), `MOD-R08`, `MOD-R18`, `MOD-R19` | Migrate `CYP71F` Package VIII and `ORTH-3WAY` stages behind legacy-compatible wrappers; compare `PROFILE-R01` CLI HMMER vs. `pyhmmer` under matched inputs; add measurement-compatibility guards and gate-specific assertions for every `G01`–`G03`/`G11`–`G12` baseline value. |
| **MS3 — Phylogeny** | `P0` | `MOD-R06`, `MOD-R07` (expand) | Extract shared Kimura-NJ + bootstrap logic across `CYP71F` and `PHASE-V/rice_cyp84_placement_nj.py` with offline MSA replay gates (`MOD-G05`, `MOD-G05b`); add versioned ML (`IQ-TREE2`) adapter separately. |
| **MS4 — Structure & Features** | `P1` | `MOD-R09`, `MOD-R10`, `MOD-R07` (expand) | Extract `STR-R01`/`R02`/`R03`/`LANDSCAPE/D`/`NEXT-E` mmCIF parsing, named superposition frames, and SRS/3Di/contact extractors. |
| **MS5 — Statistics, CI Polish & Deprecation** | `P1` | `MOD-R11`, `MOD-R12` (opt-in integration), `MOD-R13`, `MOD-R15`, `MOD-R22`–`R24` | Shared rank/resampling tests (`MOD-G13`), opt-in integration CI, architecture dependency guard once modules exist, and deprecation of duplicate scripts only after verified parity. |
| **Deferred — Chemistry / ESP / Convergence** | `P2` (unscheduled) | `CHEM-INF-R01`–`R12`, `ESP-CYP-R01`–`R09` | Not authorized for implementation until `MS1`–`MS3` succeed and a chemical workflow is explicitly approved (see deferred scope below). |

Each implementation PR keeps a narrow diff, tests, a legacy-to-new entry-point
crosswalk, explicit deviations (if any), and reproducible commands. Separate
refactor-only PRs from scientific corrections.

---

## Gates, parity classes, and P0 exit

See [`MOD-regression-register.tsv`](MOD-regression-register.tsv) for all 15
baseline gates (`MOD-G00`–`MOD-G13`, including `MOD-G05b`) and
[`MOD-duplication-audit.tsv`](MOD-duplication-audit.tsv) for the targeted
duplication inventory.

To avoid deadlocking deprecation on unarchived live-API inputs, every gate is
assigned one of three **replay classes**:
1. **`offline_committed`:** All inputs required for replay are committed in Git
   and run with the network disabled (`MOD-G00` audited README claims + unit
   tests, `MOD-G05` `CYP71F` NJ from committed MSA, `MOD-G05b` `PHASE-V` NJ
   from committed MSA, `MOD-G10` synthetic edge-case fixtures, and `MOD-G13`
   `STR-R02` rank-test statistics from committed atlas CSV).
2. **`refetchable_public`:** Immutable public coordinates/validation XMLs
   (`RCSB`/`wwPDB`) cached locally with checksums (`MOD-G07` `STR-R02` atlas).
3. **`mutable_live_differential`:** Original raw inputs (live UniProt/NCBI
   queries, 8 unrecovered HMM seed sequences in `MOD-G04`, 204 rice sequences
   in `MOD-G06`, AF3/AFDB coordinates in `MOD-G08`/`G09`, and ColabFold A3M
   tarballs in `MOD-G11`/`G12`) are not committed in Git. Parity is established
   by: (i) dedicated gate-specific table assertions in `MOD-R07` (note:
   `MOD-G00` only guards the subset of figures asserted by
   `docs/readme_claim_audit_checks.py` and does not yet cover all frozen values
   in `G01`–`G03` or `KAJ6813203.1` in `G12`) + deterministic synthetic fixtures
   (`MOD-G10`), **and** (ii) side-by-side differential execution of the legacy
   script vs. the `src/cyp_landscape` implementation on a freshly captured,
   checksum-pinned snapshot (documenting upstream database drift separately
   from code parity).

**P0 exit (`MS1`–`MS3`):** Passing offline CI (`MOD-G00` + unit/synthetic
tests), reusable `sequence`/`retrieval`/`search`/`phylogeny` primitives,
config-driven CLI for homolog discovery, offline MSA replay on `MOD-G05`/
`MOD-G05b`, gate-specific assertions + differential-parity evidence on
`CYP71F` and `ORTH-3WAY`, and zero unexplained scientific discrepancies.

---

## Deferred scope: chemical standardization and substrate electronics (`P2`)

No RDKit, ChEMBL, or quantum-ESP code exists in the repository today. The
`CHEM-INF-R01`–`R12` and `ESP-CYP-R01`–`R09` rows in
[`MOD-task-register.tsv`](MOD-task-register.tsv) are retained as a **deferred
(`P2`) design backlog** rather than P0 blockers:

- **Public standards:** ChEMBL structure pipeline (`doi:10.1186/s13321-020-00456-1`),
  PubChem (`doi:10.1186/s13321-018-0293-8`), wwPDB CCD
  (`doi:10.1093/bioinformatics/btu789`), Rhea (`doi:10.1093/nar/gkab1016`),
  EnzymeMap (`doi:10.1039/D3SC02048G`), EnzymeML
  (`doi:10.1038/s41592-022-01763-1`), and LinkML
  (`doi:10.1093/gigascience/giaf152`; evaluate, do not mandate).
- **Chemical data hygiene:** Separate molecular entity, exact microstate/graph,
  material/mixture, geometry, and assay observation; use versioned,
  non-destructive standardization; keep racemates distinct from unspecified
  stereochemistry; use public or synthetic fixtures only.
- **Substrate ESP (`ESP-CYP`):** Any future electrostatic-potential (ESP)
  analysis must consume validated structures through an external, version- and
  license-pinned ESP tool, freeze sites/conformer sampling/enantiomer mirror
  controls before running a matched naringenin/liquiritigenin pilot, and treat
  ground-state ESP as exploratory (never catalytic proof).
