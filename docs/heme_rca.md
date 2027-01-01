# HEME-RCA | Why are the hosted Fe–Sγ distances so long?

**Status — causal attribution on HOLD.** This is a retrospective, descriptive audit of
existing `E1` structural data and `M2` computational predictions. The Boltz
`VDWOverlapPotential` software-mechanism hypothesis was identified post hoc after
inspecting the elongated `Fe–Sγ` distances; it is distinct from the repository's closed
homology/phylogeny evidence tier (`H` in `AGENTS.md`). The follow-up in RCA08 is
prospective. There is no new inference, kinetic evidence, docking admission, or
mechanism verdict.

**Prior exploration disclosure ([lanes and promotion](lanes-and-promotion.md)):**
This promoted audit packages and re-verifies surviving findings from prior exploratory
rounds in `COFOLD/` ([`boltz21_8panel_summary.json`](../COFOLD/boltz21_8panel_summary.json),
[`bcifs_wt_geometry_qc.json`](../COFOLD/bcifs_wt_geometry_qc.json),
[`boltz21_8panel_report.md`](../COFOLD/boltz21_8panel_report.md)),
`NEXT-E/` ([`boltz21_rice_fu04_summary.json`](../NEXT-E/results/boltz21_rice_fu04_summary.json),
[`NEXT-E/README.md`](../NEXT-E/README.md)), `STR-R02/`, `STR-R03/`, `ACT-BENCH/`, and
`PHASE-V/`. Evidence tiers remain strictly `E1` (experimental structures/density) and
`M2` (computational models, never catalytic proof); no `E2` biochemical assay or `H`
phylogenetic claim is added here. See also [ADR-02](decisions.md#adr-02--known-model-artefacts-never-present-as-catalytic-findings).

## Reproduce offline

From the repository root with Python 3.10+ and the standard library ([`tools/heme_rca.py`](../tools/heme_rca.py)):

~~~sh
python3 -IBS -X utf8 tools/heme_rca.py --self-test
python3 -IBS -X utf8 -m unittest discover -s tests -p test_heme_rca.py -v
python3 -IBS -X utf8 tools/heme_rca.py --out-json /tmp/heme_rca.json
cmp /tmp/heme_rca.json docs/heme_rca.json
~~~

[Audit data](heme_rca.json) records LF-normalized input hashes and is written with pure
UTF-8 LF bytes via `--out-json`. Default replay uses recorded source parameters. To
independently extract them, append
~~~
--boltz-root /path/to/pinned/checkout
~~~
to the audit command. This verifies three source digests and parses ASTs for
`data/const.py`, `model/potentials/potentials.py`, and `main.py` without importing the
model (checking radii, potential buffers, duplicate calls, `BoltzSteeringParams` defaults,
and the Click `--use_potentials` / `predict()` default). Output remains byte-identical.
The optional private archive and receipt modes below produce different output; keep
private inputs and outputs outside Git.

## RCA01–02 | Conditional software mechanism

Public Boltz revision `b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc`, under `src/boltz`:

- `data/const.py` assigns `Fe = 2.05 Å` and `S = 1.80 Å` (atomic numbers 26 and 16,
  zero-indexed from hydrogen at `vdw_radii[25]` and `vdw_radii[15]`).
- `model/potentials/potentials.py` defines the `VDWOverlapPotential` lower bound as
  `(r_Fe + r_S) * (1 - buffer)`. With `buffer = 0.225`, this gives **2.98375 Å**.
  Its schedule is active only during late denoising: `guidance_weight = 0.125` every
  `5` steps (`guidance_interval = 5`) for `steering_t <= 0.4` (`0.0` for `t > 0.4`),
  and `resampling_weight = 0.01` for `steering_t <= 0.6` (`0.0` for `t > 0.6`).
- `ConnectionsPotential` separately enforces an upper bound of **2.0 Å**
  (`buffer = 2.0`, `guidance_interval = 1`). Because `2.0 Å` sits `0.342 Å` below the
  non-redundant `E1` P450 median (`2.342 Å`) and below the `E1` minimum (`2.041 Å`),
  adding an explicit covalent bond via `ConnectionsPotential` risks over-compressing
  `Fe–Sγ` while masking the entire chain pair from `VDWOverlapPotential`.
- `main.py` defaults `--use_potentials`, `BoltzSteeringParams.fk_steering`, and
  `BoltzSteeringParams.physical_guidance_update` all to `False` (all three extracted
  and checked from `main.py` AST by `--boltz-root`). The overlap term is constructed
  when either resampling (`fk_steering`) or physical guidance is enabled. Eligibility
  does not imply nonzero force on every step, and the soft penalty provides no hard floor.

The CPU truth table mirrors the pair mask for two unpadded, distinct, unconnected
multi-atom chains (`chain_size > 1`). The single-ion exemption (`single_ion_mask = chain_sizes > 1`)
does not cover iron embedded in a 43-atom `HEM` chain. An explicit connection masks the
whole chain pair and introduces `ConnectionsPotential`, confounding a test of the
overlap term alone. There is no evidence here that the hosted implementation or its
runtime configuration matched this public source.

## RCA03–04 | Identity and missing evidence

[Eight hosted summaries](../COFOLD/boltz21_8panel_summary.json) and the
[second panel](../NEXT-E/results/boltz21_rice_fu04_summary.json) contribute
15 records. Four repeated prediction IDs agree on cysteine identity and `Fe–Sγ`,
`C2–Fe`, and `C3–Fe` distances. There are ten ternary predictions plus one
heme-only prediction (`11` unique predictions). The
[published setup](../COFOLD/boltz21_8panel_report.md) describes one sample per
complex in the first panel. Inspect each original job independently. Missing
switches remain `"unknown"`, including when the caller omitted a default. None
of these summaries records effective steering, explicit bonds, or postprocessing.

Optional recovery modes use external directories, fail on partial panels, and
never call a provider:

- **`--receipts DIR`** expects each prediction ID with suffixes `.request.json`,
  `.response.json`, and `.metadata.json`. The sidecar must be a JSON object
  containing `prediction_id`, `model` (`boltz-2.1`), `request_sha256`, and
  `response_sha256` matching exact file bytes, with unique request and response
  digests across the panel. Optional `use_potentials`, `fk_steering`, and
  `physical_guidance_update` must be booleans or `"unknown"`; optional `bonds`
  must be a boolean, list, or `"unknown"`; optional `postprocessing` must be a
  boolean or non-empty string (`"unknown"` default). The checker verifies byte
  consistency only. A reviewer must match response IDs and inspect provider
  provenance, effective defaults, connectivity, processing, and model build.
  Do not infer settings from request omission. Never publish private records or
  credentials.
- **`--archives DIR`** expects one original prediction-ID `.cif` per model with
  unique file digests. Uses a strict built-in standard-library STAR/mmCIF
  `_atom_site` parser requiring one `data_` block, one `_atom_site` loop, exact
  per-row column count (handling spaces, tabs, quotes, and `#` comments), zero
  stray `ATOM`/`HETATM` rows, single model (`pdbx_PDB_model_num = 1`), no
  alternate locations, full occupancy (`1.0`), `HETATM` on a single `HEM`
  residue with one `FE` atom, and `ATOM` on `CYS SG` sites searched across all
  chains (requiring a unique closest `CYS SG` on a non-`HEM` chain matching the
  expected `label_seq_id`). Recomputes Cartesian Euclidean distance within
  `0.001 Å` tolerance and records raw SHA-256 digests. Because `--archives` is a
  local single-reader check, `RCA08["missing"]` retains `"independent raw replay"`
  until raw IDs are checked against the provider manifest and re-parsed with an
  independent second reader.

The committed run has neither source job records nor raw coordinates. Only
synthetic fixtures exercised these two paths. `BcIFS` heme-only minus WT `(2S)`
is `+0.013 Å`. Persistence without substrate weakens a substrate-only explanation
but does not establish causality.

## RCA05 | Matched distance definition

All comparisons use direct Cartesian `Fe–Sγ` distances in Å. No alignment or
tilt comparison enters the audit.

| Evidence | Unit | n | Median | Range |
|---|---|---:|---:|---:|
| `E1` [atlas](../STR-R02/str_r02_heme_atlas.csv) | all chains | 511 | 2.339 | 2.041–2.956 |
| `E1` background | best resolution per UniProt, excluding `8E83` | 159 | 2.342 | 2.041–2.803 |
| `M2` [AF3](../STR-R03/af3_heme_panel_metrics.csv) | heme-only samples | 55 | 2.218 | 2.119–2.365 |
| `M2` hosted Boltz | unique predictions | 11 | 3.035 | 3.006–3.059 |

PDB ties use ascending entry and chain. AF3 has five samples per job with one
seed per job. All 11 jobs retrieved `5YLW`, `6VBY`, and `6B82` in
`template_1..template_4`; none retrieved `8E83`
([`STR-R03/template_manifest.tsv`](../STR-R03/template_manifest.tsv)). The 11
hosted Boltz values exceed the conditional `2.98375 Å` boundary by `0.02225` to
`0.07525 Å` (median excess `+0.05125 Å`, median `+0.693 Å` above the non-redundant
`E1` median `2.342 Å`). Zero atlas chains exceed it. These are selected,
dependent panels with different inputs; no significance test or model ranking follows.

## RCA06 | How much does the conclusion depend on Fe position?

For fixed ligand coordinates each radius changes by at most the Fe displacement
`d`. The `C2` minus `C3` radius difference changes by at most `2d`. Allow another
`0.001 Å` for two rounded radii. Across the 10 ternary models:

- At `d = 0.1` and `0.2 Å`, the original `C2` vs. `C3` ordering is guaranteed for
  **8/10** and **6/10** cases.
- At `d = 0.4 Å` (the Fe out-of-plane / Fe-OOP displacement scale, `~0.22–0.27 Å`
  distal OOP in Boltz vs. proximal OOP in canonical P450s), guaranteed ordering
  drops to **3/10** cases.
- At `d = 0.7 Å` (the actual `+0.693 Å` median `Fe–Sγ` elongation scale),
  guaranteed fixed-ligand ordering collapses to **1/10** (`bcifs_l391a_hem_2s_nar`
  only).

An inconclusive bound does not predict reversal or identify the nearest atom
among all ligand atoms.

For [WT geometry](../COFOLD/bcifs_wt_geometry_qc.json) alone, take positive
displacement (`d > 0`) toward the distal face along the `N4` normal and negative
displacement (`d < 0`) as proximal restoration back toward `Cys Sγ`. Subtract
Fe's signed height from each atom height to get `z`, then evaluate
`sqrt(r² − 2 z d + d²)`. Across all seven sampled displacements (`-0.7, -0.4,
-0.2, 0, +0.2, +0.4, +0.7 Å`), the WT `C2 − C3` gap remains positive, ranging
from **0.6296 Å** (at `d = -0.7 Å` proximal restoration) through **0.7260 Å**
(`d = 0`) to **0.8354 Å** (`d = +0.7 Å` distal shift). This file gives `C2` at
`5.059 Å` while the panel summary gives `5.060 Å`; keep each calculation within
its own export. These are rigid sensitivity scenarios, with no relaxation or
correction of the structures and no inference about catalysis.

## RCA07 | Experimental controls

Join [coordinate QC](../ACT-BENCH/bench_r01_audit.json) (`6` entries, `8` chains)
to [density decisions](../PHASE-V/density.tsv) (`9` rows) by PDB and chain,
checking exact `Fe–Sγ` and ligand `ccd` agreement as well as enzyme/ligand
identity. The density record supersedes earlier primary-chain labels; ligand
correlation is recorded explicitly as `ligand_rscc` (so `"NA"` on apo `8E83`
denotes absence of a substrate ligand rather than missing heme density):

- **Setup control:** `2CPP/A` (`development`, `CAM`, `ligand_rscc = NA`).
- **Density-only excluded row (9th row of `PHASE-V/density.tsv`, absent from `ACT-BENCH`):**
  `2H7Q/A` (`development_coordination_only`, imidazole `IMD`, partial occupancy
  `0.72`, `ligand_rscc = 0.921`, `Fe–Sγ = 2.315 Å`), explicitly accounted for in
  `RCA07["density_only_excluded"]`.
- **Holdout candidates:** `6A15/A` (`CLR`, `ligand_rscc = 0.973`), `2VE3/B`
  (`REA`, `ligand_rscc = 0.989`), and `3G5H/A` (`YTT`, `ligand_rscc = 0.987`) —
  with an **explicit upstream metadata conflict on `3G5H/A`**:
  `ACT-BENCH/bench_r01_audit.json` identifies `3G5H` as `Mycobacterium CYP121A1`
  with ligand `cyclo(L-Tyr-L-Tyr)` (`YTT`), whereas `PHASE-V/density.tsv` line 8
  mislabels `3G5H` as `CYP107H1 (P450BioI)` / `tetradecanoic acid (substrate)`
  next to `ccd = YTT`. `tools/heme_rca.py` flags `3G5H/A` under
  `annotation_conflict` rather than silently certifying it; reconcile upstream
  `PHASE-V/density.tsv` metadata before admitting `3G5H/A` to any live benchmark.
- **Sensitivity / stress controls:** Keep `2VE3/A` (`holdout_sensitivity_chain`,
  `Fe–Sγ = 2.559 Å`) for sensitivity, and `8X3E/A` (`ligand_rscc = 0.485`) plus
  both `8E83` chains (`ligand_rscc = NA`, apo) for stress tests only. No candidate
  is newly admitted.

## RCA08 | Prospective falsification protocol

1. **Pre-registration & raw recovery:** Freeze source revision, weights, full
   configuration, input/output digests, and the complete seed list (`n >= 5`
   independent seeds per arm across all matched complexes) before inspecting new
   outputs. Preserve all failed attempts. First resolve the original hosted job
   records and independently remeasure all 11 archived `.cif` files with a second
   parser verified against the provider manifest. If archived coordinates disagree
   with committed summaries, investigate extraction and export first.
2. **Activation check:** Establish whether the tested build constructed
   `VDWOverlapPotential`, selected the `(HEM.FE, CYS.SG)` pair on active steps
   (`steering_t <= 0.4` for guidance or `<= 0.6` for resampling), assigned a
   nonzero weight, and applied a coordinate update or altered particle selection.
   If absent, exclude this direct mechanism for that build. An unknown hosted
   configuration keeps hosted attribution on `HOLD`.
3. **Pair-masked ablation & RNG control (no global toggle confound):** On a
   separately authorized matched local replay, record pre-update, post-update,
   selected, and exported `Fe–Sγ` distances, pair masks, and weights. Perform a
   **targeted `(HEM.FE, CYS.SG)` pair-masked ablation** inside `VDWOverlapPotential`
   (masking only that atom pair while keeping all other atom pairs, all other
   potentials, and explicit connectivity identical) rather than toggling
   `VDWOverlapPotential` or `--use_potentials` globally. To control for
   `fk_steering` particle-multiplicity RNG coupling, hold `num_particles` and
   per-particle random streams strictly identical between active resampling and
   `resampling_weight = 0` arms, separating sample selection from gradient
   coordinate updates.
4. **Excluded negative control & quantitative pass/fail thresholds:** Include a
   concrete excluded control with `chain_size == 1` — a single-atom metal ion
   (e.g., standalone `FE` or `ZN` ion coordinated to `CYS SG`, where
   `single_ion_mask = False` excludes the pair from `VDWOverlapPotential`).
   Report every paired difference across all `n >= 5` seeds and the fraction of
   valid pairs. **Causal support requires:**
   - paired median `Fe–Sγ` contraction of `>= 0.25 Å` when masking `(HEM.FE, CYS.SG)`
     with `>= 4/5` seeds (or `>= 80%` for larger `n`) shifting in the predicted
     direction on eligible active steps; and
   - no comparable shift (`|median paired shift| < 0.05 Å`) in the `chain_size == 1`
     excluded metal-ion control.
   If `Fe–Sγ` is already elongated prior to active steering steps and insensitive
   to `(HEM.FE, CYS.SG)` pair masking (`|median shift| < 0.05 Å`), falsify the
   `VDWOverlapPotential` attribution and prioritize learned geometry or input
   representation. If only exported coordinates shift, prioritize postprocessing.
   Inconsistent or underpowered outcomes remain on `HOLD`.
5. **Scope boundary:** Local evidence applies strictly to the tested build and
   configuration. Preserve holdout separation, verify unaffected pocket geometry,
   and make no hosted-API claim without matching hosted provenance. Do not
   initialize MD from the flagged Boltz-2.1 structures.

## Literature context

- Krest et al., *Nature Chemistry* **7**, 696–702 (2015),
  [doi:10.1038/nchem.2306](https://doi.org/10.1038/nchem.2306) (`PMCID: PMC4580274`),
  distinguishes ferric and Compound I `Fe–S` geometry.
- Lepikhov & Nunes-Alves, *J. Chem. Inf. Model.* (2026),
  [doi:10.1021/acs.jcim.6c03068](https://doi.org/10.1021/acs.jcim.6c03068) (`PMID: 43124558`),
  distinguishes active-site localization from substrate pose accuracy.

Neither study tests this hosted Boltz-2.1 implementation.
