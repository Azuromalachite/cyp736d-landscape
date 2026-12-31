# HEME-RCA | Why are the hosted Fe–Sγ distances so long?

**Status — causal attribution on HOLD.** This is a retrospective, descriptive audit of
existing E1 structural data and M2 predictions. The threshold hypothesis (H) was
identified after inspecting the distances. The follow-up below is prospective.
There is no new inference, kinetic evidence, docking admission or mechanism verdict.

## Reproduce offline

From the repository root with Python 3.10+ and the standard library:

~~~sh
python3 -IBS -X utf8 -m unittest discover -s tests -p test_heme_rca.py -v
python3 -IBS -X utf8 tools/heme_rca.py > /tmp/heme_rca.json
cmp /tmp/heme_rca.json docs/heme_rca.json
~~~

[Audit data](heme_rca.json) records LF-normalized input hashes. Default replay uses
recorded source parameters. To independently extract them, append
~~~
--boltz-root /path/to/pinned/checkout
~~~
to the audit command. This verifies three source digests and reads syntax trees
without importing the model. Output should remain identical. The optional private
archive and receipt modes below produce different output. Keep it outside Git.

## RCA01–02 | Conditional mechanism

Public Boltz revision b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc, under src/boltz:

- data/const.py assigns Fe 2.05 Å and S 1.80 Å (atomic numbers 26 and 16,
  array indexed from hydrogen).
- model/potentials/potentials.py defines the overlap lower bound as the sum
  times one minus the buffer. With 0.225, this gives **2.98375 Å**.
  The generic connection potential separately uses a 2.0 Å upper bound.
- main.py defaults the public CLI steering flag to false. The overlap term
  is constructed with resampling or physical guidance enabled. Both have
  time-dependent weights. Eligibility does not imply nonzero force, and
  the soft penalty provides no guaranteed floor.

The CPU truth table mirrors the pair mask for two unpadded, distinct,
unconnected multi-atom chains. The single-ion exemption does not cover
iron embedded in a 43-atom HEM chain. An explicit connection masks the
whole chain pair and can introduce a different potential. Adding one
would confound a test of the overlap term alone. There is no evidence here
that the hosted implementation or its configuration matched this source.

## RCA03–04 | Identity and missing evidence

[Eight hosted summaries](../COFOLD/boltz21_8panel_summary.json) and the
[second panel](../NEXT-E/results/boltz21_rice_fu04_summary.json) contribute
15 records. Four repeated prediction IDs agree on cysteine and Fe–Sγ,
C2–Fe and C3–Fe distances. There are ten ternary predictions plus one
heme-only prediction. The [published setup](../COFOLD/boltz21_8panel_report.md)
describes one sample per complex in the first panel. Inspect each original
job independently. Missing switches remain unknown, including when the
caller omitted a default. None of these summaries records effective steering.

Optional recovery modes use external directories, fail on partial panels
and never call a provider.

- **--receipts DIR** expects each prediction ID with suffixes .request.json,
  .response.json and .metadata.json. The sidecar contains prediction_id,
  model (boltz-2.1), request_sha256 and response_sha256 of exact files.
  Optional use_potentials, fk_steering and physical_guidance_update must be
  booleans or "unknown". The checker verifies byte consistency only. A reviewer
  must match the response ID and inspect provider provenance, effective
  defaults, connectivity, processing and model build. Do not infer settings
  from request omission. Never publish private records or credentials.
- **--archives DIR** expects one original prediction-ID .cif per model.
  Uses the [STR-R01 reader](../STR-R01/audit_str_r01.py) on single-model,
  one-row-per-atom exports. Requires one HEM Fe, full occupancy, no alternate
  Fe or candidate sulfur sites and a unique closest chain A cysteine matching
  the expected label sequence number. Recomputes Cartesian Euclidean distance
  with 0.001 Å tolerance and records raw digests. Check raw IDs against the
  provider manifest and independently parse with a second reader before
  interpreting. Missing, ambiguous or unsupported exports require review.

The committed run has neither source job records nor raw coordinates.
Only synthetic files exercised these two paths. BcIFS heme-only minus WT
(2S) is +0.013 Å. Persistence without substrate weakens a substrate-only
explanation but does not establish causality.

## RCA05 | Matched distance definition

All comparisons use direct Fe–Sγ distances in Å. No alignment or tilt
comparison enters the audit.

| Evidence | Unit | n | Median | Range |
|---|---|---:|---:|---:|
| E1 [atlas](../STR-R02/str_r02_heme_atlas.csv) | all chains | 511 | 2.339 | 2.041–2.956 |
| E1 background | best resolution per UniProt, excluding 8E83 | 159 | 2.342 | 2.041–2.803 |
| M2 [AF3](../STR-R03/af3_heme_panel_metrics.csv) | heme-only samples | 55 | 2.218 | 2.119–2.365 |
| M2 hosted Boltz | unique predictions | 11 | 3.035 | 3.006–3.059 |

PDB ties use ascending entry and chain. AF3 has five samples per job with
one seed per job. All 11 jobs retrieved 5YLW, 6VBY and 6B82, none retrieved
8E83. The 11 hosted values exceed the conditional threshold by 0.02225 to
0.07525 Å. Zero atlas chains exceed it. These are selected, dependent
panels with different inputs. No significance test or model ranking follows.

## RCA06 | How much does the conclusion depend on Fe position?

For fixed ligand coordinates each radius changes by at most the Fe
displacement d. The C2 minus C3 radius difference changes by at most 2d.
Allow another 0.001 Å for two rounded radii. The original ordering is
guaranteed for 8, 6 and 3 of 10 ternary cases at d = 0.1, 0.2 and 0.4 Å.
An inconclusive bound does not predict reversal or identify the nearest
atom among all ligand atoms.

For [WT geometry](../COFOLD/bcifs_wt_geometry_qc.json) alone, take positive
displacement toward the distal face along the N4 normal. Subtract Fe's
signed height from each atom height to get z, then evaluate
sqrt(r² − 2 z d + d²). The C2 minus C3 gap remains positive at all five
sampled displacements, 0.6692 to 0.7871 Å. This file gives C2 at 5.059 Å
and the panel summary gives 5.060 Å. Keep each calculation within its own
export. These are rigid sensitivity scenarios, with no relaxation or
correction of the structures and no inference about catalysis.

## RCA07 | Experimental controls

Join [coordinate QC](../ACT-BENCH/bench_r01_audit.json) to
[density decisions](../PHASE-V/density.tsv) by PDB and chain, checking
distance agreement. Use 2CPP/A for setup only. Candidates remain 6A15/A,
2VE3/B and 3G5H/A. Keep 2VE3/A for sensitivity, 8X3E/A (RSCC 0.485)
and both 8E83 chains for stress tests only. No candidate is newly admitted.
The density record supersedes the earlier choice of primary chain.

## RCA08 | Prospective falsification protocol

1. Freeze source, weights, configuration, input and output digests and the
   complete seed list before looking at new results. Preserve all failed
   attempts. First resolve the original jobs and remeasure all 11 archives.
   If archived coordinates disagree, investigate extraction and export first.
2. Establish whether the actual implementation constructed the term, selected
   Fe and S on the relevant step, assigned a nonzero weight and applied an
   update or changed sample selection. If absent, exclude this direct mechanism
   for that run. An unknown hosted configuration keeps attribution on HOLD.
3. For a separately authorized matched replay, record pre-update, post-update,
   selected and exported distances, pair mask and weights. Compare identical
   initial states with only the proposed term varied, holding other potentials,
   connectivity and sample selection policy fixed. Separate changes to sample
   selection from coordinate changes. A global steering toggle alone cannot
   identify the responsible term.
4. Report every paired difference and the fraction of valid pairs. Require
   reproducible movement away from short contacts on eligible active steps
   and attenuation when isolated, without the same change in excluded controls.
   If already elongated before steering and insensitive to the intervention,
   prioritize learned geometry or input representation. If only the exported
   values change, prioritize postprocessing. Inconsistent outcomes stay open.
5. Local evidence applies to the tested build only. Preserve holdout separation,
   verify unaffected geometry and make no hosted claim without matching evidence.
   Do not initialize MD from the flagged structures.

Literature context: Krest et al., Nature Chemistry (2015), archived under
PMCID PMC4580274, distinguishes ferric and Compound I Fe–S geometry.
Lepikhov and Nunes-Alves, J. Chem. Inf. Model. (2026), PMID 43124558,
distinguish active-site localization from substrate pose accuracy. Neither
study tests this hosted implementation.
