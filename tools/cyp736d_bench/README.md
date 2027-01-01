# CYP736D paired performance and pose agreement pilot

Can an optimized ColabFold CUDA Boltz-2 build preserve the reference build's resting-state pose calls on the same inputs while reducing elapsed time? This is a local ternary co-folding comparison. An AF2 monomer prediction cannot substitute for a ternary model.

## CPU replay (M2)

The [hosted panel](../../COFOLD/boltz21_8panel_report.md) supplied one Boltz-2.1 model per case. The [baseline](baseline.json) records expected and observed CIP, closest ligand atom to Fe, C3–Fe, C2–Fe and Fe–Sγ in Å, then clash count below 2 Å. Source revision a5aa38fb2a0c1a25cafec406c7a9c106043f5e86. The script checks the parsed summary digest.

| Case | Nearest atom | C3–Fe (Å) | C2–Fe (Å) |
|---|---|---:|---:|
| BcIFS WT (2S) | C3 | 4.333 | 5.060 |
| BcIFS (2R) | C3 | 3.947 | 5.022 |
| L391A | C3 | 4.193 | 5.708 |
| V326A | C2 | 4.347 | 4.216 |
| D322A | C3 | 4.342 | 5.727 |
| MtCYP93C20 | C2 | 4.985 | 4.672 |
| GeCYP93C2 | C3 | 4.180 | 4.270 |
| SaCYP736A107 | C6 | 7.913 | 8.139 |

All eight match intended stereochemistry and report zero clashes. Fe–Sγ spans 3.022–3.046 Å, a known elongation in these models. The 0.090 Å C2/C3 gap in GeCYP93C2 shows why exact atom changes deserve inspection. These summaries provide context only. Local agreement, speed and failure rates are pending. No experimental structures are admitted, and these poses cannot establish activity, mutant effects or reaction specificity.

## Reproduce from the repository root

Python 3.10+ standard library and Git. Use a fresh checkout with the reviewed commit at HEAD. The POSIX runner test uses a synthetic Python exporter. No network or prediction is involved in these checks.

```sh
B=tools/cyp736d_bench
python3 "$B/benchmark.py" | diff - "$B/baseline.json"
python3 -m unittest discover -s "$B" -v
python3 "$B/benchmark.py" --plan > /tmp/cyp-plan.json
```

## Freeze before measurement

Use the same hardware, model weights, template policy, local MSA cache, ligand definitions, atom mapping, sampling settings and extraction code for both arms. Freeze one sample per seed and allow only the declared build change. Record versions and hashes of all dependencies. Check exact constructs, both stereoisomers, HEM and ligand support before timing. Stop if inputs cannot be matched. The hosted MSA is not assumed recoverable.

Use a local directory containing distinct executables reference and candidate plus one CASE.json manifest per baseline key. Each manifest must pin the sequence, MSA, ligand identity and stereochemistry, settings, mapping, weights and templates by content or digest. The runner hashes the manifest itself. The operator must verify referenced assets. Provide a reviewed local executable adapter with positional arguments BINARY MANIFEST SEED OUTPUT_DIR. It must run synchronously, verify assets, synchronize device completion, export the model and derive metrics from that model. The adapter depends on the installed build and is not included. Return 42 only for confirmed OOM. Other nonzero exits are failures. Never copy hosted metrics into live receipts.

Write metrics.json in OUTPUT_DIR with fe_sg_A, axial_cys, cip_3D, closest_atom_to_Fe, C3_to_Fe_A, C2_to_Fe_A, clashes_lt2A and atom_to_Fe_A using the [source summary](../../COFOLD/boltz21_8panel_summary.json) conventions flattened into one object. Use the mapped naringenin heavy atoms on the same copy, Euclidean distances to resting Fe, 3D CIP at C2, full-length Cys numbering and the same clash definition. Validate the extractor against known coordinates first. Unresolved mapping or clash definitions block comparison.

```sh
python3 "$B/archive_check.py" "$ARCHIVES" "$ADAPTER"
python3 "$B/run_pairs.py" "$INPUT" "$ADAPTER" "$OUT" --archives "$ARCHIVES" --timeout "$LIMIT_S" --preflight-only > "$REVIEW_JSON"
# After independent review, set PIN to the approved preflight_sha256.
python3 "$B/run_pairs.py" "$INPUT" "$ADAPTER" "$OUT" --archives "$ARCHIVES" --timeout "$LIMIT_S" --expected-pin "$PIN" > "$REPORT"
python3 "$B/benchmark.py" --score "$OUT/attempts.json" --expected-pin "$PIN" > "$RESCORE"
diff "$RESCORE" "$REPORT"
```

Set paths outside Git, a fresh OUT and a common timeout in seconds. Time a fresh adapter process through metrics export with cached inputs, including startup and I/O. Exclude remote search, installation and initial asset preparation. No concurrent jobs. Four paired seeds (101–104) per case balance order AB, BA, BA, AB. Preserve every failure. A timeout stops the run for worker cleanup and leaves an incomplete receipt. Retain it separately and disclose any restart.

## Adapter contract for the paired pilot

The replay of the hosted summary is unchanged. Live receipts require additional coordinate-derived information that cannot be reconstructed from the eight summaries. Retire old receipt fixtures before running.

- Supply atom_to_Fe_A as an object containing exactly 20 heavy-atom distances in Å from the same mapped ligand copy to the same Fe. Use C2 through C10 (C9 and C10 denote the two fused carbons), C1p through C6p, O1, O4, O5, O7 and O4p. Map by chemical identity, including the ring oxygen O1 and carbonyl oxygen O4. Document the source atom crosswalk. Export C2_to_Fe_A and C3_to_Fe_A directly from that object without independent rounding. The declared nearest atom must attain its minimum. Treat a gap of 0.001 Å or less between the two shortest distances as ambiguous.
- The adapter SHA-256 must be the same across all attempts. Input hashes must be stable per case and executable hashes per arm. Record returncode 0 for valid completion or 0 with invalid_metrics true and status failed for an invalid export. Reserve 42 for OOM, other nonzero codes for failed and null for a timeout. Launch failures and timeouts stop collection and preserve partial receipts. Never score a partial schedule. Hash consistency cannot prove the adapter actually used the assets or seeds. Independently check its logs and output provenance.

## Offline coordinate verification before timing

Set ARCHIVES to a local directory outside Git. For each of the eight baseline keys create a subdirectory with the following files.

- model.cif is the actual archived ternary structure. Use a single-model mmCIF with one atom_site loop, a complete row per line, unique IDs, explicit element symbols and no alternate locations. The reader supports this limited layout only. Investigate unsupported formats before proceeding. A heme-only file cannot replace a ternary model.
- mapping.json contains prediction_id from the panel, model_sha256 of the exact file, fe and sg as string atom_site.id values for HEM iron and the mapped axial Cys sulfur, ligand as an object from each of the 20 canonical names to a unique string atom_site.id, and bonds as a list of 22 pairs of ligand atom IDs from the reviewed source chemical graph. Review the source mapping, chain, residue numbering and symmetry choices independently. Avoid assigning atom names by proximity to Fe. The check compares elements, copy membership, graph adjacency and a provisional 1.0–1.9 Å mapped bond sanity interval. It cannot resolve symmetry-equivalent labels.
- metrics.json is produced by the actual adapter's extraction path from this archive without inference. Include model_sha256 and adapter_sha256 of the executable as well as the live metric fields. Do not backfill missing distances from summaries. Inspect extraction logs and check external dependency hashes. A recorded digest alone cannot authenticate an archive or prove execution.

The checker independently recomputes all 20 Fe distances and Fe–Sγ, checks the nearest atom and compares five named distances, nearest distance and Fe–Sγ to the hosted panel at 0.001 Å precision. It checks exported CIP, axial Cys and clashes against the published labels. It independently checks C2 handedness. It recomputes clashes as described below. Verify atom mapping separately. The runner repeats this check before starting an adapter and saves preflight.json. Missing or conflicting inputs block the run.

The [WT geometry summary](../../COFOLD/bcifs_wt_geometry_qc.json) agrees with the panel for four of five shared ligand distances and Fe–Sγ. C2–Fe is 5.059 Å there and 5.060 Å in the panel. Keep both records. The panel remains the frozen replay reference. Resolve any mismatch against the original coordinates before timing. The extra WT summary covers 12 of 20 heavy atoms. No complete coordinate replay is claimed by the summary checks or synthetic tests.

The runner writes attempts.json by atomic replacement before and after each launch. A running row after an abrupt stop has unknown outcome. A caught keyboard interrupt during execution records interrupted. Retain partial runs and logs separately. Do not resume in place, drop rows or pool restarts.

## Identity and replay contract

Use fresh manifests and receipts for this version. The timed CLI now requires the reviewed preflight pin. Each archive mapping and each live CASE.json must have an identity object with protein_chain, heme_chain, ligand_chain and ligand_comp as strings. Use label_asym_id and label_comp_id from reviewed source records, with three distinct chains and full-length label_seq_id for Cys. Pin the intended live identities before generation. Live mapping.json uses the same identity and crosswalk format as archived mappings. Live outputs can use different chain names from the archive. Wrong chain, axial residue, component or copy membership blocks validation. Check the identity declaration against independent metadata because coordinates alone cannot establish a manifest's origin.

For mapped naringenin, compute the signed determinant of the unit directions from C2 to O1, C1p and C3 in that order. These are the first three priorities with implicit H last. Positive gives S, negative R. Hold absolute values below 0.1 as a provisional near-planarity screen. This check assumes the declared chemical graph and does not generalize to arbitrary ligands.

Every successful adapter invocation must export model.cif, mapping.json and metrics.json into its own output directory. Include the following additional fields in metrics.json.

- case and arm are the input manifest stem and executable basename. seed is the supplied integer. Record actual invocation metadata.
- input_sha256, build_sha256 and adapter_sha256 cover the exact bytes of the manifest, executable and adapter. model_sha256 and mapping_sha256 cover the two output files. Use lowercase hex. No circular hashes are required.

The runner pins the benchmark protocol, archive report, declared identities, timeout and build and manifest hashes in preflight.json. Each row binds the canonical JSON digest of that record. Keep the entire local output directory for replay. The score CLI validates preflight.json and reopens completed model, mapping and metric files. It independently recomputes distances and checks identities after the timed adapter exits. Those additional checks are excluded from adapter time. Standalone in-memory score tests exercise receipt logic only. Digests detect inconsistent records, but do not establish that a binary performed inference or used a seed. Retain logs and inspect them.

Monotonic start and end times are integer nanoseconds from one run. Require ordered, nonoverlapping intervals, matching elapsed seconds and one positive frozen timeout. An overrun or timeout stops collection and makes the schedule unscoreable. An invalid export counts as a failure. Reject exact archive reuse and byte-identical models across cases or seeds. Identical model bytes within a matched arm pair are reported in paired_identity_seeds and require provenance inspection. Review repeated deterministic outputs before attempting another run. Never edit a receipt to avoid a hold.

## Timing and scientific review

For each case take the median of log(reference seconds) minus log(candidate seconds) across paired completions. Exponentiate for the case ratio. For the aggregate exponentiate the median of all eight case log medians. Above 1 means faster. Check speedup_by_first_arm for order sensitivity. With a twofold first-position penalty on identical builds, the four ratios are 2, 0.5, 0.5 and 2. Their arithmetic median is 1.25 while the log estimator gives 1. This balance does not remove arbitrary thermal or cache drift. Four seeds do not provide four independent targets.

- timing_only_speedup requires 32 completed pairs. It includes quality holds. Per-case partial timings remain descriptive. median_case_speedup additionally requires a clean scientific comparison. Always inspect per-case regressions.
- Hold CIP or axial Cys mismatches, nonzero clashes, ambiguous nearest atoms, nearest Fe distances below 2 Å or Fe–Sγ outside 1.8–3.5 Å. Flag a paired absolute change of at least 0.200 Å in any of the 20 ligand–Fe distances or Fe–Sγ after rounding each measurement to the nearest 0.001 Å. These are provisional pilot review triggers to catch large changes, not validated physical bounds or equivalence margins. Check smaller systematic shifts manually. Review the cutoffs before collecting data and version any changes.
- paired_changes rows give seed, reference and candidate classes, then candidate minus reference C3–Fe, C2–Fe and Fe–Sγ in Å. Count exact atom matches separately from broad C2/C3 matches. Other atom identities remain distinct. all_pairs_same_class measures only this broad agreement on all 32 eligible pairs.
- controls_preserved requires WT (2S) in C2/C3 and Sa in C6 for every arm and seed. This checks retention of the hosted contrast, not experimental correctness. The mirror is a CIP check, with no required pose inversion. review_required is true on any missing pair, quality hold, loss of contrast, exact atom change or flagged geometry shift. Even a clean run does not establish biological equivalence or warrant automatic deployment.

## CPU regression evidence

Synthetic tests cover reciprocal timing and first-position penalties of 10%, 20%, 50% and 100%, shared control collapse, inconsistent hashes or exit metadata, invalid exports, impossible atoms, ties, geometry drift, all-clash panels, launch errors and timeouts. The POSIX exercise runs a synthetic exporter for 64 slots with the coordinate validator mocked. Separate synthetic coordinate tests exercise the validator. No local model inference or hardware performance is claimed.

## Sensitivity outputs

For each case timing_sensitivity contains the observed paired speedup range and the range of medians after omitting one completed seed pair at a time. case_sensitivity repeats this over the eight case log medians only on a complete panel. Fewer than two observations yield null. These are descriptive sensitivity ranges, not confidence intervals. Report speedup_by_first_arm with them.

qc_eligible_speedup uses only pairs passing both single-arm quality screens, including discordant calls. Always report eligible out of four alongside completed_pairs and all failures, since conditioning can favor the faster arm. nearest_margins_A gives seed, arm, derived winner and gap to second place on completed pairs. near_ties flags gaps up to 0.100 Å for inspection, including the stricter 0.001 Å ambiguity holds. The 0.100 Å screen is exploratory and does not change eligibility. Tied winners are ordered lexically for display only.

## Signed displacement review

signed_deltas_mA contains candidate minus reference differences in thousandths of an Å, in paired_changes seed order. The comparison uses independently rounded milliångström measurements. A change of at least 200 in magnitude flags one pair. systematic_A reports the signed median in Å for any field with all four eligible differences at least +100 or all at most −100. Either flag requires review and suppresses the clean speedup. A uniform +0.150 Å Fe–Sγ change therefore triggers review without crossing the individual threshold. This provisional screen is descriptive. Inspect smaller shifts, control contrasts and symmetry-equivalent B-ring label swaps independently. No archive or GPU result follows from the synthetic checks.

## Coordinate reuse, clashes and paired pose checks

Regenerate the archive report and preflight before collection. Both the runner and the file-based replay validate coordinate evidence. A metrics-only call to score without geometry is a unit-test diagnostic (coordinates_checked false) and cannot establish pose agreement.

- **Reuse.** Hash the sorted multiset of heavy-atom elements and Cartesian positions in units of 0.00001 Å. Headers, serial numbers, row order and confidence fields do not affect it. The runner records coordinate_reuse and stops if a completed model duplicates an archive or another case or seed. Investigate deterministic repeats before restarting. Within one case and seed, matching arms are allowed and reported. This screen is sensitive to translations, rotations, added atoms and coordinate precision. It does not prove independent inference.
- **Physical checks.** Export clashes_lt2A as the total number of ligand–protein plus ligand–heme atom pairs strictly below 2 Å on the declared chains, excluding hydrogen and deuterium. Count pairs, including contacts with iron. Supply complete protein and heme context. A clash count disagreement invalidates the export. Confirmed clashes place the pair on hold. The poses array gives counts for reference then candidate. Missing atoms can hide contacts, so check construct and component completeness independently.
- **Pose frame.** Use Fe as origin, the Fe-to-axial-Sγ unit vector as z, and the axial Cys Cα direction from Fe projected perpendicular to z as positive x. Complete the right-handed frame with y = z cross x. Require one mapped Cys Cα and nondegenerate anchors. Compare corresponding ligand positions directly in these frames without fitting the ligand. This local frame differs from any atlas alignment. Anchor motion can itself change the result.
- **Symmetry.** Choose the smaller all-20-atom mean squared displacement between identity and one simultaneous C2p/C6p and C3p/C5p exchange. Exact ties keep identity. Apply the selected mapping to candidate nearest-atom calls and signed radial changes. Annotate swap and retain the original exports. Signed labels are relative to each reference, so inspect cross-seed reference naming before interpreting systematic B-ring shifts.
- **Review.** poses records each completed seed, local-frame RMS displacement and maximum displacement in Å, worst atom, coordinate identity and alert. Provisional review triggers are RMS ≥0.5 Å or maximum ≥1.0 Å before display rounding. Either suppresses the clean aggregate even when every Fe distance agrees. They are pilot sensitivity checks, not calibrated biological limits.

CPU stress checks used synthetic coordinates. Rotation of a fixture about the Fe–Sγ axis preserved its radial calls but displaced O7 by 10.198 Å. The coupled ring relabeling gave zero aligned displacement. Neither result describes measured CYP736D performance.


## Execution readiness and independent frame check

Use a fresh staging area. Each CASE.json must also contain case (the panel key), expected_cip (S or R) and assets. The seven required asset keys are sequence, msa, weights, heme, ligand, templates and settings. Each value has path (absolute or relative to CASE.json) and sha256 for a nonempty local file. Use a policy file for disabled templates. For multi-file assets use a complete hash inventory and have the adapter verify all referenced bytes. Use common weights, heme and settings across cases. Independently confirm sequence, ligand and cache identities. Hashing cannot establish scientific suitability.

The preflight-only command verifies the archived models, asset pins, manifests and executable digests with zero launches. It does not exercise the installed inference CLI. Check executable permissions, review the returned pin and preserve it separately. The timed CLI requires that same pin. The runner reads asset bytes before and after the schedule outside the timed region. Never reuse results after an asset mismatch.

**Quality versus export failure.** Archived controls still require the expected stereochemistry and axial Cys. Live coordinates must match the adapter's observed cip_3D and axial_cys. Report an ambiguous determinant as unassigned. A truthful difference from the target is a completed qc_hold, included in timing and excluded from eligible poses. A contradiction between coordinates and report invalidates the export. An unavailable or degenerate frame cannot support a pose comparison.

**Label continuity.** The first completed reference pair in each case fixes the B-ring labels. Align each subsequent reference to that anchor and compose its exchange with the paired candidate exchange. Use these labels for nearest margins, classifications and signed shifts. Original exports remain unchanged.

**Independent heme frame.** Supply the four CCD heme nitrogen labels NA, NB, NC and ND. For renamed atoms supply mapping.json field heme_n mapping these names to four distinct atom_site.id strings from the same heme. Verify their orientation against the original CCD mapping. Use Fe as origin, NC to NA as x, the normalized cross product of x and the ND-to-NB direction as z and z cross x as y. No protein atom or ligand fit defines these axes. Reuse the primary frame's symmetry choice. The heme object reports the second displacement check. cys_alert and frame_disagreement distinguish anchor-sensitive calls. Either frame crossing the same provisional RMS or maximum threshold requires review. Inspect both anchors before interpreting motion.

The POSIX rehearsal substitutes a synthetic eight-case panel, temporary files and disposable executables. It runs all 64 slots through archive validation, manifest checks, process launch, coordinate replay and rescoring. It injects a truthful QC hold and a deliberately inconsistent export. This tests the workflow only. No hardware result or validation of an installed inference adapter is implied.

## Protocol freeze v1

Use a clean detached Git checkout at the exact reviewed revision, including for retrospective replay. Use separate paths outside the checkout for REVIEW_JSON, OUT, REPORT and RESCORE. Run the commands above with shell error handling enabled. Preserve the preflight-only JSON independently of the run. It includes zero launches and the following machine-readable fields.

| Field | Bound evidence |
|---|---|
| protocol | Git commit, hashes of the five runtime files, panel and case digests, ordered case/seed/arm triples, control identities, atom names, symmetry mapping, timing method, comparison frames and numerical rules |
| protocol_sha256 | SHA-256 of the canonical protocol JSON |
| preflight_sha256 | SHA-256 of the full preflight including protocol, timeout, executable and input hashes, archive receipts and identities |
| inputs_sha256 and archives_sha256 | Compact digests of the corresponding detailed sections in preflight.json |

Review the revision, 64 ordered slots and settings before recording preflight_sha256 as PIN. Independently repeat the zero-launch check and compare both digests before approving the pin. Do not derive an approval pin from a completed run. The pin is a reproducibility check, not a signature or permission to execute.

The source check reads the Git commit and compares each runtime file to the committed blob, allowing CRLF checkout conversion. Committed bytes supply the implementation SHA-256 hashes. A changed HEAD, including a merge commit with identical code, requires a fresh preflight. Source archives without Git metadata and uncommitted runtime edits cannot be used for the frozen run. No host path or timestamp enters the compact receipt.

The runner writes freeze.json beside preflight.json and attempts.json. It rechecks the protocol at slot boundaries outside timed inference. On drift retain the partial directory and stop. Replay requires the original independent PIN, verifies the receipt and regenerates the current protocol before scoring. Keep the full evidence directory. Old unversioned receipts must not be retrofitted or pooled. Keep the original revision for historical inspection. No scored conclusion follows from the synthetic freeze tests alone.
