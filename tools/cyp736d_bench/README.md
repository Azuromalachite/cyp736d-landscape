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

Python 3.10+ standard library. The runner test uses a POSIX shell and copies synthetic receipts. No network or prediction is involved in these checks.

```sh
B=tools/cyp736d_bench
python3 "$B/benchmark.py" | diff - "$B/baseline.json"
python3 -m unittest discover -s "$B" -v
python3 "$B/benchmark.py" --plan > /tmp/cyp-plan.json
```

## Freeze before measurement

Use the same hardware, model weights, template policy, local MSA cache, ligand definitions, atom mapping, sampling settings and extraction code for both arms. Freeze one sample per seed and allow only the declared build change. Record versions and hashes of all dependencies. Check exact constructs, both stereoisomers, HEM and ligand support before timing. Stop if inputs cannot be matched. The hosted MSA is not assumed recoverable.

Use a local directory containing distinct executables reference and candidate plus one CASE.json manifest per baseline key. Each manifest must pin the sequence, MSA, ligand identity and stereochemistry, settings, mapping, weights and templates by content or digest. The runner hashes the manifest itself. The operator must verify referenced assets. Provide a reviewed local executable adapter with positional arguments BINARY MANIFEST SEED OUTPUT_DIR. It must run synchronously, verify assets, synchronize device completion, export the model and derive metrics from that model. The adapter depends on the installed build and is not included. Return 42 only for confirmed OOM. Other nonzero exits are failures. Never copy hosted metrics into live receipts.

Write metrics.json in OUTPUT_DIR with fe_sg_A, axial_cys, cip_3D, closest_atom_to_Fe, C3_to_Fe_A, C2_to_Fe_A and clashes_lt2A using the [source summary](../../COFOLD/boltz21_8panel_summary.json) conventions flattened into one object. Use the mapped naringenin heavy atoms on the same copy, Euclidean distances to resting Fe, 3D CIP at C2, full-length Cys numbering and the same clash definition. Validate the extractor against known coordinates first. Unresolved mapping or clash definitions block comparison.

```sh
python3 "$B/run_pairs.py" "$INPUT" "$ADAPTER" "$OUT" --timeout "$LIMIT_S" > "$REPORT"
python3 "$B/benchmark.py" --score "$OUT/attempts.json" | diff - "$REPORT"
```

Set paths outside Git, a fresh OUT and a common timeout in seconds. Time a fresh adapter process through metrics export with cached inputs, including startup and I/O. Exclude remote search, installation and initial asset preparation. No concurrent jobs. Four paired seeds (101–104) per case balance order AB, BA, BA, AB. Preserve every failure. A timeout stops the run for worker cleanup and leaves an incomplete receipt. Retain it separately and disclose any restart.

## Interpretation

- For each case take the median reference/candidate time ratio across completed pairs. Above 1 means faster. Report the median across eight cases only with all 32 pairs complete. Inspect individual regressions and failures. Four seeds are a pilot, not independent target replicates.
- Hold mismatched CIP, axial Cys or nonzero clashes in either arm. Report exact nearest-atom matches and broader C2/C3 agreement separately. Other atom labels remain distinct. Each paired_changes row gives seed, reference and candidate classes, then candidate minus reference C3–Fe, C2–Fe and Fe–Sγ in Å. Inspect shifts even if both arms have the same class.
- Require all 32 pairs to be eligible and class-concordant for the descriptive agreement flag. Also inspect WT versus Sa control separation in each arm. Both arms could agree on a collapsed contrast. Flag lost separation, exact flips or systematic geometry shifts for review before using the candidate. No automatic equivalence or deployment claim.
