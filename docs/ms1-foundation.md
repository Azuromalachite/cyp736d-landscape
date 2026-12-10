# MS1 initial migration inventory and verification

Baseline main: `08b9e3dc3946e683c82b2d33c77c1c7678624eff`. This is the first implementation slice, not MS1 exit.
The existing [duplication inventory](../proposals/MOD-duplication-audit.tsv)
remains the operation-level map. Only the following inspected functions move:

| Legacy consumer / symbol | New owner | Preserved contract |
|---|---|---|
| PROFILE-R01/run_profiles.py: read_fasta, write_fasta, file_sha | sequence.py | first-token IDs, upper-case and trailing-stop policy, strict ungapped alphabet, order, output bytes, raw file SHA-256 |
| PROFILE-R01/run_profiles.py: dedup | registry.py | first-seen representative, full SHA-256, original IDs as aliases |
| MIN-R02/analyze_cyp736_boundary.py: BLOSUM62 matrix, blosum62_score, nw_blosum62 | sequence.py | exact original matrix/fallback, gap defaults -11/-1, terminal penalties, tie-breaking, legacy rounded output keys |
| New explicit consumers | sequence.py: aligned_metrics, align_global, map_aligned_position | explicit denominator/coverage, policy and deletion states; no new result claims |

Direct checkout entry points insert repository src path and re-export the
original names; no pip install required for those commands. Installed callers
use the project package. MIN-R02 permissive FASTA readers are intentionally
unchanged; they are not semantically interchangeable with PROFILE-R01.
Biopython -10/-0.5 alignment has not migrated; the explicit policy interface
rejects unsupported policies instead of silently substituting the legacy
backend. The legacy field aligned_cols remains unchanged for existing reports
but the new interface calls it ungapped_pairs.

## Reproduce

```bash
python3 -m pip install --no-deps --no-build-isolation .
python3 -m unittest discover -s tests -v
python3 -m unittest discover -s PROFILE-R01/tests -v
python3 docs/readme_claim_audit_checks.py
python3 PROFILE-R01/run_profiles.py --help
python3 MIN-R02/analyze_cyp736_boundary.py --help
python3 MIN-R02/analyze_cyp736_boundary.py --out-json /tmp/r.json
cmp /tmp/r.json MIN-R02/cyp736_boundary_audit.json   # byte-identical replay
```

The replay is the parity evidence for the moved aligner: the unit tests pin
two BLOSUM62 cells and no tie-breaking, and in planted-error runs a changed
matrix cell, either tie-break or the rounding of `col_identity_pct` passed every
other offline check and failed only this comparison.

The CI job installs the build tooling separately, then runs these tests in
network namespaces. No search binaries, API calls or GPU are needed for the
offline job. Existing integration smoke workflow is retained. Root scratch
results/ is ignored without hiding retained domain results.

The core has no runtime dependencies. uv.lock records the runtime project
only; build tools and optional external engines are not locked by it.
Optional extras and PEP 723 conversion are deferred until a real consumer
requires them. No empty scaffold directories.

## Remaining MS1 acceptance

R01 full function-level inventory, R03 retrieval/cache adapter and R17 source
receipt consumer, R14 accession/version/source registry beyond exact alias
grouping, R04 Biopython policy and reason-coded QC, R16 full config contract,
R07 gate-specific committed table checks (G01-G03/G12), G10 remaining
retrieval/taxonomy fixtures, and R20 broader planted failures remain open.
No gate is marked fully passed pending execution and review; no research
folders move yet. Preserve the MOD roadmap and the separate PR #19 claim
audit changes. This PR does not change numerical results or the claim checker.
