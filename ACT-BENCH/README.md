# ACT-BENCH — P450 Complex Benchmark Coordinate Pre-Audit

- **Study ID:** `ACT-BENCH`
- **Phase / Program:** `Phase V / P450 Complex Benchmark Pre-Audit`
- **Status:** `partial`
- **Evidence Tier:** `E1` (experimental RCSB mmCIF coordinates and Chemical Component Dictionary descriptors)
- **Runtime:** `stdlib` (Python 3.10+ standard library only)

## Plain-Language Summary

`ACT-BENCH` runs the coordinate-level `ACT-BENCH-R01` pre-audit (`E1`) for six experimental P450 crystal structures assembled to qualify future docking workflows: development control `2CPP` (P450cam + camphor, `1.63 Å`), four held-out substrate candidates (`6A15`, `8X3E`, `2VE3`, `3G5H`), and apo displaced-heme stress control `8E83`. It verifies full ligand occupancy (`1.00`), distal-face placement, heme geometry (`Fe–Sγ`, signed `Fe OOP`), and polar contacts (`≤ 3.5 Å`) across all chains (`pre_audit_pass` for `2CPP`, `6A15`, `2VE3`, `3G5H`), while flagging `8X3E` (`R-free = 0.311`, `Fe–Sγ = 2.694 Å`, missing `_struct_conn` `FE–SG` link) for real-space density review—which subsequently excluded `8X3E` from primary holdout in [`../PHASE-V/README.md`](../PHASE-V/README.md) (`RSCC = 0.485`, `3` clashes).

**Scope & non-claims:** Status remains `partial` because this directory covers coordinate-level pre-audit (`ACT-BENCH-R01`) only; formal panel freeze of the 4th holdout complex and docking benchmark execution (`ACT-BENCH-R02–R05`) remain pending ([`../proposals/ACT-BENCH-p450-complex-benchmark.md`](../proposals/ACT-BENCH-p450-complex-benchmark.md), [`../PHASE-V/docking-run.md`](../PHASE-V/docking-run.md)).

## Files

| File | Description |
| :--- | :--- |
| [`bench_r01_report.md`](bench_r01_report.md) | Pre-freeze coordinate QC table and per-complex summary for `2CPP`, `6A15`, `8X3E`, `2VE3`, `3G5H`, and `8E83`. |
| [`bench_r01_audit.json`](bench_r01_audit.json) | Per-chain coordinate metrics, RCSB CCD SMILES/InChIKey descriptors, polar contacts (`≤ 3.5 Å`), and input SHA-256 digests (`6` entries). |
| [`audit_bench_r01.py`](audit_bench_r01.py) | Stdlib-only script auditing all chains from RCSB mmCIFs and CCD descriptors (`--download` fetches structures outside Git). |

## Related Studies

- Live wwPDB ligand density qualification and `8X3E` replacement screen: [`../PHASE-V/README.md`](../PHASE-V/README.md)
- Downstream active-site pilots gated by benchmark qualification: [`../ACT/README.md`](../ACT/README.md)
