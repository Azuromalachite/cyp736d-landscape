# STR-R01 — `8E83` vs. P450 Reference Coordinate & wwPDB Density Audit

- **Study ID:** `STR-R01`
- **Phase / Program:** `Phase I / Structural`
- **Status:** `completed`
- **Evidence Tier:** `E1` (experimental crystal coordinates and official wwPDB validation XML density)
- **Runtime:** `mixed` (`audit_str_r01.py` stdlib-only; `audit_8e83_wwpdb_density.py` PEP 723 `uv run`)

## Plain-Language Summary

`STR-R01` audits the deposited `2.00 Å` crystal structure of legume isoflavone synthase `PDB 8E83` (*Medicago truncatula* `CYP93C20`, Chains A and B) against five canonical P450 reference structures (`1DT6`, `4G46`, `4G47`, `5YLW`, `7TEF`) and evaluates its official wwPDB real-space electron density alongside `5YLW`. Superposing the 16-residue proximal Cys-loop + L-helix Cα core (`Cys-2..Cys+13`) onto `5YLW` Chain A shows large heme displacement in both `8E83` chains (`Fe shift = 3.56 / 3.46 Å`, `heme tilt = 41.6° / 41.3°`, `Fe–Sγ = 2.561 / 2.622 Å`), backed by strong heme density (`RSCC = 0.975 / 0.972`) alongside asymmetric proximal `SO4 601` density (`RSCC = 0.980` in Chain A vs. `0.753` in Chain B; `Arg446.NH1–O1D` `2.65 Å` in A vs. `5.49 Å` in B) and `11.16%` global RSRZ outliers.

**Scope & non-claims:** Experimental coordinates and density (`E1`) confirm that `8E83`'s displaced heme is well resolved in the crystal rather than a refinement error, but static crystal geometry does not establish whether this state is catalytically active in solution or a crystal-stabilized alternative conformation.

## Files

| File | Description |
| :--- | :--- |
| [`str_r01_audit.md`](str_r01_audit.md) | Coordinate comparison table (`8E83` Chains A/B vs. `1DT6`, `4G46`, `4G47`, `5YLW`, `7TEF`) and `8E83` proximal `SO4 601` / `Arg` contact audit. |
| [`str_r01_audit.json`](str_r01_audit.json) | Machine-readable per-entry coordinate and contact output (`6` PDB entries). |
| [`wwpdb_density_summary.md`](wwpdb_density_summary.md) | Official wwPDB validation density report comparing `8E83` (Chains A/B) with `5YLW` Chain A. |
| [`wwpdb_density_audit_8e83_vs_5ylw.json`](wwpdb_density_audit_8e83_vs_5ylw.json) | Parsed wwPDB validation XML metrics (`RSCC`, `RSR`, `RSRZ`, B-factors, ligand clashes) for `8E83` and `5YLW`. |
| [`audit_str_r01.py`](audit_str_r01.py) | Stdlib-only mmCIF parser and `5YLW` 16-Cα (`Cys-2..Cys+13`) Kabsch superposition script (`--download` fetches reference CIFs outside Git). |
| [`audit_8e83_wwpdb_density.py`](audit_8e83_wwpdb_density.py) | PEP 723 (`uv run`) script fetching and parsing official wwPDB validation XMLs for `8E83` and `5YLW`. |

## Related Studies

- Global P450 heme-geometry background atlas: [`../STR-R02/README.md`](../STR-R02/README.md)
- AF3 heme-bound comparative panel and `8E83` construct crosswalk: [`../STR-R03/README.md`](../STR-R03/README.md)
- Frame sensitivity, `SO4`/Arg topology, and crystal-packing audit: [`../ACBC/README.md`](../ACBC/README.md)
