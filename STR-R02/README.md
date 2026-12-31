# STR-R02 — Global PDB P450 Heme Geometry Atlas

- **Study ID:** `STR-R02`
- **Phase / Program:** `Phase I / Structural Atlas`
- **Status:** `completed`
- **Evidence Tier:** `E1` (experimental PDB mmCIF coordinates)
- **Runtime:** `stdlib` (Python 3.10+ standard library only)

## Plain-Language Summary

`STR-R02` builds an empirical PDB background atlas of cytochrome P450 heme geometry across `511` heme chains from `279` experimental entries (`PF00067` + `HEM`, resolution `≤ 2.8 Å`; `3` of `282` selected entries skipped for lacking proximal `Cys Sγ < 5.0 Å` and 4 pyrrole N atoms), deduplicated to `159` non-redundant UniProt CYP background enzymes (excluding `8E83`). Under the `5YLW` Chain A 16-Cα proximal-core superposition (`Cys-2..Cys+13`), `8E83` Chains A and B (`41.6° / 41.3°` heme tilt, `3.56 / 3.46 Å` Fe shift) sit far outside the non-redundant background (`median 6.8°`, `p95 13.8°`, `max 20.4°` overall / `11.8°` eukaryotic; Fe shift `p99 1.15 Å`, `max 1.26 Å`). Across `11` paired background enzymes crystallized with and without proximal `SO4`, median within-enzyme `ΔFe–Sγ` is `-0.008 Å` (two-sided Wilcoxon `p = 0.894`).

**Scope & non-claims:** Atlas statistics summarize deposited `E1` crystal structures and use coarse keyword-based kingdom labels. Per-UniProt proximal-`SO4` (`n = 15`) and no-`SO4` (`n = 136`) groups share `7` enzymes (disjoint-group, multi-frame, and crystal-packing controls are audited in [`../docs/readme-claim-audit.md`](../docs/readme-claim-audit.md) and [`../ACBC/README.md`](../ACBC/README.md)), `8E83`'s own enzyme is absent from the `11` paired controls, and no catalytic mechanism verdict is claimed.

## Files

| File | Description |
| :--- | :--- |
| [`str_r02_summary.md`](str_r02_summary.md) | Empirical background percentiles, stratified sensitivity checks, proximal-`SO4` tests, and top tilt / `Fe–Sγ` outlier tables. |
| [`str_r02_heme_atlas.csv`](str_r02_heme_atlas.csv) | Per-chain heme geometry, `5YLW` 16-Cα alignment metrics, distal ligands, and `SO4` proximity flags (`511` rows, `279` PDB entries). |
| [`fetch_atlas_metadata.py`](fetch_atlas_metadata.py) | Step 1 stdlib script querying RCSB Search API v2 and GraphQL metadata to select `PF00067` + `HEM` (`≤ 2.8 Å`) entries. |
| [`build_str_r02_atlas.py`](build_str_r02_atlas.py) | Step 2 stdlib script computing per-chain heme geometry (`5YLW` 16-Cα frame), UniProt deduplication, and `SO4` statistical tests. |
| [`query_p450.json`](query_p450.json) | RCSB Search API query payload (`PF00067`, `HEM`, resolution `≤ 2.8 Å`). |
| [`selected_entries.json`](selected_entries.json) | List of `282` RCSB PDB IDs selected for download and coordinate parsing. |
| [`skipped_entries.json`](skipped_entries.json) | Log of `3` excluded entries (`4WG2`, `8DSG`, `9CJG`) without a valid proximal-Cys heme site. |

## Related Studies

- `8E83` vs. reference coordinate and wwPDB density audit: [`../STR-R01/README.md`](../STR-R01/README.md)
- Multi-frame superposition, `SO4`/Arg topology, and crystal-packing audit: [`../ACBC/README.md`](../ACBC/README.md)
