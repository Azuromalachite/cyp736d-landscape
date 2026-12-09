# Official wwPDB Validation Density Audit (`E1`): `PDB 8E83` vs. `PDB 5YLW`

> **Source:** Official RCSB wwPDB validation XML reports (`8e83_validation.xml.gz`, `5ylw_validation.xml.gz`), parsed programmatically by [`audit_8e83_wwpdb_density.py`](audit_8e83_wwpdb_density.py) into [`wwpdb_density_audit_8e83_vs_5ylw.json`](wwpdb_density_audit_8e83_vs_5ylw.json).
> **Metric key:** `RSCC` = real-space correlation coefficient (`0–1`, higher is better); `RSR` = real-space R-factor (lower is better); `RSRZ` = normalized RSR Z-score (`> 2.0` flags density outlier); `DCC R-free` = wwPDB Density Correlation Check recalculated `R-free`; `B` = occupancy-weighted average atomic B-factor (`Å²`); `occ` = average occupancy.

## 1. Global Crystallographic Quality (`E1`)

| Metric | `8E83` (*M. truncatula* `CYP93C20`) | `5YLW` (*S. miltiorrhiza* `CYP76AH1`, canonical plant P450) |
| --- | ---: | ---: |
| Resolution (`Å`) | `2.00` | `1.70` |
| `R` / `R-free` (`DCC R-free`) | `0.1916` / `0.2277` (`0.2263`) | `0.1373` / `0.1682` (`0.1732`) |
| `Fo–Fc` correlation | `0.956` | `0.965` |
| Protein `RSCC` median (`p10`) | `0.936` (`0.765`) | `0.977` (`0.935`) |
| Protein `RSR` median | `0.090` | `0.048` |
| `% RSRZ` outliers | `11.16%` | `1.72%` |

## 2. Real-Space Density of Heme, Proximal Cys-Loop, and `SO4 601` (`E1`)

*(Context: `SO4 601` is a crystallization-buffer sulfate ion bound adjacent to the proximal Cys-loop `Arg446`/`Arg447` heme-propionate pocket in `8E83`; see [`str_r01_audit.md`](str_r01_audit.md) for the `Arg446.NH1–HEM.O1D` `2.65 Å → 5.49 Å` coordinate measurements.)*

| Feature / Residue | `8E83` Chain A (`RSCC` / `RSR` / `B` [Å²]) | `8E83` Chain B (`RSCC` / `RSR` / `B` [Å²]) | `5YLW` Chain A (`RSCC` / `RSR` / `B` [Å²]) |
| --- | --- | --- | --- |
| **Heme (`HEM`)** | **0.975** / 0.071 / 24.1 (`occ 1.0`, 9 clashes) | **0.972** / 0.078 / 33.8 (`occ 1.0`, 8 clashes) | **0.991** / 0.041 / 6.3 (`occ 1.0`, 4 clashes) |
| **Axial Cys** (`Cys449` [`8E83`] / `Cys437` [`5YLW`]) | **0.969** / 0.057 / 20.8 (`RSRZ -0.43`) | **0.931** / 0.095 / 37.8 (`RSRZ +0.75`) | **0.994** / 0.031 / 6.1 (`RSRZ -1.00`) |
| **Proximal 11-res Cys-loop** (`441–451` / `429–439`) | mean **0.947** (min 0.886, 0 RSRZ outliers, B 32.2) | mean **0.922** (min 0.872, 1 outlier `Phe442`, B 49.9) | mean **0.979** (min 0.892, 0 outliers, B 7.3) |
| **Proximal Arg pair** (`Arg446/Arg447` [`8E83`] / `Arg434/Arg435` [`5YLW`]) | 0.930 / 0.886 (B 38.9 / 37.9) | 0.889 / 0.882 (B 58.6 / 69.7) | 0.892 / 0.981 (B 14.9 / 7.2) |
| **Proximal `SO4 601`** | **0.980** / 0.046 / 34.9 (`occ 1.0`) | 0.753 / 0.148 / 76.3 (`occ 1.0`) | *(none)* |

## 3. Structural Interpretation (`E1` + `M2` Synthesis)

1. **`8E83`'s displaced heme and remodeled proximal Cys-loop are supported by experimental `2.00 Å` electron density:** Both `A:HEM600` (`RSCC 0.975`) and `B:HEM600` (`RSCC 0.972`), `Cys449` (`0.969 / 0.931`), and the 11-residue proximal Cys-loop (`0.947 / 0.922`, 0 Chain A RSRZ outliers) are well-resolved experimentally rather than modeling artifacts. At the same time, validation caveats are present: `8E83` exhibits `11.16%` global RSRZ outliers, **12 unmodeled meander residues (`422–430`, `435–437`) immediately upstream of the `441–451` Cys-loop** (see [`../STR-R03/cyp93c20_8e83_crosswalk.tsv`](../STR-R03/cyp93c20_8e83_crosswalk.tsv)), 9 steric clashes involving `A:HEM600` (up to `0.76 Å`, mostly H-atom/vinyl contacts), and a rotamer outlier at `B:Leu369`.
2. **Asymmetric proximal `SO4 601` density across Chains A and B:** Proximal `SO4 601` is strongly supported by electron density in Chain A (`RSCC = 0.980`, `RSR = 0.046`, `B = 34.9 Å²`), whereas Chain B shows lower density fit and elevated B-factors (`B:SO4 601` `RSCC 0.753`, `B 76.3 Å²`; `B:Arg446/447` `B 58.6 / 69.7 Å²`) where `Arg446.NH1–HEM.O1D` lengthens from `2.65 Å` to `5.49 Å` ([`str_r01_audit.md`](str_r01_audit.md)).
3. **Balanced conclusion:** `8E83` captures a well-ordered experimental crystal conformation rather than a refinement error. Because template-guided holo-AF3 (all 11 jobs in [`../STR-R03/template_manifest.tsv`](../STR-R03/template_manifest.tsv) retrieved `5YLW`/`6VBY`/`6B82` and none retrieved `8E83`, and submitted `A0A072UMR6` differs from `8E83`'s engineered `503-aa` crystal construct by `D265E` + N/C tags) and Boltz-2.1 converge on the canonical `5YLW`-like fold, `8E83` is consistent with a crystal-stabilized alternative state rather than an obligatory IFS resting state; template-free modeling (`STR-R03-FU02`) and experimental assays remain required.

## Reproduction

```bash
uv run STR-R01/audit_8e83_wwpdb_density.py \
  --cache-dir STR-R01/wwpdb_validation \
  --out-json STR-R01/wwpdb_density_audit_8e83_vs_5ylw.json
```
