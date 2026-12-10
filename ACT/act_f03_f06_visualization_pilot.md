# ACT-F03/F06 Bounded Visualization & PandaMap Qualification Pilot

Executed 2026-12-10 UTC in an isolated `uv` environment pinning [PandaMap](https://github.com/pritampanda15/PandaMap) `v4.10.0` at commit `43bbdb27fa9a9548308015bad455e83f4cf2f8cd` (no mandatory core dependency added to [`../pyproject.toml`](../pyproject.toml)). **Overall `ACT-F03/F06` status: `partial`.** The bounded qualification pilot (`1` upstream smoke test + `5` P450 complexes) and 3-panel comparative SVG plate are `completed`; the residue-coupling network plot, core-frame hydroxyl subpanel, energy plots, qualified `ACT-R08` Part A/D docking plates, and scaled rendering remain `proposed` (gated by [`../proposals/ACT-BENCH-p450-complex-benchmark.md`](../proposals/ACT-BENCH-p450-complex-benchmark.md) and [`../proposals/MOD-modularization-roadmap.md`](../proposals/MOD-modularization-roadmap.md)). Zero new inference, docking, molecular dynamics, or energy calculations were executed, and no new biological claims are drawn from the renderer.

- **Specification & canonical tables:** [`../proposals/ACT-active-site-architecture.md`](../proposals/ACT-active-site-architecture.md), [`build_act_f03_f06_figures.py`](build_act_f03_f06_figures.py), [`act_f03_pandamap_qualification_qc.tsv`](act_f03_pandamap_qualification_qc.tsv), [`act_f03_pandamap_contacts_schema.tsv`](act_f03_pandamap_contacts_schema.tsv) (exact 19-column schema from [`../proposals/ACT-contact-schema.tsv`](../proposals/ACT-contact-schema.tsv)), and [`act_f06_comparative_functional_groups.svg`](act_f06_comparative_functional_groups.svg). Raw `.cif` files and per-complex PandaMap raw SVG/JSON intermediates remain outside Git with full 64-char SHA-256 hashes logged in [`act_f03_pandamap_qualification_qc.tsv`](act_f03_pandamap_qualification_qc.tsv).
- **Abbreviations & evidence tiers:** `PM` PandaMap (`v4.10.0`); `E1` experimental crystal structure/density; `M2` computational structure/co-folding model (`AF3` = AlphaFold 3; `Boltz-2.1` `n = 1` models carry systematic `Fe–Sγ = 3.032–3.046 Å` elongation vs. `2.342 Å` PDB median); `CCD` PDB Chemical Component Dictionary; `1M17/AQ4` EGFR tyrosine kinase + erlotinib (upstream smoke test); `2CPP/CAM` P450cam + camphor (`P00183`, `1.63 Å`); `3G5H/YTT` *Mycobacterium tuberculosis* `CYP121A1` + cyclo(L-Tyr-L-Tyr) (`P9WPP7`, `1.40 Å`, qualified in [`../ACT-BENCH/bench_r01_audit.json`](../ACT-BENCH/bench_r01_audit.json)); `8E83_A/B` *Medicago truncatula* `MtCYP93C20` (`A0A072UMR6`) displaced-heme crystal chains A/B; `BcIFS` *Iris domestica* `WYV92565.1`; `GeCYP93C2` *Glycyrrhiza echinata* `Q9SXS3`.

---

## 1. PandaMap `v4.10.0` (`43bbdb27fa9a`) Qualification QC (Precision & Recall)

Every complex was inspected via `pandamap <cif> --list-ligands` before explicit `--ligand --chain --resnum` invocation so largest-HETATM auto-selection never selected `HEM`. All `83` direct heavy-atom contacts across all `6` structures agreed with independent `Bio.PDB` coordinate extraction within 2-decimal rounding (`max_abs_direct_dist_diff_A ≤ 0.0049 Å`; `11` crystal `water_bridges` rows across `1M17`/`3G5H` report water-leg distances and are checked separately). An independent `Bio.PDB` polar heavy-atom (`N/O ≤ 3.5 Å`) recall check was also run across all `6` structures ([`act_f03_pandamap_qualification_qc.tsv`](act_f03_pandamap_qualification_qc.tsv)):

| Complex (`Tier`, Accession) | Ligand Selector | `Fe–Sγ` (Å) | CSV Contacts (Direct / Water) | Max Direct Diff (Å) | Bio.PDB Polar `≤ 3.5 Å` Recall | `HEM` in Detector | Empirical Detector Caveats / Artifacts |
|---|---|---:|---|---:|---:|---:|---|
| `1M17_AQ4_smoke` (`E1`, `P00533`) | `AQ4:A:999` | `not_applicable` | `19` (`18` / `1`) | `0.0045` | `4 / 4` | `not_applicable` | `non_donor_pi` on `ASP831.OD2`/`GLU738.OE2`; `1` water-bridge leg distance |
| `2CPP_CAM_control` (`E1`, `P00183`) | `CAM:A:422` | `2.198` | `7` (`7` / `0`) | `0.0049` | `1 / 1` | `0` | Recovers `TYR96.OH–CAM.O = 2.65 Å` (`Bio.PDB 2.653 Å`); omits `HEM` |
| `3G5H_YTT_control` (`E1`, `P9WPP7`) | `YTT:A:397` | `2.351` | `25` (`15` / `10`) | `0.0048` | `1 / 1` | `0` | Omits `HEM`; aliphatic `ASN85.CB` `amide_pi`; `10` water bridges report water-leg distances (`2.84–3.43 Å`) |
| `BcIFS_Boltz21_2SNAR` (`M2`, `WYV92565.1`, `n = 1`) | `LIG1:L:1` | `3.046` | `11` (`11` / `0`) | `0.0047` | **`1 / 2`** | `0` | **`Fe–Sγ` elongated; omits `HEM`; drops `ASP322.OD1–O7[7-OH] (2.42 Å)`**; `non_donor_pi` (`ASP322.OD1`, `GLU325.C`); `pi_pi` cutoff on `PHE129`/`PHE117`/`PHE120` |
| `MtCYP93C20_Boltz21_2SNAR` (`M2`, `A0A072UMR6`, `n = 1`) | `LIG1:L:1` | `3.032` | `15` (`15` / `0`) | `0.0049` | `4 / 4` | `0` | `Fe–Sγ` elongated; omits `HEM`; **`LYS373.N` backbone amide `pi_cation`**; `non_donor_pi` (`ASP300.OD1`); `pi_pi` cutoff on `TYR212` |
| `GeCYP93C2_Boltz21_2SNAR` (`M2`, `Q9SXS3`, `n = 1`) | `LIG1:L:1` | `3.042` | `17` (`17` / `0`) | `0.0047` | `5 / 5` | `0` | `Fe–Sγ` elongated; omits `HEM`; **`LYS375.N` backbone amide `pi_cation`**; `non_donor_pi` (`ASP302.OD1`); `pi_pi` cutoff on `PHE209` |

*(Note: `1M17_AQ4_smoke` is a non-P450 smoke test and is omitted from [`act_f03_pandamap_contacts_schema.tsv`](act_f03_pandamap_contacts_schema.tsv), which records the `75` rows across the `5` P450 complexes.)*

### Qualification Verdict (`pass_with_caveats` strictly as exploratory renderer/cross-check; disqualified as canonical P450 geometry engine)
1. **Coordinate precision passed (`≤ 0.0049 Å` across `83/83` direct contacts):** `2CPP` `TYR96.OH–CAM.O` (`2.65 Å` vs. `2.653 Å`) and `BcIFS` `PHE129.CE1–C19` (`3.39 Å` vs. `3.387 Å`) match exact coordinates.
2. **Five empirical limitations disqualify PandaMap as a canonical P450 geometry/contact engine:**
   - **Cofactor omission (`5/5` P450s):** `HEM` never appears in PandaMap CSV outputs (`hem_cofactor_in_detector = 0`); heme/Fe/propionate distances must come from cofactor-aware scripts ([`../STR-R01`](../STR-R01), [`../NEXT-E`](../NEXT-E/README.md)).
   - **Polar-contact false negative in `BcIFS` (`recall = 1/2`):** PandaMap dropped `ASP322.OD1–O7[7-OH]` (`2.42 Å` in `Bio.PDB` and [`../NEXT-E/results/boltz21_rice_vs_ifs_ternary.tsv`](../NEXT-E/results/boltz21_rice_vs_ifs_ternary.tsv)), reporting only backbone `ASP322.O–O7[7-OH]` (`3.388 Å`).
   - **Distance-only `pi_pi_stacking` over-labeling:** PandaMap's `5.5 Å` atom-distance cutoff labels five tilted/offset walls as `pi_pi_stacking`: `Bc_PHE129` (`B-ring`, `53.6°`, `5.091 Å` centroid), `Bc_PHE117` (`B-ring`, `73.6°`, `6.502 Å` centroid), `Bc_PHE120` (`A-ring`, `71.3°`, `7.886 Å` centroid, `5.495 Å` min atom), `Mt_TYR212` (`A-ring`, `23.3°`, `5.554 Å` centroid, `5.481 Å` ligand-frame lateral offset), and `Ge_PHE209` (`A-ring`, `75.8°`, `5.689 Å` centroid; cf. [`../NEXT-E/results/functional_group_aromatic_8panel.tsv`](../NEXT-E/results/functional_group_aromatic_8panel.tsv)).
   - **Chemical-typing artifacts:** PandaMap misclassifies neutral peptide-backbone `LYS373.N` (`MtCYP93C20`, `4.73 Å`) and `LYS375.N` (`GeCYP93C2`, `4.62 Å`) as `pi_cation`; non-donor backbone carbonyl `GLU325.C` and carboxylate acceptors `ASP322.OD1`/`ASP300.OD1`/`ASP302.OD1`/`ASP831.OD2`/`GLU738.OE2` as `donor_pi`; and aliphatic `ASN85.CB` (`3G5H`) as `amide_pi`. All are downgraded to `interaction_type = candidate` with explicit `ARTIFACT:` notes in [`act_f03_pandamap_contacts_schema.tsv`](act_f03_pandamap_contacts_schema.tsv) and excluded from Panel C.
   - **H-bond, nonpolar, and water-bridge policies:** PandaMap uses a `100°` H-bond cutoff (vs. `ACT`'s `120°`) and `5.5 Å` `alkyl_pi` cutoff (vs. `ACT`'s `4.0 Å` nonpolar screen). Without H coordinates, all PandaMap `hydrogen_bonds` and `3G5H` `water_bridges` (which store water-leg distances, not `4.38–7.41 Å` direct pairs) are typed `candidate` in `act_f03_pandamap_contacts_schema.tsv` per [`../proposals/ACT-active-site-architecture.md`](../proposals/ACT-active-site-architecture.md).

---

## 2. Pure-Vector Comparative Functional-Group Plate (`ACT/act_f06_comparative_functional_groups.svg`)

[`act_f06_comparative_functional_groups.svg`](act_f06_comparative_functional_groups.svg) is a 100% pure-vector (`0` embedded `<image>` rasters), editable sans-serif, white-background, colorblind-safe 3-panel SVG driven by committed [`../NEXT-E/results/functional_group_convergence_pilot.md`](../NEXT-E/results/functional_group_convergence_pilot.md) TSVs and [`act_f03_pandamap_contacts_schema.tsv`](act_f03_pandamap_contacts_schema.tsv):
- **Panel A (Heme-Frame Hydroxyl Atlas):** Signed distal height `z` (Å) vs. in-plane radius `r` (Å) in the unpooled 24-atom heme macrocycle frame (`ylim` expanded to `−11.5..+12.2 Å` so all `≤ 12 Å` background controls remain unclipped), separating `Mt_S308` vs. bimodal `Ge_S310` (`AF3` `m0–4`, `M2`) and `8E83_A` (`41.2°` tilt) vs. `8E83_B` (`40.4°` tilt, `E1`).
- **Panel B (Aromatic Ring Geometry):** Ring-centroid separation (Å) vs. acute inter-plane angle (°) with ligand-frame lateral offset (`Å`) encoded by color (`cividis_r` vector colorbar) across all `34` `≤ 7 Å` pairs in the 8 Boltz-2.1 `M2` models, bold-outlined for the `3` PandaMap-audited WT `(2S)` models and annotating all `5` PandaMap `pi_pi_stacking`-labeled pairs (`Bc_PHE129`, `Bc_PHE117`, `Bc_PHE120`, `Mt_TYR212`, `Ge_PHE209`).
- **Panel C (Pure-Vector Functional-Group Fingerprint Matrix):** Separates ring carbons (`A-ring (C)`, `B-ring (C)`, `C-ring (C/O1)`) strictly from substituent oxygens (`C4=O`, `5-OH`, `7-OH`, `4'-OH`) plus `HEM cofactor` (`Omitted by PM`) across `BcIFS`, `MtCYP93C20`, and `GeCYP93C2` (`M2` Boltz-2.1, `n = 1`, excluding flagged `ARTIFACT:` rows, with an explicit Okabe–Ito vector legend).

## 3. Reproduction
```bash
# Offline pure-vector SVG regeneration from committed NEXT-E and ACT TSVs:
uv run ACT/build_act_f03_f06_figures.py --repo-root . --svg-only

# Full PandaMap v4.10.0 qualification run (isolated uv env @ 43bbdb27fa9a9548308015bad455e83f4cf2f8cd):
# Run `pandamap <cif> --ligand <ID> --chain <CH> --resnum <NUM> --diagrams pharmacophore matrix section --color-scheme publication --csv --json --report --validate --outdir <out>/<case> -o <out>/<case>/contacts.svg`
# for 1M17 (AQ4:A:999), 2CPP (CAM:A:422), 3G5H (YTT:A:397), and BcIFS/MtCYP93C20/GeCYP93C2 Boltz-2.1 (LIG1:L:1), then:
uv run ACT/build_act_f03_f06_figures.py --repo-root . --pandamap-out-dir /path/to/out \
  --cif-1m17 /path/to/1m17.cif --cif-2cpp /path/to/2cpp.cif --cif-3g5h /path/to/3g5h.cif \
  --cif-bcifs /path/to/bcifs.cif --cif-mt /path/to/mt.cif --cif-ge /path/to/ge.cif
```
