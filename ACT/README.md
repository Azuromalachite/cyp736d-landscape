# ACT — Active-Site Crosswalk, Ligand Conformer & PandaMap Pilots

- **Study ID:** `ACT`
- **Phase / Program:** `Phase V / Active-Site, Ligand & PandaMap Pilots`
- **Status:** `partial`
- **Evidence Tier:** `E1`, `E2`, `M2` (crystal control coordinates, curated flavanone assays, and force-field/co-folding models)
- **Runtime:** `uv_pep723` (PEP 723 inline-dependency scripts via `uv run`)

## Plain-Language Summary

`ACT` holds three completed bounded active-site pilots under [`../proposals/ACT-active-site-architecture.md`](../proposals/ACT-active-site-architecture.md): (1) the `ACT-R01/R02` `BcIFS` crosswalk (`WYV92565.1` ↔ `OP413819`, confirming `Leu222`/`Thr330`/`Ser456`), `2CPP` (`1.63 Å`) positive-control check (`E1`), and canonical `(2S)`-naringenin (`CID 439246`) atom map; (2) the `ACT-R08` Part B/C 3-seed `RDKit ETKDGv3`/`MMFF94s` conformer audit (`M2`, verifying `(2S)/(2R)` mirror symmetry and `+12.926 kcal/mol` vacuum `5-OH···O=C4` rotation cost) and `6`-substrate assay curation (`E2`); and (3) the `ACT-F03/F06` PandaMap `v4.10.0` qualification QC and pure-vector 3-panel SVG plate. PandaMap matched `Bio.PDB` direct distances (`≤ 0.0049 Å`, `83/83`) but is disqualified as a canonical P450 geometry engine due to `5/5` `HEM` cofactor omission, a `BcIFS` polar-contact false negative (`ASP322.OD1–O7`, `1/2` recall), `5.5 Å` `pi_pi_stacking` over-labeling, and chemical-typing artifacts.

**Scope & non-claims:** Status remains `partial` because `ACT-R03–R12` receptor modeling, docking (`ACT-R08` Parts A/D), MD, and QM calculations remain `proposed` pending [`../ACT-BENCH/README.md`](../ACT-BENCH/README.md) and [`../PHASE-V/docking-run.md`](../PHASE-V/docking-run.md). Boltz-2.1 models in `ACT-F03` are `n = 1` with elongated `Fe–Sγ = 3.032–3.046 Å` (`M2`), vacuum `MMFF94s` conformers are not solution free energies, and unreleased `IgCYP736D1` (`AB538229`) phenotypes are not transferred to `BcIFS`.

## Files

| File | Description |
| :--- | :--- |
| [`act_f03_f06_visualization_pilot.md`](act_f03_f06_visualization_pilot.md) | `ACT-F03/F06` PandaMap `v4.10.0` qualification QC report and pure-vector 3-panel SVG documentation. |
| [`act_r01_r02_crosswalk.md`](act_r01_r02_crosswalk.md) | `ACT-R01/R02` `BcIFS` crosswalk (`Leu222` vs. `Lys222`), `2CPP` control verification (`E1`), and `(2S)`-naringenin atom-map summary. |
| [`act_r08_ligand_pilot.md`](act_r08_ligand_pilot.md) | `ACT-R08` Part B (3-seed `ETKDGv3`/`MMFF94s` conformer audit, `M2`) and Part C (`6`-substrate assay curation, `E2`) report. |
| [`build_act_f03_f06_figures.py`](build_act_f03_f06_figures.py) | PEP 723 (`uv run`) script auditing PandaMap outputs, mapping `5` P450 complexes to the `19`-column contact schema, and rendering the SVG (`--svg-only` runs offline). |
| [`run_act_r08_ligand_pilot.py`](run_act_r08_ligand_pilot.py) | PEP 723 (`uv run`, `rdkit`) script generating the shared scaffold atom map, 3-seed conformer tables, and `6`-substrate curation table. |
| [`act_f06_comparative_functional_groups.svg`](act_f06_comparative_functional_groups.svg) | Pure-vector (`0` embedded rasters), colorblind-safe 3-panel comparative plate (heme-frame hydroxyls, aromatic rings, functional-group matrix). |
| [`act_f03_pandamap_qualification_qc.tsv`](act_f03_pandamap_qualification_qc.tsv) | `6`-complex PandaMap precision, `Bio.PDB` polar recall, cofactor coverage, and detector-artifact QC table. |
| [`act_f03_pandamap_contacts_schema.tsv`](act_f03_pandamap_contacts_schema.tsv) | `75`-row, `19`-column standardized P450 contact table across the `5` audited P450 complexes (`ARTIFACT:` rows downgraded to `candidate`). |
| [`naringenin_atom_map.tsv`](naringenin_atom_map.tsv) | `12`-row canonical `(2S)`-naringenin (`CID 439246` / CCD `NAR`) atom-role map. |
| [`act_r08_shared_scaffold_atom_map.tsv`](act_r08_shared_scaffold_atom_map.tsv) | `13`-row shared flavanone scaffold atom map across `(2S)`-/`(2R)`-naringenin and `(2S)`-liquiritigenin (prochiral `C3` H tagged `per_conformer_3D_CIP`). |
| [`act_r08_ligand_conformer_summary.tsv`](act_r08_ligand_conformer_summary.tsv) | `9`-row per-seed (`42`, `43`, `44`) conformer ensemble summary (`ΔE_ax − eq`, `5-OH` chelation penalty). |
| [`act_r08_ligand_conformers_per_basin.tsv`](act_r08_ligand_conformers_per_basin.tsv) | `77`-row deduplicated (`0.25 Å` all-atom RMSD) per-basin conformer energy and dihedral table. |
| [`act_r08_six_substrate_assay_curation.tsv`](act_r08_six_substrate_assay_curation.tsv) | `6`-substrate orthogonal flavanone perturbation curation (`E2`) reusing [`../MECH/substrate_assays.tsv`](../MECH/substrate_assays.tsv). |
| [`espmap_cyp736d_panel/README.md`](espmap_cyp736d_panel/README.md) / [`espmap_cyp736d_panel/espmap_cyp736d_summary.json`](espmap_cyp736d_panel/espmap_cyp736d_summary.json) | `espmap 0.3.2` DFT (`B3LYP/def2-TZVP`, `ρ = 0.002`) ESP panel across `5` CYP736D/IFS flavonoids (`(2S)/(2R)`-naringenin, `2-hydroxyisoflavanone`, `genistein`, `6-hydroxynaringenin`; `M2`). |
| [`espmap_nar_vs_liq/README.md`](espmap_nar_vs_liq/README.md) / [`espmap_nar_vs_liq/nar_vs_liq_compare.json`](espmap_nar_vs_liq/nar_vs_liq_compare.json) | `espmap 0.3.2` multi-conformer (`k = 3`, `B3LYP/def2-TZVP`, `ρ = 0.002`) `(2S)`-naringenin vs. `(2S)`-liquiritigenin paired site comparison (`11` homologous sites; `M2`). |
