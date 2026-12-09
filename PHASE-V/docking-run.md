# Package X — AnyoneCanDock (`ACD`) Execution & Qualification Protocol (Not Yet Executed)

**Sources:** [AnyoneCanDock (2026)](https://doi.org/10.1186/s13321-026-01306-2) and the [official ACD repository](https://github.com/nyelidl/anyone-docking/blob/main/README.md). Public CLI documentation lists `pip install anyonecandock`, `acd redock --receptor 4AGN`, `acd dock --receptor structure.cif --ligand-file ligand.sdf --name mylig`, and engines `-e vina|gnina|vinaxb`. Ferric and Compound I preparation checks are supported locally, but ACD is not a reactive force-field engine and Vina-GPU is documented as Colab-only. Pin the exact installed version at runtime (source releases may differ from PyPI) and inspect every subcommand's `--help` before running.

## 1. Environment Setup & Version Pinning (WS2 Workstation)

```bash
# Run from the repository root on WS2 (Linux GPU/CPU workstation)
micromamba create -n cyp-acd -c conda-forge python=3.11 pip -y
micromamba activate cyp-acd
mkdir -p results/acd/metadata
python3 -m pip index versions anyonecandock

# Set ACD_VERSION to an inspected available release before installing:
: "${ACD_VERSION:?Set an available inspected ACD release}"
python3 -m pip install "anyonecandock==${ACD_VERSION}"
python3 -m pip freeze > results/acd/metadata/pip-freeze.txt
acd --help > results/acd/metadata/acd-help.txt
acd redock --help > results/acd/metadata/redock-help.txt
acd receptor --help > results/acd/metadata/receptor-help.txt
acd dock --help > results/acd/metadata/dock-help.txt
```

## 2. Receptor & Reference Ligand Preparation

- **Coordinate and density inputs:** Run `uv run PHASE-V/audit_density_wwpdb.py --out-dir PHASE-V` to verify official wwPDB validation XML density (`RSCC`, `RSR`, `occupancy`) and mmCIF `Fe–Sγ` geometry; record SHA-256 hashes of every downloaded mmCIF/XML input used for docking.
- **Cofactor preservation:** Verify exact chain ID and reference ligand CCD code; remove crystallographic waters and additives as documented while preserving `HEM`, the proximal axial `Cys`, and the intended iron coordination state.
- **Explicit ligand selection:** Use explicit reference-ligand selection flags from `redock-help.txt` / `dock-help.txt`; do **not** rely on automatic ligand selection if it can select `HEM`. If the CLI cannot select the ligand explicitly, use the ACD local Python interface and archive exact settings.
- **Charge and iron typing:** Document actual atom typing, partial charges, and ferric preparation mode; stop if ferric heme typing is unsupported.

## 3. Redocking Execution

- **Development smoke controls:** After confirming explicit ligand selection, run `2CPP` (`CAM`, substrate control; example smoke command `acd redock --receptor 2CPP`) and `2H7Q` (`IMD`, partial occupancy `0.72`, heme-coordination setup control only — not part of the substrate gate) separately.
- **Production holdouts:** Build per-chain receptors and cognate reference ligands without ligand-pose leakage in blind arms; restrict native-ligand bounding boxes to oracle-assisted redocking only.
- **Engine & seed schedule:** Run Vina first, then GNINA separately if available (`3` independent seeds: `42`, `43`, `44`; `5` ranked poses per seed). Verify all CLI flags against saved help logs and archive exact commands, scores, prepared receptors, and failure logs. Never pool scores across engines or interpret docking scores as binding free energies.

## 4. Post-Run QC & Acceptance Gates

- **Receptor-prep / MD heme geometry checks:** Audit `Fe–Sγ` before vs. after receptor preparation and MD (provisional `> 0.2 Å` change flag) and heme heavy-atom displacement (`> 0.5 Å`). *(Rigid-receptor Vina/GNINA docking leaves receptor/heme coordinates fixed.)*
- **Ligand chemistry & clashes:** Verify atom/charge/bond-graph preservation, ligand stereochemistry, and protein/cofactor steric clashes (explicitly exempting intended axial coordination in `2H7Q`). Note that `PoseBusters` checks geometry/chemistry, not iron electronic state.
- **Pose accuracy:** Compute symmetry-aware receptor-frame ligand heavy-atom RMSD (`≤ 2.0 Å`, no ligand refit), reporting top-1 and top-5 success alongside typed active-site contacts (`Tyr96`/`CAM` H-bond in `2CPP`; `IMD` `Fe–N` coordination in `2H7Q` separately).
- **Primary holdout gate (`3/4`):** Preserve the original `3/4` valid holdout pass threshold (`≥ 3` of `4` frozen primary holdouts achieving top-5 heavy-atom RMSD `≤ 2.0 Å`) rather than silently shrinking the denominator to `3`.

## 5. Holdout Panel Freeze (`8X3E` Replacement) & Downstream MD Scope

- **Panel decisions ([`density.tsv`](density.tsv) & [`plant_p450_replacement_screen.tsv`](plant_p450_replacement_screen.tsv)):**
  - Exclude `8X3E` (`RSCC = 0.485`, `DCC_Rfree = 0.3166`, `Fe–Sγ = 2.694 Å`) from the primary holdout panel (stress-only).
  - Prefer `2VE3` Chain B (`RSCC = 0.989`, canonical `Fe–Sγ = 2.313 Å`, `1` clash) pre-run over Chain A (`RSCC = 0.987`, elongated `Fe–Sγ = 2.559 Å`, `0` clashes), archiving Chain A as sensitivity.
  - Because `7CB9` (`CYP76AH1` + miltiradiene `J6C`) also fails density (`RSCC = 0.574`, `6` clashes), select the 4th holdout explicitly before freezing: either **`6J95`** (*Arabidopsis thaliana* `CYP97A3` + retinal analog `RET`, `2.00 Å`, `RSCC = 0.927`, `0` clashes — noting elevated `Fe–Sγ = 2.581 Å` and analog vs. native β-carotene) or a verified non-plant eukaryotic/fungal substrate complex passing `RSCC ≥ 0.90` and canonical `Fe–Sγ`.
  - Complete `2CPP` substrate redocking and the `3/4` holdout gate before any AF3 receptor docking.
- **Compound I & MD / BioEmu2 scope:** Run Compound I as a separate preparation/geometry branch only after ferric benchmarks pass (resting/Compound I poses do not prove reaction barriers). Do **not** initialize MD from Boltz-2.1 models with elongated `Fe–Sγ` (`3.006–3.059 Å`; see [`../NEXT-E/README.md`](../NEXT-E/README.md)); parameterize ferric/Compound I states with a validated heme force field (ACD docking charges are not MD parameters). Run conventional MD first, then `BioEmu2` initialization under an equal aggregate simulation wall-clock/ns budget, tracking convergence and preparation failures.
