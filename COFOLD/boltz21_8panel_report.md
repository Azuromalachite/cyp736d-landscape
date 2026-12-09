# Boltz-2.1 8-Complex Ternary Co-Folding Panel (`+ HEM + Naringenin`) — Mechanistic Audit (`M2`)

> **Evidence Disclosure (`M2`, Single-Sample `n = 1` Resting-State Models):**
> - All 8 ternary complexes (`protein + HEM + naringenin`) were predicted via the hosted **Boltz API (`boltz-2.1`, full server-side MSA, `livemode: true`, `num_samples = 1`, no user-supplied templates; Boltz-2.1 PDB training cutoff is mid-2023)**.
> - Ligand stereochemistry was pre-flighted with RDKit `ETKDGv3`: `(2S)`-naringenin (PubChem CID `439246`, InChIKey `FTVWIRXFELQLPI-ZDUSSCGKSA-N`, `C1[C@H](OC2=CC(=CC(=C2C1=O)O)O)C3=CC=C(C=C3)O`) and `(2R)`-naringenin mirror control (InChIKey `FTVWIRXFELQLPI-CYBMUJFWSA-N`, `C1[C@@H](OC2=CC(=CC(=C2C1=O)O)O)C3=CC=C(C=C3)O`).
> - **Physical QC & calibration caveats:** All distances are resting-state `Fe` distances (no ferryl-oxo species modeled). Unrestrained Boltz-2.1 elongates proximal `Fe–Sγ` to `3.02–3.05 Å` and displaces `Fe` distally (`+0.217 Å` above the `N₄` plane in `BcIFS WT`, opposite AF3's proximal `-0.115 / -0.153 Å`), which shortens distal `atom → Fe` distances by `~0.2–0.4 Å`. A matched `HEM`-only Boltz-2.1 baseline (`STR-R03-FU04`) and experimental `ACT-BENCH` holo-calibration (`STR-R03-FU05`) remain open, so single-sample mutant differences below are exploratory hypotheses.
> - **Column key:** `3D CIP` = Cahn–Ingold–Prelog 3D configuration at `C2`; `bind` = Boltz `binding_confidence`; `Tilt vs 5YLW` / `Loop vs 5YLW` = global-core Cα fit against `PDB 5YLW` Chain A.

---

## 1. Unified 8-Complex Comparison Table (`n = 1`, `M2`)

| Complex | 3D CIP | `ipTM` | `bind` | Lig pLDDT | Closest to `Fe` (Å) | `C3 → Fe` (Å) | `C2 → Fe` (Å) | `O4' → Fe` (Å) | `O7 → Fe` (Å) | Tilt vs `5YLW` (°) | Loop vs `5YLW` (Å) | Candidate Polar Contacts (`≤ 3.5 Å`) |
| --- | :---: | ---: | ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `BcIFS` WT + `(2S)`-Nar | `S` | 0.972 | 0.544 | 85.1 | `C3` (4.33) | 4.33 | 5.06 | 10.44 | 8.61 | 5.76 | 1.41 | `Asp322.OD1–O7` (2.42 Å) |
| `GeCYP93C2` + `(2S)`-Nar (legume IFS) | `S` | 0.972 | 0.554 | 84.0 | `C3` (4.18) | 4.18 | 4.27 | 9.43 | 9.12 | 3.07 | 1.02 | `Ser310.OG–O4` (3.10 Å), `Lys375.O` (backbone C=O)–`O4'` (2.87 Å), `Arg104.NE–O4'` (3.25 Å) |
| `MtCYP93C20` (`A0A072UMR6`, 99.8% core id to `8E83`) + `(2S)`-Nar | `S` | 0.979 | 0.376 | 87.6 | `C2` (4.67) | 4.99 | 4.67 | 9.55 | 9.07 | 1.98 | 0.80 | `Asp300.OD1–O7` (2.59 Å), `Lys373.O` (backbone C=O)–`O4'` (3.08 Å), `Arg104.NE–O4'` (3.10 Å) |
| `SaCYP736A107` + `(2S)`-Nar (biphenyl-4-hydroxylase ctrl) | `S` | 0.949 | 0.518 | 74.8 | `C6` (4.15) | 7.91 | 8.14 | 13.07 | 5.09 | 3.86 | 0.55 | `Asp296.OD1–O7` (2.47 Å), `Ser116.OG–O7` (2.45 Å) |
| `BcIFS L391A` + `(2S)`-Nar (SRS5 mut) | `S` | 0.969 | 0.466 | 80.9 | `C3` (4.19) | 4.19 | 5.71 | 9.75 | 9.75 | 6.00 | 1.25 | `Glu325.OE2–O7` (2.84 Å), `Ser128.OG–O5` (2.85 Å) |
| `BcIFS D322A` + `(2S)`-Nar (7-OH mut) | `S` | 0.968 | 0.531 | 82.6 | `C3` (4.34) | 4.34 | 5.73 | 10.14 | 9.91 | 5.01 | 1.44 | `Glu325.OE2–O7` (2.71 Å, alt. H-bond), `Ser128.OG–O5` (2.84 Å) |
| `BcIFS V326A` + `(2S)`-Nar (I-helix mut) | `S` | 0.974 | 0.625 | 90.5 | `C2` (4.22) | 4.35 | 4.22 | 9.45 | 8.38 | 5.38 | 1.29 | `Asp322.OD1–O7` (2.42 Å) |
| `BcIFS` WT + `(2R)`-Nar (enantiomer ctrl) | `R` | 0.969 | 0.597 | 83.6 | `C3` (3.95) | 3.95 | 5.02 | 9.90 | 8.39 | 5.82 | 1.38 | `Asp322.OD1–O7` (2.42 Å), `Glu325.OE1–O5` (3.07 Å) |

---

## 2. Mechanistic Findings & Modeling Limitations (`M2`)

1. **Within-family regioselectivity difference (`BcIFS` vs. `SaCYP736A107`):**
   - In biphenyl-4-hydroxylase `SaCYP736A107` (same `CYP736` family, lacking both `Val326` and `Leu391`), `(2S)`-naringenin flips orientation so that aromatic A-ring `C6` sits `4.15 Å` from `Fe` while `C3` shifts to `7.91 Å` (`C2 = 8.14 Å`, ligand pLDDT `74.8`).
   - By contrast, monocot `BcIFS` (`CYP736D`) and both legume IFSs (`GeCYP93C2`, `MtCYP93C20`) place `C3`/`C2` at `4.18–4.99 Å` above heme `Fe`.
2. **Predicted `GeCYP93C2` catalytic-groove contacts and canonical `MtCYP93C20` geometry with substrate bound:**
   - Boltz-2.1 places `GeCYP93C2 Ser310.OG` `3.10 Å` from `C4=O` (consistent with mutagenesis implicating `Ser310`), alongside `Arg104.NE` (`3.25 Å`) and backbone carbonyl `Lys375.O` (`2.87 Å`) near B-ring `4'-OH`, with `C3 → Fe = 4.18 Å`.
   - With both `HEM` and `(2S)`-naringenin bound, full-length `MtCYP93C20` (`A0A072UMR6`, `99.80%` catalytic-core identity to `8E83`, [`STR-R03/cyp93c20_8e83_crosswalk.tsv`](../STR-R03/cyp93c20_8e83_crosswalk.tsv)) maintains canonical `5YLW`-like heme geometry (`1.98°` tilt, `0.80 Å` proximal-loop RMSD vs `5YLW`).
3. **Exploratory single-point mutations (`n = 1` — `binding_confidence` does not rank catalytic competence):**
   - Across `BcIFS` WT, `L391A`, `D322A`, and `V326A`, `C3 → Fe` remains tightly clustered (`4.19–4.35 Å`) without replicate variance. While `L391A` yields the lowest `BcIFS` `binding_confidence` (`0.466`) and ligand pLDDT (`80.9`) with `C2` shifting to `5.71 Å`, active legume IFS `MtCYP93C20` scores even lower (`0.376`), `V326A` increases `binding_confidence` (`0.625`) and pLDDT (`90.5`) while shifting `C2` closer (`4.22 Å`), and `D322A` forms an alternative distance contact `Glu325.OE2–O7` (`2.71 Å`). All contacts are unprotonated Euclidean distance candidates (`≤ 3.5 Å`), and rigid-body transfer of the Boltz-2.1 `(2S)`-naringenin pose into `AF3` WT produces a `1.81 Å` clash with `Asp322.OD1` (`af3_11panel_summary.json`), reflecting local pocket adaptation between holo-AF3 and ligand-bound Boltz-2.1.
4. **Enantiomer control (`(2R)`-naringenin) — stereoselectivity limitation (`M2`):**
   - Static resting-state co-folding places `(2R)`-naringenin in the distal pocket (`C3 = 3.95 Å`, `bind = 0.597`). Ground-state co-folding captures gross regioselective pocket orientation (`C3` vs. `C6`) but cannot resolve stereoelectronic C–H abstraction / `2,3`-aryl migration (`1,2`-aryl shift) barriers between enantiomers, which require experimental kinetics (`E2`) or Compound I QM/MM transition-state calculations.
