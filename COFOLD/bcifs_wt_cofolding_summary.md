# `BcIFS` (`WYV92565.1`) + `HEM` + `(2S)`-Naringenin Co-Folding Summary (`Boltz-2.1`)

> **Evidence & Provenance Disclosure (`M2` Predicted Model)**
> - **Engine:** Hosted **Boltz API (`boltz-2.1`)**, `livemode: true`, prediction ID `sab_pred_PlliMvRKizEVaNoIB9y0`, full server-side MSA, `num_samples = 1`.
> - **Model status:** All coordinates, distances, and contacts below are **`M2` predicted ferric/resting-state geometry** (not experimental `E1` crystal structures). Resting-state `Fe` distances are reported directly; no ferryl-oxo (`Fe(IV)=O`) atom was modeled or inferred.
> - **Processing & License Notice:** Executed via hosted Boltz API (`boltz-2.1`, user-supplied `BOLTZ_API_KEY`) with RDKit (BSD 3-Clause) and Gemmi post-processing.

---

## 1. Global Confidence & Binding Metrics

| Metric | Value | Notes |
| --- | --- | --- |
| `iptm` / `ligand_iptm` | **0.9715** | Protein–cofactor/ligand interface confidence (`0–1` scale) |
| `structure_confidence` / `ranking_score` | **0.9119** | Overall complex confidence (`0–1` scale) |
| `ptm` | **0.8952** | Global fold confidence (full-length 531 aa including N-terminal TM leader) |
| `complex_iplddt` / `complex_plddt` (`0–100` scale) | **91.72** / **89.70** | Reported as `0.9172` / `0.8970` on `0–1` scale in Boltz JSON; catalytic domain (`43–531`) mean pLDDT **91.23**, N-terminal leader (`1–42`) **69.11** |
| Heme (`B:HEM`) mean / min pLDDT | **94.56** / **83.86** | Canonical heme placement |
| `(2S)`-Naringenin (`L`) mean / min pLDDT | **85.07** / **78.77** | 3D chirality verified **`(2S)`** (`O=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21`) |
| Severe steric clashes (`< 2.0 Å`) | **0** | No heavy-atom clashes `< 2.0 Å` |
| Boltz `binding_confidence` | **0.5439** | Hosted `boltz-2.1` binder score (`optimization_score`: `0.1144`) |

---

## 2. Heme & Proximal-Loop QC (`BcIFS` vs. `5YLW` & `8E83`, Global-Core Cα Fit)

| Geometry Metric | `BcIFS` (`Boltz-2.1`, `M2`) | `5YLW` Chain A (`E1` canonical plant P450) | `8E83` Chain A (`E1` `CYP93C20` outlier) |
| --- | --- | --- | --- |
| Axial Cys | `Cys464` (pLDDT `96.57`) | `Cys437` | `Cys449` |
| Heme tilt vs. reference | **5.76°** (vs. `5YLW`) | 0° (global PDB median `6.8°`) | **52.96°** (vs. `8E83`) |
| Proximal Cys-loop 11-res Cα RMSD (`456–466`) | **1.41 Å** (vs. `5YLW`) | 0 Å | **11.49 Å** (vs. `8E83`) |
| Heme Fe shift after core Cα alignment | **1.58 Å** (vs. `5YLW`) | 0 Å | **7.06 Å** (vs. `8E83`) |
| `Fe–Sγ` (`Cys464.SG`) distance | **3.046 Å** *(unrestrained M2 caveat)* | `2.343 Å` (PDB median `2.342 Å`) | `2.561 Å` |
| Signed `Fe` out-of-plane (`Fe OOP`, `N₄` plane, distal `+`) | **`+0.217 Å`** *(distal inversion vs AF3 `-0.115 Å`)* | — | — |

- **Summary:** `BcIFS` co-folded with heme + `(2S)`-naringenin adopts a canonical `5YLW`-like heme orientation (`5.76°` tilt, `1.41 Å` proximal-loop RMSD) and an intact heme-propionate contact network (`Arg140` `2.48 Å`, `Trp136` `2.69 Å`, `Arg462` `2.69 Å`, `Arg111` `2.71/2.89 Å`, `His396` `3.12 Å`), diverging from the `8E83` displaced-heme crystal geometry (`52.96°` tilt, `11.49 Å` proximal-loop RMSD).
- **Unrestrained `Fe–Sγ` geometry caveat (`M2`):** Because no explicit covalent `Fe–Sγ` coordination restraint was imposed, `Fe–Sγ` relaxed to `3.05 Å` (`~0.7 Å` longer than crystal heme-thiolate bonds) and `Fe` shifted distally (`+0.217 Å` above the 4-atom `N₄` plane, opposite AF3's proximal `-0.115 / -0.153 Å`), shortening distal ligand-to-`Fe` distances by `~0.2–0.4 Å`.
- **Pre-heme `Ser456` context:** Rare `Ser456` (`pLDDT 94.78`) in `SFGSGRRICIG` sits on the proximal side (`6.54 Å` from `Fe`, `7.90 Å` from naringenin), consistent with a proximal-loop structural position rather than direct distal substrate contact.

---

## 3. `(2S)`-Naringenin Catalytic Geometry & 3D PLIF Contacts

`(2S)`-Naringenin binds on the **distal** catalytic face of heme (`+3.37` to `+6.93 Å` above the `N₄` plane; centroid `+5.15 Å`). Across all 20 heavy atoms, **`C3` (`CH₂`) — the proposed C–H abstraction site initiating 2,3-aryl migration (1,2-aryl shift) — is the closest ligand atom to heme `Fe`**:

*(IUPAC ↔ mmCIF ligand atom map for `bcifs_wt_plif_interactions.csv` / `bcifs_wt_geometry_qc.json`: `C3 = C31`, `C2 = C32`, `C4 = C18`, `O4 = O13`, `O1 = O17`, `C7 = C26`, `O7 = O15`, `O5 = O16`, `C1' = C30`, `C3' = C19`, `C6' = C24`, `O4' = O14`.)*

| `(2S)`-Naringenin Atom / Group | Distance to Heme `Fe` (Å) | Height Above Heme `N₄` Plane (Å, distal `+`) | Mechanistic Context |
| --- | ---: | ---: | --- |
| **`C3` (`CH₂`, C-ring)** | **4.333** *(closest atom)* | `+3.560` | Proposed initial H-abstraction site for 2,3-aryl migration (1,2-aryl shift) |
| `C4` (`C=O`, C-ring) | 4.729 | `+4.603` | `O4` (`4.914 Å`) lies `3.30 Å` from I-helix `Thr330.CG2` |
| **`C2` (chiral `(S)` center)** | **5.059** | `+3.374` | Stereocenter bearing the migrating B-ring |
| `O1` (C-ring ether) | 5.469 | `+3.792` | Faces distal heme periphery |
| **`C1'` (B-ring ipso C)** | **6.445** | `+4.077` | Migrating aryl bond (`C2–C1' → C3–C1'`) |
| `O5` (`5-OH`, A-ring) | 6.441 | `+6.608` | Points toward I-helix groove |
| `O7` (`7-OH`, A-ring) | 8.613 | `+6.930` | Candidate H-bond to `Asp322.OD1` (`2.42 Å`) |
| `O4'` (`4'-OH`, B-ring) | 10.438 | `+6.039` | Points toward upper pocket wall (`Phe117` `3.91 Å`, `Leu222` `4.34 Å`) |

### Key Pocket Contacts (PLIF + `≤ 4.0 Å` Heavy-Atom Contacts)

| Residue (Chain A) | pLDDT | Contact Class | Closest Contact (Å) | Role in Predicted Pose |
| --- | ---: | --- | --- | --- |
| `Asp322` | 94.19 | Candidate H-bond (2 contacts) | `OD1–O7(7-OH)` **2.42** (`O–O7` 3.39) | Primary polar anchor orienting the A-ring (unprotonated distance candidate) |
| `Val326` | 92.26 | Hydrophobic (7 contacts) | `CG2–C7` **3.17** (3.17–3.98) | I-helix aliphatic clamp against A-ring |
| `Thr330` | 93.20 | Polar/vdW contact | `CG2–O4(C=O)` **3.30** | Conserved I-helix groove bordering C-ring carbonyl |
| `Phe129` | 92.94 | Hydrophobic (5 contacts) | `CE1–C3'` **3.39** (3.39–3.90) | Aromatic wall framing the migrating B-ring |
| `Leu391` | 96.04 | Hydrophobic (2 contacts) | `CD1–C6'` **3.43** | Distal B-ring hydrophobic clamp (`SRS5` `ExxR + 8`) |
| `Arg111` | 95.32 | Polar/vdW (3 PLIF hits on `CZ`/`CD`) + heme prop. | `CZ–C3'` **3.55** | Bridges heme propionate (`2.71 Å`) and B-ring edge (note PLIF labels `CZ` as `hydrophobic`) |
| `Ser128` / `Leu506` | 93.51 / 93.91 | Nonpolar contacts | **3.67** / **3.70** | Pocket floor/ceiling packing |
| `Leu222` | 94.89 | Upper pocket rim (`4.34 Å`) | 4.34 to ligand (10.68 to `Fe`) | Input GenBank residue `Leu222` (vs. published `Lys222` in Zhao et al. Suppl. Fig. 72; clone verification open) sits at the upper pocket rim |
| `B:HEM` | 94.56 | Hydrophobic (8 contacts) | `C3–Fe` **4.33** | Direct distal presentation of `C3` over heme `Fe` |

---

## 4. Output Files

- **Tracked repository outputs (`COFOLD/`):**
  - `bcifs_wt_cofolding_summary.md` (this report)
  - [`bcifs_wt_geometry_qc.json`](bcifs_wt_geometry_qc.json) (heme & catalytic geometry QC JSON)
  - [`bcifs_wt_plif_interactions.csv`](bcifs_wt_plif_interactions.csv) (3D PLIF interactions table)
- **Local-only raw artifacts (excluded from Git per repository `.gitignore` / raw-archive policy):**
  - `bcifs_hem_naringenin_boltz_api_model.cif`, `naringenin_pose.sdf`, `bcifs_hem_naringenin_boltz_api_confidences.json`, `inference_metadata.json`, `plif_summary.json`, `pose_plif.csv`
