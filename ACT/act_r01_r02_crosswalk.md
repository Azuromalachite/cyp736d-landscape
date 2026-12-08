# ACT-R01 / ACT-R02 — Accession Crosswalk, Residue Verification, & `(2S)`-Naringenin Atom Map

Parent roadmap: [`proposals/ACT-active-site-architecture.md`](../proposals/ACT-active-site-architecture.md). Verified from live NCBI GenBank (`OP413819`), NCBI Protein (`WYV92565.1`), PubChem (`CID 439246`), and RCSB PDB (`2CPP`) records (archived in `SEED-R02/provenance_summary.json` and `ACT-BENCH/bench_r01_audit.json`).

## 1. `BcIFS` Accession Crosswalk (`ACT-R02`)

Target enzyme: *Iris domestica* (formerly *Belamcanda chinensis*) isoflavone synthase (`BcIFS`, subfamily `CYP736D`, Zhao et al. 2026, [Nature Communications](https://doi.org/10.1038/s41467-026-74916-x)).

| Identifier | Source | Length | Sequence SHA-256 (12-char) | Pos 222 | Pos 330 | Pos 456 | Axial Cys | Crosswalk Status |
| :--- | :--- | :---: | :--- | :---: | :---: | :---: | :---: | :--- |
| `WYV92565.1` | NCBI Protein / `MIN-R02/bcifs_wyv92565.fasta` | 531 aa | `584ee5aa4dda` | **`L` (`Leu222`)** | **`T` (`Thr330`)** | **`S` (`Ser456`)** | `Cys464` (`SFGSGRRICIG`) | Verified primary anchor |
| `OP413819` | NCBI Nucleotide (CDS `1..1596`, `/protein_id="WYV92565.1"`) | 531 aa | `584ee5aa4dda` | **`L` (`Leu222`)** | **`T` (`Thr330`)** | **`S` (`Ser456`)** | `Cys464` (`SFGSGRRICIG`) | **100% exact SHA-256 match** |

### Resolution of the `Lys222` vs. `Leu222` Discrepancy
- Zhao et al. (2026, [PMC13454174](https://pmc.ncbi.nlm.nih.gov/articles/PMC13454174/), Supplementary Fig. 72) cite `Lys222`, `Thr330`, and `Ser456`, whereas both `OP413819` and `WYV92565.1` encode **`Leu222`** (`RELLTLL`), **`Thr330`** (`EVFMDTLRT`), and **`Ser456`** (`SFGSGRRICIG`).
- Nearest lysine residues in `WYV92565.1` are `Lys209` (`GEGKEVE`), `Lys216` (`EFWKNTR`), `Lys238` (`PLLKPFD`), and `Lys247` (`GVRKRIK`).
- **Safeguard:** Do not apply an unverified offset or assign `Leu222` as a substrate contact until Supplementary Fig. 72 and the assay construct sequence are inspected directly (`ACT-R01`).

## 2. Positive Control Coordinate Verification (`2CPP`, P450cam)
- Verified directly from RCSB PDB [`2CPP`](https://www.rcsb.org/structure/2CPP) (`1.63 Å`) mmCIF coordinates (`ACT-BENCH/bench_r01_audit.json`; evidence tag **`E1`**, observed experimental coordinates per [`ACT-active-site-architecture.md`](../proposals/ACT-active-site-architecture.md)):
  - **Heme state:** 5-coordinate high-spin (`Fe–Sγ = 2.20 Å`, `Signed Fe OOP = +0.43 Å`, where `OOP` is Fe displacement from the heme N4 plane with `+` = proximal toward Cys Sγ and `-` = distal; no distal water).
  - **Substrate (`CAM`, camphor, 11 heavy atoms, occupancy `1.00`):** **`CAM.O → Tyr96.OH = 2.65 Å`**, **`CAM.C5 → Fe = 4.21 Å`**.

## 3. Canonical `(2S)`-Naringenin Atom Map (`ACT-R02`)
- **PubChem CID:** [`439246`](https://pubchem.ncbi.nlm.nih.gov/compound/439246) (`(2S)`-naringenin, verified via PubChem PUG-REST)
- **Isomeric SMILES (PubChem canonical):** `C1[C@H](OC2=CC(=CC(=C2C1=O)O)O)C3=CC=C(C=C3)O` (equivalent form: `O=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c12`)
- **InChIKey:** `FTVWIRXFELQLPI-ZDUSSCGKSA-N`
- Full atom-role table (including C-ring ether `O1` and RCSB CCD `NAR` atom names) archived in [`naringenin_atom_map.tsv`](naringenin_atom_map.tsv).

## 4. Remaining Scope (`ACT-R01`, `ACT-R03`–`ACT-R12`)
- `ACT-R01` supplementary figure/construct inspection (`Zhao et al. 2026` Supplementary Fig. 72) remains `partial_pending_supplement`.
- `ACT-R03`–`ACT-R12` (heme-containing receptor modeling, docking, Compound I geometry, and dynamics) remain `proposed` pending `ACT-BENCH-R02`–`R05` qualification and external docking/co-folding tooling.
