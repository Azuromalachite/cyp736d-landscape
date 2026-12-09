# cyp736d-landscape

Quantitative structural baseline (`STR-R01`, `STR-R02`) and evolutionary sequence audit (`MIN-R01`, `MIN-R02`) testing whether the displaced heme configuration reported in the legume isoflavone synthase crystal structure `CYP93C` (PDB `8E83`, *Medicago truncatula*) represents an exceptional outlier against the global experimental P450 PDB background, alongside an evolutionary sequence boundary audit of the convergently evolved monocot isoflavone synthase `CYP736D` (`BcIFS` / `WYV92565.1`, *Iris domestica*, formerly *Belamcanda chinensis*).

---

## Scientific Context

Isoflavone biosynthesis via oxidative 1,2-aryl migration of flavanones evolved independently in legumes (`CYP93C`), monocots of the iris family (`CYP736D`, e.g., `BcIFS`), and wheat (`TaCYP71F53`), whereas flavanone 6-hydroxylases such as safflower `CtF6H` (`CYP706S4` / `CtCYP296`) act on the same flavanone substrate without aryl migration.

The `2.00 Å` crystal structure of *Medicago truncatula* `CYP93C` (`8E83`) sparked a mechanistic debate (Wang vs. Poulos) over whether its displaced, tilted heme and elongated proximal `Fe–Sγ` bond reflect an evolved catalytic specialization for aryl migration or a crystallization-induced inactive conformation associated with proximal sulfate (`SO4`) binding. Rather than jumping directly to docking or molecular dynamics, Phases I and II establish the empirical structural background across experimental P450s and map the surrounding `CYP736` sequence space.

---

## Repository Structure

```text
STR-R01/   Reproducible structural audit of 8E83 vs. 5YLW, 4G46, 4G47, 7TEF, 1DT6
STR-R02/   Global PDB P450 heme geometry atlas (511 chains / 279 PDBs / 159 non-redundant background CYPs)
MIN-R01/    PF00067-validated functional seed panel across CYP736, CYP93C, and tracked external targets
MIN-R02/    UniRef100 MMseqs2 homology search, top-4 P0 hit audit, pre-heme Ser456 & BLOSUM62 insertion scan
SEED-R01/   CYP736D seed register tracking verified anchors, supplement-pending targets, and Akashi INSDC status
STR-R03/    55-model AF3 Server heme-bound CYP panel, template manifest, propionate contacts & 8E83 crosswalk
COFOLD/     Holo-AF3 global-core/IDR/pocket audit & 8-complex Boltz-2.1 ternary (+HEM + naringenin) panel
proposals/  Consolidated NEXT convergence & metabolite-guided discovery roadmap (10 bundles, 60 tasks)
NEXT-I-III/ Packages I-III evidence foundation: reaction assays, chemotaxonomic atlas & CYP736 snapshot audit
NEXT-E/     Blind 3Di/SRS falsification pilot (25 structures), RICE-R02..R04 CYPome/pocket audit & Boltz-2.1 M2 comparison
MECH/       Package VII: Akashi et al. 2026 IgCYP736D1 biochemical/kinetic curation & live INSDC accession audit
CYP71F/     Package VIII: TaCYP71F53/TaCYP71C164 verification, exhaustive grass/Iridaceae screens, Kimura-NJ tree, UniRef100 curves & 6 HMMER3 profiles + LOOCV
PHASE-V/    Packages X, XIII, XVI: wwPDB density/mmCIF Fe–Sγ audit, 27-entry plant screen, CYP736 panel, 26/26 verified references & rice CYP84A placement
```

*(Raw `.cif` / `.cif.gz` coordinate files are excluded by `.gitignore` and fetched reproducibly from RCSB PDB.)*

### Evidence Tier Legend
- **`E1`:** Experimental 3D structure / real-space electron density (e.g., PDB `8E83`, `5YLW`).
- **`E2`:** Literature-curated direct biochemical/recombinant enzymatic assay (`E2_in_vivo` = whole-cell/plant bioconversion; `E2_partner` = required redox partner such as `LjCPR1`).
- **`M2`:** Computational structural model (AF3 Server, AlphaFold DB v6, or Boltz-2.1 co-folding; hypothesis-generating, not catalytic proof).
- **`H` / `H_function`:** Sequence homology / phylogenetic assignment without direct individual enzymatic assay proof.

---

## Key Empirical Findings

### 1. `STR-R01` — `8E83` vs. Canonical & Rebuttal References
- **Extreme heme tilt and iron displacement relative to `5YLW`:** Superposing the conserved 16-residue proximal Cys-loop + L-helix `Cα` core (`Cys-2 .. Cys+13`) onto canonical plant P450 `5YLW` Chain A yields Fe shifts of `0.21–0.35 Å` and heme normal tilts of `3.3°–6.9°` across all reference structures (`4G46`, `4G47`, `7TEF`, and `3.00 Å` historical reference `1DT6`). In contrast, **`8E83` is shifted by `3.56 Å` (Chain A) / `3.46 Å` (Chain B) and tilted by `41.6°` (Chain A) / `41.3°` (Chain B)**, with its heme–L-helix angle dropping to `50.4° / 49.9°` (vs. `71.3°–85.0°` in references).
- **Elongated proximal `Fe–Sγ` (`Cys449`) despite an explicit `_struct_conn` link:** `8E83` exhibits `Fe–Sγ = 2.561 Å` (Chain A) and `2.622 Å` (Chain B), compared with `2.288–2.394 Å` in `4G46`, `4G47`, `5YLW` (`2.343 Å`), and `7TEF` (`2.394 Å`), and `2.461 Å` in lower-resolution `1DT6` (`3.00 Å`). Iron is slightly displaced distally (`-0.087 / -0.080 Å`), whereas high-resolution references dome proximally (`+0.083` to `+0.238 Å`).
- **Proximal `SO4 601` perturbation of `Arg446` and `Arg447`:** `SO4 601` directly H-bonds the proximal Cys-loop in both chains (`Arg447.NE → SO4 601.O4` at `2.72 Å`, `Gly443.N` at `2.76 Å`, `Gly445.N` at `2.83 Å`, `Arg446.N` at `2.97 Å` in Chain A; `Arg447.NE` at `2.63 Å` and `Arg446.NH1 → SO4 601.O3` at `3.08 Å` in Chain B). In Chain B (`Cα` RMSD vs. Chain A = `0.798 Å` across 456 `Cα`), `Arg446.NH1` swings away from heme propionate `O1D` (`2.65 Å` in Chain A → `5.49 Å` in Chain B), shifting D-propionate coordination onto backbone amides (`Leu439.N`, `Leu440.N`).
- See [`STR-R01/str_r01_audit.md`](STR-R01/str_r01_audit.md) and [`STR-R01/str_r01_audit.json`](STR-R01/str_r01_audit.json).

### 2. `STR-R02` — Global PDB P450 Heme Geometry Atlas
- **Dataset:** **511 heme chains** across **279 experimental PDB entries** (≤ 2.8 Å; 3 of 282 selected entries lacked a canonical `HEM`–`CYS` pair and are logged in [`STR-R02/skipped_entries.json`](STR-R02/skipped_entries.json)), representing **159 non-redundant UniProt CYP enzymes** (excluding `8E83`, mapped strictly to the proximal `Cys` polymer chain/domain to eliminate redox-partner double-counting).
- **Non-redundant background (`n = 159`, excluding `8E83`):**
  - **`Fe–Sγ`:** `p05 = 2.215 Å` · `p25 = 2.300 Å` · **`Median = 2.342 Å`** · `p75 = 2.398 Å` · **`p95 = 2.511 Å`** · `p99 = 2.721 Å` (consistent across ≤ 2.0 Å, aqua-coordinated `Water (HOH)`, and eukaryotic subsets; notably, the top 7 longest `Fe–Sγ` chains in the atlas, `2.707–2.956 Å`, all lack an explicit `_struct_conn` `FE–SG` link).
  - **Heme tilt vs. `5YLW`:** `p05 = 2.0°` · **`Median = 6.8°`** · `p95 = 13.8°` · `p99 = 18.6°` · **maximum outside `8E83` = `20.4°`** (`11.8°` among eukaryotic CYPs). **`8E83` (`41.6° / 41.3°`) and its Fe shift (`3.56 / 3.46 Å` vs. background `p99 = 1.15 Å`, max `1.24 Å`) are unmatched across the entire atlas.**
- **Proximal `SO4` comparison (deduplicated & within-enzyme paired tests, excluding `8E83` and distal-`SO4` chains such as `1PHE`):**
  - Per-UniProt deduplicated `SO4` near Cys-loop (`n = 15`) vs. no `SO4` (`n = 136`): median `Fe–Sγ` = **`2.302 Å`** vs. **`2.346 Å`** (Hodges–Lehmann Δ = `-0.034 Å`, 95% bootstrap CI `[-0.071, +0.037] Å`, two-sided Mann–Whitney U `p = 0.098`).
  - Within-enzyme paired Wilcoxon signed-rank test (`n = 11` enzymes crystallized with both states): median Δ = **`-0.008 Å`** (`p = 0.894`).
  - Thus, proximal `SO4` alone does not systematically stretch `Fe–Sγ` across unrelated P450s; the combined `41°` tilt, `3.5 Å` Fe shift, and `Arg446`–`SO4` swap in `8E83` remain globally unique in the PDB.
- See [`STR-R02/str_r02_summary.md`](STR-R02/str_r02_summary.md) and [`STR-R02/str_r02_heme_atlas.csv`](STR-R02/str_r02_heme_atlas.csv).

### 3. `MIN-R01` & `MIN-R02` — Validated Seed Panel & `CYP736D` (`BcIFS`) Sequence Boundary
- **Validated seed library (`MIN-R01`):** `15` tracked entries in [`MIN-R01/min_r01_seed_manifest.csv`](MIN-R01/min_r01_seed_manifest.csv): `8` `MIN-R01`-verified full-length P450 seeds passing automated `FxxGxRxCxG`, `ExxR`, Pro-rich hinge, length (`450–560 aa`), and 100%-identity deduplication gates (including `WYV92565.1` `BcIFS` and `8E83`'s *M. truncatula* `A0A072UMR6` / `Q49BZ0`), `1` `CYP71F-R01`-verified seed (`TaCYP71F53`, `ON108661.1` / `UPL51477.1` / `A0A3B6N0J1`), `4` Akashi 2026 *Iris* accessions confirmed unreleased on INSDC (`AB538229`, `LC177363`, `LC942400`, `LC942401`, live ENA 404 / NCBI 400 on `2026-12-09 UTC`), and `2` external genome-locus targets (`LjCYP736A2`, `CtF6H`/`CtCYP296`).
- **UniRef100 MMseqs2 (`6,947` hits) & Top-4 P0 audit:** Highest-identity hit to `WYV92565.1` (`BcIFS`, 531 aa) is `UPI00155A06C3` at **49.7% MMseqs2 identity** (rank #12 by E-value, `6.80e-139`; rank #1 by E-value is `A0A0G7ZNY2` at `5.79e-146`, `42.8%`). Recomputed with Needleman–Wunsch `BLOSUM62` affine-gap alignment, all four highest-identity hits (`UPI00155A06C3`, `UPI00155A9E82`, obsolete `A0A5B7AFN4` → UniParc `UPI0011B2A827`, and `A0A4S4E4Q8`) are **eudicots** (*Vitis riparia*, *Davidia involucrata*, *Camellia sinensis*) at `48.2–50.9%` aligned-column identity with canonical pre-heme `Pro` (`PFGSGRRGCPG` / `PFGAGRRGCPG`), Ala/Gly-rich I-helices (`AGSMDTSAT` / `AASMDTSAT` / `AASMDTSST`), and no `Gln/Glu` insertion. This `43–50%` gap matches the P450 Nomenclature Committee's family/subfamily boundary (`> 40%` family, `< 55%` subfamily).
- **Rare pre-heme `Ser456` variant:** `WYV92565.1` carries **`SFGSGRRICIG`** (`Ser456`). Across `236` motif-matching entries in the 250-entry UniProt `CYP736` set, **232 / 236 (98.3%) carry `Pro`** (`2 Leu`, `1 Ser` in *Picea glauca* `A0A0G7ZP13` at `42.0%` BLOSUM62 aligned-column identity, `1 Ala` in *Ziziphus jujuba* `A0A6P6G882` at `44.8%`).
- **Sequence-length differences (`BcIFS` vs. `CYP736A12` `A0A371G8U6`, `46.8%` BLOSUM62 aligned-column identity):** `WYV92565.1` has a **42-aa N-terminal leader** before `PLPPG` (residues `43–47`) and a polar/acidic `Gln/Glu`-rich internal region (`271–288`, containing `8-aa` `KQQQQHDR` and `4-aa` `GSVV` insertions).
- See [`MIN-R02/min_r02_summary.md`](MIN-R02/min_r02_summary.md), [`MIN-R02/bcifs_mmseqs2.md`](MIN-R02/bcifs_mmseqs2.md), and [`MIN-R02/top4_hits_summary.json`](MIN-R02/top4_hits_summary.json).

### 4. Phase III — `8E83` wwPDB Density (`E1`), Holo-AF3 55-Model Panel & Boltz-2.1 Ternary Co-Folding (`M2`)
- **Official wwPDB real-space density (`E1`):** `8E83`'s displaced heme (`RSCC 0.975 / 0.972`, `B 24.1 / 33.8 Å²`), `Cys449` (`0.969 / 0.931`), proximal Cys-loop (`mean RSCC 0.947`, 0 Chain A RSRZ outliers), and `A:SO4 601` (`RSCC 0.980`) are well-resolved in `2.00 Å` density, alongside `11.16%` global RSRZ outliers, 12 unmodeled meander residues (`422–430`, `435–437`), and mobile Chain B `Arg446/447` (`B 58.6 / 69.7 Å²`) where `Arg446–O1D` lengthens to `5.49 Å`. See [`STR-R01/wwpdb_density_summary.md`](STR-R01/wwpdb_density_summary.md).
- **Holo-AF3 55-model comparative panel (`M2`, template-guided):** All 11 AF3 Server jobs (`55` models) align closely to canonical `5YLW` under the `STR-R02` 16-residue core (`2.13°–9.09°` 5-model median tilt; `Fe–Sγ` median `2.218 Å`) and diverge from `8E83` (`35.19°–45.73°`), including full-length `MtCYP93C20` (`A0A072UMR6`, `99.80%` catalytic-core identity to `8E83` [`D265E`]; [`STR-R03/cyp93c20_8e83_crosswalk.tsv`](STR-R03/cyp93c20_8e83_crosswalk.tsv)). All 11 jobs retrieved `5YLW`/`6VBY`/`6B82` templates and zero retrieved `8E83` ([`STR-R03/template_manifest.tsv`](STR-R03/template_manifest.tsv)). See [`STR-R03/README.md`](STR-R03/README.md) (5-model medians) and [`COFOLD/af3_11panel_report.md`](COFOLD/af3_11panel_report.md) (`model_0` global-core & pocket motifs).
- **Boltz-2.1 8-complex ternary co-folding (`M2`, `n = 1` per complex):** Monocot `BcIFS` (`C3 → Fe = 4.33 Å`, `Asp322–O7 2.42 Å`, `Leu391 3.43 Å`) and legume IFSs (`GeCYP93C2 C3 = 4.18 Å`, `Ser310.OG 3.10 Å` from `C4=O`; `MtCYP93C20 C2/C3 = 4.67/4.99 Å`, canonical `1.98°` tilt) present `C3/C2`, whereas within-family biphenyl-4-hydroxylase `SaCYP736A107` flips `(2S)`-naringenin to A-ring `C6` (`4.15 Å`, `C3 = 7.91 Å`). Static resting-state co-folding still places `(2R)`-naringenin in the distal pocket (`C3 = 3.95 Å`), establishing an explicit `M2` stereoselectivity boundary. See [`COFOLD/boltz21_8panel_report.md`](COFOLD/boltz21_8panel_report.md) and [`COFOLD/README.md`](COFOLD/README.md).

### 5. Phase IV — `NEXT-E` Blind `3Di`/`SRS` Falsification Pilot & `NEXT-D` (`RICE-R02..R04`, `M2`)
- **Blind `3Di` stop-go verdict:** Across `25` CYP structures (`17` newly fetched AlphaFold DB v6 + `8` local `PDB`/`AF3`, `97.5%` 3D-vs-MSA correspondence on `Distal_10A`), exact-state raw Foldseek `3Di` fails blind `5OHXS` (`EXXR+8`, `n = 8`, exact `3Di` `J = 0.3333`, Fisher `p = 0.214` vs. `AA` `J = 0.8333`, Fisher `p = 0.071`) determinant recovery (`#30–42/434`; matched `AFDB` `Distal_10A` residual `+0.005`) and faces a `12.5–25.0%` `AF3`-vs-`AFDB` `Distal_10A` source-noise floor, whereas 3D heme-centered `Distal_10A` masking paired with site-level `AA` and steric volume hits unique `#1/14`. See [`NEXT-E/README.md`](NEXT-E/README.md) and [`PHASE-V/structural-alphabet.md`](PHASE-V/structural-alphabet.md).
- **`NEXT-D` (`RICE-R02..R04`) & matched Boltz-2.1 comparison (`M2`, `n = 1`):** Legume `CYP93C` and monocot `BcIFS` share a 2-lineage `SRS5`/`SRS6` `L–V–T` motif (`H`) absent in same-substrate rice `OsCYP93G1`/`OsCYP93G2` (`A–A–V`). Subsequent MSA K-helix verification in `PHASE-V/` revealed that `NEXT-E`'s sole regex `L–V–T` hit (`A0A0N7KM29` / `OsF5HL`) carries a `37`-aa internal K-helix/`SRS5` deletion (falsely matching upstream J-helix `ELKR`), establishing **`0/204` true `SRS5`/`SRS6` `L–V–T` triads** in the rice `UP000059680` CYPome. In unconstrained Boltz-2.1 (`+HEM +(2S)-NAR`, `0` clashes), `OsCYP93G1`/`OsCYP93G2` shift `C2` closer to Fe than `C3` (`Δ = −0.68/−0.69 Å`), opposite to `BcIFS` (`+0.73 Å`) and `GeCYP93C2` (`+0.09 Å`), while **7/7** Boltz-2.1 models (including `BcIFS + HEM`-only `STR-R03-FU04`) exhibit systematic axial `Fe–Sγ` elongation (`3.006–3.059 Å`), keeping `STR-R03-FU04/06` and `RICE-R03` `partial`.

### 6. Phase V-A (`MECH/` & `CYP71F/`) — Packages VII & VIII: Akashi `IgCYP736D1` Kinetics, `TaCYP71F53` Clade & *Iris pallida* `CYP736D` Homologs
- **Akashi et al. 2026 biochemical curation & live INSDC audit (`MECH/`):** Curated `IgCYP736D1` substrate specificity, stereoselectivity (`(2S)`-naringenin selective), apparent kinetics (`Km = 2.5 µM`, `Vmax = 18.7 mol/min/mol total P450`, `17.3–17.5×` `Vmax/Km` and `21.4 h` vs. `8.0 h` `30 °C` activity half-life over `GeCYP93C2`), and published `Ge→Ig` sequence correspondence (`S310→T314`, `L371→L375`, `K375→I379`). Live `MECH/fetch_accessions.py` (`2026-12-09 UTC`) verified `LjCPR1` (`AB433810.1` / `BAG68945.1`, `706 aa`) and confirmed all `4` *Iris* accessions (`AB538229`, `LC177363`, `LC942400`, `LC942401`) are unreleased on INSDC (ENA `404` / NCBI `400`). See [`MECH/README.md`](MECH/README.md).
- **Wheat `TaCYP71F53` verification, exhaustive proteome screens, `6`-profile HMMER3 LOOCV & *Iris pallida* `CYP736D` discovery (`CYP71F/`):** Verified `TaCYP71F53` (`ON108661.1`/`UPL51477.1`/`A0A3B6N0J1`, `503 aa`) and `TaCYP71C164` (`ON108660.1`/`UPL51476.1`/`A0A3B6MZH3;A0A453M8T6`, `521 aa`). Exhaustive `BLOSUM62` screening across `2,561` unique full-length CYPs in `7` grass/Iridaceae taxon sets yields `42` wheat, `10` *Brachypodium*, `4` barley, and `0` rice/maize `>60%` `TaCYP71F53` hits (supported by a `27`-tip `100`-bootstrap rooted Kimura-NJ tree with *Aegilops tauschii* `A0A453M9E2` at `99.8%`), while discovering `2` public *Iris pallida* `CYP736D` homologs (`A0AAX6DNM9`/`KAJ6813203.1`, `92.61%`; `A0AAX6DNI0`/`KAJ6793392.1`, `92.23%`, **`H`-tier**) conserving all `12/12` `BcIFS` landmarks and exact `T314`/`L375`/`I379` coordinates. Across `6` `pyhmmer` profiles (`29/29 = 100.0%` multi-seed LOOCV), the two-stage `D_minus_nonD_bits > 0` criterion isolates exclusively those `2` *I. pallida* proteins (`+522.9` / `+521.9` bits; `0 / 2,267` held-out false positives). See [`CYP71F/README.md`](CYP71F/README.md).

### 7. Phase V-B (`PHASE-V/`) — Packages X, XIII & XVI: Docking Density Gate, `CYP736` Panel & Rice `CYP84A` Reassessment
- **Docking ligand-density qualification & `8X3E` replacement screen (Package X, `E1`):** Live wwPDB validation XML and mmCIF `Fe–Sγ` audit confirms `8X3E` (`A1L3H`, `RSCC = 0.485`, `RSR = 0.234`, `DCC_Rfree = 0.3166`, `3` clashes, `Fe–Sγ = 2.694 Å`) fails primary holdout qualification (stress-only), whereas `6A15` (`0.973`, `2.382 Å`), `3G5H` (`0.987`, `2.351 Å`), and `2VE3` Chain B (`0.989`, `2.313 Å` vs. Chain A `0.987`, `2.559 Å`) pass. Reproducible RCSB screening of all `27` Viridiplantae `PF00067`/`IPR001128` entries (`≤ 2.8 Å`) rejects `7CB9` (`CYP76AH1` + miltiradiene `J6C`, `RSCC = 0.574`, `6` clashes) and identifies `6J95` (*Arabidopsis* `CYP97A3` + retinal analog `RET`, `RSCC = 0.927`, `0` clashes, caveat: `Fe–Sγ = 2.581 Å`) as the sole WT plant monooxygenase candidate passing `RSCC ≥ 0.90`.
- **`CYP736` neighborhood & `26/26` verified reference panel (Package XIII, `H`):** Reproducibly deduplicated `219`-sequence `CYP736`-heavy neighborhood (`216` UniProt + `8` curated seeds, `5` aliases retained in manifest, `66` retained species strings) plus live verification of `26/26` UniProt/NCBI reference targets (`25` exact organism matches + `1` accepted NCBI synonym `AAG44132.1` *Lathyrus oleraceus* = *Pisum sativum*, including `CYP92A6`, *I. pallida* `CYP736D` homologs, rice `CYP84A`/`CYP93G`, and Swiss-Prot non-`CYP71` outgroups `SlCYP85A1`/`CrCYP72A1`); `AB538229` and fern `CYP981F5` remain `manual_pending`.
- **Rice `A0A0N7KM29` (`Os06g0349700` / `OsF5HL`) reassessment & exploratory placement (Package XVI, `H`):** Exact SHA-256 crosswalks and `pyfamsa` MSA show `A0A0N7KM29` (`529 aa`) matches Kim et al. (2006) cDNA `A1IGU8` and carries a `37`-aa internal K-helix/`SRS5` deletion (confirming `0/204` true rice `L–V–T` triads and `8/204` accessions / `7` loci with genuine `EXXR+8 = L`), while RefSeq `XP_015642625.2` (`514 aa`, `1 X`) restores `L–R–T`, `Q8GZY1` matches `A1IGU9` (`OsF5HL2`), and `Q109F2` matches `XP_015614553.1`. An exploratory `30`-tip `100`-bootstrap rooted Kimura-NJ tree groups `A0A0N7KM29` inside `CYP84A` (`100%` bootstrap; deep inter-family splits `17–58%`, `14` Kimura-saturated pairs, pending WS2 `IQ-TREE2` ML). See [`PHASE-V/README.md`](PHASE-V/README.md) and [`PHASE-V/structural-alphabet.md`](PHASE-V/structural-alphabet.md).

---

## Reproduction

Phase I–II scripts (`STR-R01`, `STR-R02`, `MIN-R01`, `MIN-R02`) require **Python 3.10+ (standard library only)**; Phase III–V scripts (`STR-R01` density audit, `STR-R03`, `NEXT-E`, `MECH`, `CYP71F`, `PHASE-V`) run via `uv run` with PEP 723 inline dependencies.

```bash
# 1. STR-R01: Download 6 reference mmCIFs and run structural audit
python STR-R01/audit_str_r01.py --download

# 2. STR-R02: (Optional) Refresh RCSB metadata & entry selection, then build global atlas
python STR-R02/fetch_atlas_metadata.py
python STR-R02/build_str_r02_atlas.py --download

# 3. MIN-R01: Refresh PF00067-filtered UniProt hits and validated seed FASTA/manifest
python MIN-R01/fetch_seeds.py
python MIN-R01/fetch_seed_fastas.py

# 4. MIN-R02: Run BLOSUM62 pre-heme/insertion audit and top-4 hit resolution
python MIN-R02/analyze_cyp736_boundary.py
python MIN-R02/investigate_top4_hits.py

# 5. Phase III: wwPDB density audit (8E83 vs. 5YLW) & STR-R03 55-model AF3 panel (requires uv + PEP 723)
uv run STR-R01/audit_8e83_wwpdb_density.py --cache-dir STR-R01/wwpdb_validation --out-json STR-R01/wwpdb_density_audit_8e83_vs_5ylw.json
uv run STR-R03/af3_heme_panel_audit.py --zip-dir /path/to/af3_zips --out-csv STR-R03/af3_heme_panel_metrics.csv --ref-5ylw STR-R01/structures/pdb_00005ylw.cif --ref-8e83 STR-R01/structures/pdb_00008e83.cif

# 6. Phase IV: NEXT-E blind 3Di/SRS pilot, RICE-R02..R04 screen & Boltz-2.1 audit (see NEXT-E/README.md)
uv run NEXT-E/scripts/run_next_e_pilot.py --base-dir .
uv run NEXT-E/scripts/plot_next_e_summary.py --results-dir NEXT-E/results

# 7. Phase V-A (Packages VII & VIII): MECH/ & CYP71F/ verification, exhaustive screening, HMMs & NJ tree
uv run MECH/calculate_rates.py
uv run MECH/fetch_accessions.py --out results/mech-accessions
uv run CYP71F/scripts/fetch_cyp71f_r01.py
uv run CYP71F/scripts/audit_cyp71f_inventory_and_taxa.py --base-dir .
uv run CYP71F/scripts/build_package_viii_all.py --base-dir .
uv run CYP71F/scripts/compute_mmseqs2_discovery_curves.py --base-dir .

# 8. Phase V-B (Packages X, XIII & XVI): PHASE-V/ panels, reference retrieval, wwPDB/mmCIF audit & rice CYP84A placement
uv run PHASE-V/build_phase_v_panels.py --base-dir . --out-dir PHASE-V
uv run PHASE-V/fetch_reference.py --out results/phase-v/references --manifest-out PHASE-V/reference_retrieval_manifest.json
uv run PHASE-V/audit_density_wwpdb.py --out-dir PHASE-V --cache-dir results/phase-v/wwpdb_cache
uv run PHASE-V/rice_cyp84_placement_nj.py --ref-dir results/phase-v/references --out-dir PHASE-V
```

*(On Windows PowerShell, set `$env:PYTHONIOENCODING="utf-8"` before running.)*
