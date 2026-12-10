# ACT — BcIFS active-site architecture and substrate recognition

Status: **ACT-R02 executed** (accession crosswalk `OP413819` ↔ `WYV92565.1`, `2CPP` positive control verification, and `(2S)`-naringenin atom map archived in [`ACT/act_r01_r02_crosswalk.md`](../ACT/act_r01_r02_crosswalk.md) and [`ACT/naringenin_atom_map.tsv`](../ACT/naringenin_atom_map.tsv)); `ACT-R01` partial pending publisher Supplementary Fig. 72; `ACT-R03..R12` remain proposed. Primary target: `BcIFS` (`WYV92565.1`, 531 aa, *Iris domestica* / *Belamcanda chinensis*). No docking, structure prediction, contact assignment or wet-lab work is claimed.

## Scientific objective
Produce the equivalent of a classical P450cam substrate-positioning description: name each plausible substrate anchor, hydrophobic wall, aromatic interaction, access-channel gate and reactive atom orientation, with atom identifiers, distances, conformational variation and evidence level. Explain which aspects are shared by other CYP736 proteins and which may discriminate aryl migration from simple hydroxylation/desaturation. The P450cam example is a standard of evidentiary specificity, not a template for transferring Tyr96 or other residue identities to BcIFS.

## Evidence and constraints
- Zhao et al. (2026), [Iridaceae pathway discovery](https://doi.org/10.1038/s41467-026-74916-x), Supplementary Fig. 72: audit original docking and mutagenesis claims from primary figure/source files before transcription. Supplement not inspected yet; previously reported Lys222, Thr330, Ser456 are provisional paper landmarks. `OP413819` CDS translation and `WYV92565.1` are verified identical (`L222`, `T330`, `S456`, axial `Cys464` in `SFGSGRRICIG`; see [`ACT/act_r01_r02_crosswalk.md`](../ACT/act_r01_r02_crosswalk.md)); still verify exact assay clone, numbering, and figure labels from Supplementary Fig. 72. Loss of activity does not establish a substrate contact.
- Akashi et al. (2026), [IgCYP736D1](https://doi.org/10.1093/pcp/pcag151): independently characterized *I. germanica* enzyme produces 2-hydroxyisoflavanone from naringenin; other tested flavanones primarily yield flavones or 3-hydroxyflavanones. Do not equate this enzyme with `BcIFS` without sequence verification. Preserve substrate, products, assay conditions, and uncertainty for each enzyme separately.
- Wang et al. (2022), [IFS structure](https://doi.org/10.1038/s42003-022-04222-x), [PDB 8E83](https://www.rcsb.org/structure/8E83); [critique](https://doi.org/10.1038/s42003-026-10258-0) and [reply](https://doi.org/10.1038/s42003-026-10257-1) (2026). Use controversial heme geometry as an explicit alternative hypothesis, not the only heme-placement template.
- [PDB 5YLW](https://www.rcsb.org/structure/5YLW) (*Salvia miltiorrhiza* CYP76AH1) is a conventional plant CYP comparison; select additional ligand-bound CYP structures by actual cofactor state, ligand identity, resolution, and alignment coverage. P450cam (`CYP101A1`) substrate complex [PDB 2CPP](https://www.rcsb.org/structure/2CPP) (`1.63 Å`) is a verified workflow positive control (`CAM.O → Tyr96.OH = 2.65 Å`, `CAM.C5 → Fe = 4.21 Å`; archived in [`ACT/act_r01_r02_crosswalk.md`](../ACT/act_r01_r02_crosswalk.md)).
- BcIFS naringenin complex is not verified experimentally. Evidence tags: observed experimental coordinates (E1), biochemical phenotype (E2), published model (M1), independently generated model (M2), hypothesis (H), unresolved (U). A contact calculated on a predicted complex is M2, never E1. An E2 activity effect may reflect folding, heme occupancy, electron transfer, coupling or product partition, not contact.

## Hypotheses and falsification
H1: a specific polar network differentiates the naringenin 5-OH/C4 carbonyl region from liquiritigenin (which lacks 5-OH). Examine intra-ligand hydrogen bonding as well as protein contacts. Reject uniqueness if multiple comparators show the same network or predictions are pose-dependent.
H2: aromatic/hydrophobic pocket walls constrain the B-ring and C2/C3 orientations. Test if candidate poses discriminate observed product classes better than matched alternative poses; if not, conclude docking is non-discriminatory.
H3: Thr330 and the proximal Ser456/Cys464 region contribute to productive catalytic geometry through distinct pathways. Ser456 is not presumed to contact substrate. Test backbone, hydration and heme context separately; no heme displacement claim from apo models.
H4: altered access-channel geometry or local conformational flexibility contributes to selectivity. Distinguish static tunnel predictions from dynamic gating.
Null: the protein-only fold and contact networks do not robustly distinguish CYP736D from neighboring proteins or explain substrate/product selectivity. Retain this outcome, rather than selecting a visually appealing pose.

## P0 minimum viable analysis
1. `ACT-R01` (partial) / `ACT-R02` (accession crosswalk & atom map completed): `OP413819` ↔ `WYV92565.1` (`L222 / T330 / S456`) and canonical `(2S)`-naringenin atom mapping (`C2`, both `C3` hydrogens, `C4` carbonyl, `O1`, `O5`, `O7`, `O4'`, B-ring `C1'` ipso carbon; PubChem CID `439246`) are archived in [`ACT/act_r01_r02_crosswalk.md`](../ACT/act_r01_r02_crosswalk.md) and [`ACT/naringenin_atom_map.tsv`](../ACT/naringenin_atom_map.tsv). Remaining `ACT-R01` work: retrieve Supplementary Fig. 72 / source coordinates if released and resolve assay construct numbering (`L222` vs. `K222`, no automatic offset).
2. `ACT-R03`: prepare independently predicted `heme_free_AF` models (full-length and documented N-terminal trimming as sensitivity) with pLDDT confidence and Predicted Aligned Error (PAE); compare cofactor-containing models built from multiple conventional CYP templates. Keep distal and proximal faces, Cys thiolate coordination, heme propionates, missing side chains, waters, protonation, and ligand charge explicit. Separate ferric resting-state and hypothetical Compound I models; do not use identical charges/parameters across states. Record all transformations and steric/coordination QC. No ferryl oxygen in a heme-free or ferric state. A transferred heme is a model.
3. `ACT-R04`: compute pocket-lining residues independent of docking, distal cavity volume, and bottleneck/access channel hypotheses; validate cavity orientation relative to heme. Map Substrate Recognition Sites (`SRS1–6`) using structural alignment, not fixed `CYP101A1` numbering. Report probe radius, algorithm, and sensitivity. Analyze the proximal loop separately.
4. ACT-R05: reproducible pose ensemble with heme present, independent seeds and multiple receptor conformations, at least two plausible conventional templates. Separate unconstrained docking from hypothesis-guided constraints; store all retained poses, score, rank, run seed, failures and alternative/nonproductive poses. Use stereochemically correct naringenin and liquiritigenin; add pinocembrin/hesperetin only as enzyme-specific assay controls. Validate workflow via redocking of a known substrate-bound CYP with symmetry-aware heavy-atom RMSD, contact recovery, and heme geometry; ~2 Å RMSD is an exploratory benchmark, not proof of transferability. Never treat docking score as reaction rate.
5. ACT-R06: export atom-resolved contacts, including protein residue and atom, ligand atom, interaction class, distance/angle and model/pose/evidence IDs. Report consensus AND discordant interactions across independent receptor/pose preparations; do not treat multiple poses as independent biological samples. Use PLIP/ProLIF and explicit geometry as cross-checks; retain tool versions, thresholds and raw outputs.
6. ACT-R07: distinguish binding from catalytic orientation. For hypothetical ferryl states measure oxo-to-H and oxo-to-C distances and C-H-O angle for both C3 hydrogens and C2-H; define atom mapping and distal side; compare B-ring position, plausible rearrangement clearance, competing oxidation orientations and clashes. For ferric models report Fe distances only, not inferred oxo distances. Geometry is a plausibility filter, not a transition-state or mechanistic proof. Model competing aryl migration, hydroxylation and desaturation hypotheses without assuming the first elementary step is settled.

## P1/P2 extensions
ACT-R08: matched naringenin/liquiritigenin comparison across BcIFS, verified IgCYP736D1 and CYP93C with known assays. Analyze ligand conformer cost and model/pose dependence; compare predicted differences with measured product spectra rather than binary activity.
ACT-R09: access-channel hypotheses with CAVER/MOLE or equivalent, different starting points/probe radii and model conformations; identify bottleneck residues, no assertion of true gating without dynamic evidence.
ACT-R10: compare `BcIFS` to `A0A4S4E4Q8` (*Camellia sinensis*), resolved *Vitis*/*Davidia* hits, confirmed natural `Ser`-containing *Picea glauca* `A0A0G7ZP13`, and `CYP93C`, consuming residue correspondences from `LANDSCAPE/B2`–`D` and `PROFILE-R01`. Do not call A-like comparators functional negatives without assays. Compare `heme_free_AF` structures separately from docked ensembles. Map contact residues onto independent phylogeny and sequence alignment; cluster-weight conservation and report denominators, gaps, and correspondence uncertainty.
ACT-R11: explore existing mutagenesis, reciprocal substitutions and mechanistic alternatives computationally; no effect claim from static mutant models alone. Separate direct recognition from folding/assembly/heme effects. Prioritize smallest discriminating future experiments, subject to independent review.
ACT-R12: only if earlier geometry is robust, investigate ensemble dynamics and contact persistence with validated heme-state force-field parameters, replicate trajectories and uncertainty. QM/MM mechanistic work is a separate scope; docking/MD cannot adjudicate electronic pathways.

## Contact screening definitions (initial, sensitivity required)
| Type | Screening descriptor |
| :--- | :--- |
| H-bond | donor-acceptor ≤ 3.5 Å; D–H–A ≥ 120° when H coordinates available; otherwise distance-only candidate |
| Nonpolar | nonpolar heavy-atom pair ≤ 4.0 Å; exclude merely nearby polar atoms |
| Aromatic | centroid separation, ring-normal angle, lateral offset (report raw metrics; distinguish parallel/T-shaped) |
| Cation-pi | charge-center to centroid separation and orientation, explicit protonation |
| Clash | van der Waals overlap using declared radii and tolerance |
| Heme | Fe–Cys S distance, axial alignment, heme propionate interactions, distal ligand state |
| Reactive geometry | atom-mapped C2/C3 H and C distances to explicit oxo, C-H-O angle, B-ring orientation and clearance |

## Deliverables and release criteria
ACT-F01 overall complex with heme/substrate; F02 labeled pocket close-up; F03 2D interaction diagram; F04 electrostatic pocket surface with method/charge/protonation; F05 matched substrate poses; F06 comparative aligned pockets; F07 channels and bottlenecks; F08 independently mapped contact conservation and taxonomy. Prefer clean white backgrounds, readable residue labels, and distinguish predicted vs observed coordinates in every caption.
- Machine-readable pose manifest and contact table (see [`ACT-contact-schema.tsv`](ACT-contact-schema.tsv)), sequence/structure provenance and run logs, raw coordinates, and figure recipes. Large files outside Git with checksums and source/license.
- P0 milestone: reproducible contact atlas for >=2 plausible independent receptor preparations and documented negative/alternative poses; benchmark recovered control contacts, report QC failures, no forced mechanism if model predictions disagree. Evidence register links each sentence to contacts or assays. If no heme-bound model passes QC, stop at sequence/pocket hypotheses.
- Final narrative format (placeholders, NOT findings): "In model [ID/state], [residue/atom] contacts [substrate atom] at [distance; angle], while [residues] form a nonpolar wall around [ring]. [Residues] line the proposed entrance [method]. [Reactive atom geometry] is consistent with [hypothesis] but not proof. [Contact] is robust across [ensemble], [other] is uncertain. Biochemical data [assay ID] independently constrain the interpretation."
- Export only evidence-qualified mechanism summaries after review. No biological claims or docking/modeling runs are made here; executed resource retrievals are limited to `ACT-R02` reference records (`OP413819`, `WYV92565.1`, PubChem `CID 439246`, and RCSB `2CPP`).

## ACT-F03/F06 visualization pilot — PandaMap and comparative functional-group plots

**Status: proposed; not executed.** Extend existing ACT-R06/R07/R08/R10 and ACT-F03/F05/F06/F08 figure ownership, not a new task namespace or pipeline. Consume matched-substrate results from [PR #21](https://github.com/Azuromalachite/cyp736d-landscape/pull/21) and feature geometry/coupling results from [PR #22](https://github.com/Azuromalachite/cyp736d-landscape/pull/22) if accepted and executed. Preserve MOD and ACT-BENCH gates.

### Qualification and bounded pilot

Use [PandaMap](https://github.com/pritampanda15/PandaMap) as a candidate renderer and contact-detector cross-check, not the canonical P450 geometry/energetics engine. Inspected upstream [README](https://github.com/pritampanda15/PandaMap/blob/43bbdb27fa9a9548308015bad455e83f4cf2f8cd/README.md), [CLI](https://github.com/pritampanda15/PandaMap/blob/43bbdb27fa9a9548308015bad455e83f4cf2f8cd/src/pandamap/cli.py) and [difference implementation](https://github.com/pritampanda15/PandaMap/blob/43bbdb27fa9a9548308015bad455e83f4cf2f8cd/src/pandamap/difference_diagram.py) at commit 43bbdb27fa9a9548308015bad455e83f4cf2f8cd. Pin a compatible release or this commit in an isolated environment; record version, dependencies, help output and source/pose hashes. Do not add a mandatory core dependency.

1. Smoke-test the upstream 1M17/AQ4 example, then use 2CPP/CAM (Tyr96-carbonyl contact) and qualified 3G5H as P450 contact-detector controls. Verify density, CCD, chain and atom identity. These checks do not replace ACT-BENCH.
2. If existing archives are available, render BcIFS, MtCYP93C20 and GeCYP93C2 with (2S)-naringenin. These single-sample Boltz models have Fe–S elongation; mark all outputs M2 exploratory and unqualified heme geometry. Do not interpret them as experimental substrate contacts, qualified docking receptors or MD starts.
3. Initial figure: three-column pharmacophore and pocket-section plate, consistent labels, scales, legends and white background. Budget: five P450 complexes plus one upstream smoke test, no new inference, paid jobs, docking or MD. Stop after the initial plate and QC or earlier on unavailable coordinates/invalid ligand identity. Further existing variants or qualified PR #21 poses require review.

Example template, not executed (set variables to verified paths and selectors):
```bash
python3 -m pip install "pandamap @ git+https://github.com/pritampanda15/PandaMap.git@43bbdb27fa9a9548308015bad455e83f4cf2f8cd"
pandamap --help
pandamap "$COMPLEX_CIF" --list-ligands
mkdir -p "$RUN_OUT"
pandamap "$COMPLEX_CIF" --ligand "$LIGAND_ID" \
  --chain "$LIGAND_CHAIN" --resnum "$LIGAND_RESNUM" \
  --diagrams pharmacophore matrix section modern \
  --color-scheme publication --csv --json --report --validate \
  --outdir "$RUN_OUT" -o "$RUN_OUT/contacts.svg"
```
Do not assume NAR or let largest-HETATM auto-selection select HEM. Verify ligand chain/residue ID, atom inventory, stereochemistry and bond order against ACT atom maps. Preserve heme/axial Cys and original coordinates; independently check whether detector and surface calculations include the cofactor. Label omissions and use existing cofactor-aware geometry for interpretation. No source archive atom renaming. Verify confidence-array mapping and distinguish B-factor from pLDDT. Check actual output types and CLI behavior at installed version.

### Figure selection

| Plot | Scientific purpose | Priority |
|---|---|---|
| Pharmacophore / modern | Polar/aromatic contacts per ligand functional group | P0 |
| Contact matrix | Residue × ligand atom quantitative comparison | P0 |
| Pocket section | Candidate steric walls, B-ring orientation/clearance | P0 |
| Explicitly mapped contact difference | Shared/gained/lost contacts across substrate or enzyme | P0 |
| Geometry / validate | Detector QC | P0 |
| Atlas | Descriptive orthographic pocket shape | P1 |
| Sequence track | Map contact residues to MSA/SRS | P1 |
| Spectrum / lattice | Exploratory burial, clearance and cavity geometry | P1 |
| Hydration | Only qualified observed or explicitly modeled waters; missing predicted waters unknown | P1 |
| Energy | Defer until heme/thiolate/charge parameters validated; no binding free energy or reaction barrier claim | P2 |
| Chord / flow | Optional communication | P2 |

Do not render all styles by default. Native pocket section/atlas ligand-PCA frames may differ across complexes. Actual geometric comparison requires a common validated heme or protein frame, common slice and scale; otherwise label native views descriptive only. Static cavity clearance does not establish aryl migration feasibility.

### Important native difference-map limitations

At the inspected commit, native CLI --compare passes identical ligand name/chain/residue selectors to both complexes. difference_table keys contacts by residue chain/number and interaction type, keeps the closest contact, drops chain if chain sets do not overlap, and uses nearest-space ligand drawing correspondence. It does not establish chemical atom or homologous residue equivalence. Restrict native comparison to a verified same-ligand, same-numbering, common-frame pair such as WT/mutant. For naringenin vs liquiritigenin or cross-enzyme comparisons, export each pose separately and join on explicit shared-scaffold atom IDs and validated MSA/structural residue correspondence. Nonhomologous functional-group matches are a separate feature comparison. Absent O5 is not a lost interaction with an existing atom; distinguish not-applicable, unknown, absent and observed. Preserve atom-level records before residue/type aggregation.

### Custom comparative plots using canonical ACT/NEXT data

- **Functional-group fingerprint matrix:** enzyme/ligand/pose or receptor-level summary × A-ring, B-ring, C4 carbonyl, 5-OH, 7-OH and 4'-OH. Separate aromatic, hydrophobic and polar tracks, annotate residue/atom identity and pose frequency/denominator, distinguish unknown and not-applicable. Principal cross-lineage figure; no illustrative values as results.
- **Aromatic geometry scatter:** centroid separation vs acute inter-plane angle, lateral offset/plane separation as additional panels or channels. Label F129/F117/Y212 where measured; separate ligand A/B rings and report complete candidate set. Independently compute ring geometry with verified ring membership and His microstate under PR #22's 6 Å screen and 5/7 Å sensitivity. Native README documents pi stacking by 5.5 Å atom distance; do not equate that label with validated ring stacking.
- **Heme-centered group map:** S308, S456, T330, T438 and competing hydroxyl positions/directions in both core and heme-ring frames; signed height, in-plane coordinates, Fe/propionate distances and model/frame uncertainty. Use PR #22 metrics, not placeholder positions or pooled frames.
- **Residue coupling network:** T330/L391/I395/S456 plus reliably mapped aromatic/polar candidates. Separate geometric proximity, experimental epistasis and phylogenetically corrected sequence coupling edges. Unmeasured edges only in labelled hypothesis diagrams; no arbitrary weights or significance.

### Acceptance and outputs

Cross-check direct distance/angle extraction on controls and candidate contacts. Require identity/coordinate agreement within declared precision; record detector classification disagreements, missing atoms, cofactor handling and unsupported interactions. PandaMap README documents 100-degree H-bond angular cutoff vs ACT's 120 degrees; preserve named policies, distance-only evidence when no H, no forced agreement. Map detector JSON/CSV to existing ACT-contact-schema.tsv; no second canonical contact format. If chemistry or frame/identity fails, stop; if detector labels fail qualification, use only appropriate visualization or omit affected figures. Report no new scientific conclusions from a renderer. Deliver one compact figure plate, rendering recipe, pose manifest and QC note under existing owners. Prefer editable SVG/PDF, sans-serif, white background, shared colorblind-safe legend and machine-readable plot data. Store raw archives and intermediates outside Git with hashes/source/license. No new analysis directory, no energy computations or automatic successor PR.
