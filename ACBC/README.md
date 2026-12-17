# ACBC-R01–07 experimental P450 heme audit

`ACBC` (**A**tlas **C**ross-check & **B**ackbone/**C**rystal-packing audit) tests
frame sensitivity, proximal sulfate/arginine topology, local crystal packing, and
within-/across-enzyme background ranges for the deposited isoflavone synthase
structure `8E83`. The two chains of `8E83` have exceptional heme geometry relative
to their own proximal backbone and across several reference frames. Crystal packing
contacts the proximal arginine in chain A. Both the sulfate and packing comparisons
use deposited crystal coordinates (`E1`). The activity of the displaced conformation
and the effects of removing sulfate from CYP93C20 remain open; no catalytic
mechanism verdict is claimed.

## ACBC-R01 and R02 · Intrinsic geometry and reference sensitivity

Source cohort: the [STR-R02 atlas](../STR-R02/str_r02_heme_atlas.csv) at main
commit `df51122`. The coordinate replay prepared 511 chain frames from all
279 atlas entries, including both chains of `8E83`. Geometry is per chain, so the
background ranges describe sampled structures.

| Intrinsic angle | 8E83 A | 8E83 B | Range, 509 background chains |
| --- | ---: | ---: | ---: |
| Heme normal to Cys-loop axis | 52.93° | 54.16° | 67.00–90.00° |
| Heme normal to L-helix axis | 50.37° | 49.90° | 71.62–89.98° |

The pyrrole-N cross product defines the heme normal and the proximal Cys
orients its sign. The intrinsic angles are acute angles measured against
Cα vectors from Cys−2 to Cys or Cys+3 to Cys+14. Neither uses an external
reference. The coordinate replay agrees with the recorded angles to atlas
rounding precision. For the legacy `5YLW` 16-Cα fit it also reproduces all
available atlas tilt and displacement values within 0.005° and 0.0005 Å,
respectively. The `STR-R02` atlas lacks aligned metrics for `5NCB A` (`has_altloc=False`);
the coordinate replay includes `5NCB A` because `gemmi`'s `EntityType.Polymer`
retains modified polymer residues stored as `HETATM` records that `STR-R02`'s
`group_PDB == "ATOM"` parser omits.

For each of four chain-A references, we fit three Cα windows with Kabsch
rotation: Cys−2…+13 (atlas frame), +3…+14 (L-helix region), and −4…+14
(extended proximal core). We compared both `8E83` chains with all 509 background
chains in each frame (table reports the conservative minimum `min(8E83 A, 8E83 B)`
so any margin above background holds for both chains individually; per-chain `5YLW`
16-Cα values are `41.58°` / `3.557 Å` for A and `41.26°` / `3.459 Å` for B).

| Reference | Window | Background max tilt | Smaller 8E83 tilt (`min(A,B)`) | Background max Fe shift | Smaller 8E83 Fe shift (`min(A,B)`) |
| --- | --- | ---: | ---: | ---: | ---: |
| 5YLW | 16 Cα | 20.35° | 41.26° | 1.256 Å | 3.459 Å |
| 5YLW | 12 Cα | 21.81° | 60.14° | 2.171 Å | 6.391 Å |
| 5YLW | 19 Cα | 25.89° | 42.00° | 1.449 Å | 3.780 Å |
| 6VBY | 16 Cα | 18.75° | 38.75° | 1.109 Å | 3.214 Å |
| 6VBY | 12 Cα | 21.38° | 55.68° | 2.203 Å | 6.038 Å |
| 6VBY | 19 Cα | 26.25° | 39.95° | 1.237 Å | 3.544 Å |
| 1N40 | 16 Cα | 20.98° | 42.17° | 1.141 Å | 3.250 Å |
| 1N40 | 12 Cα | 21.72° | 59.61° | 1.925 Å | 5.575 Å |
| 1N40 | 19 Cα | 29.02° | 42.56° | 1.592 Å | 3.616 Å |
| 4TPN | 16 Cα | 24.49° | 22.45° | 1.633 Å | 2.571 Å |
| 4TPN | 12 Cα | 27.17° | 38.23° | 1.742 Å | 5.426 Å |
| 4TPN | 19 Cα | 25.53° | 23.18° | 1.740 Å | 2.835 Å |

`5YLW` and `6VBY` are plant P450s. `1N40` is a bacterial proximal-sulfate
structure. `4TPN` is bacterial TxtE and provides a high-tilt reference (itself
tilted `19.23°` relative to `5YLW`, which reduces relative tilt to `8E83` in the
16-Cα and 19-Cα windows). Both `8E83` chains exceed the Fe-shift range in all 12
frames and the tilt range in 10. Absolute angles depend on the fit, especially
when the deformed proximal loop (`~3.74 Å` 16-Cα RMSD) is excluded from the
L-helix-only 12-Cα window. The intrinsic angles establish the separation without
a superposition.

## ACBC-R03 and R05 · Sulfate and heme contacts

The published [assessment](https://doi.org/10.1038/s42003-026-10258-0) and
[reply](https://doi.org/10.1038/s42003-026-10257-1) disagree about the role of
proximal sulfate and the arginine network. Read these results together with the
[8E83 density audit](../STR-R01/wwpdb_density_summary.md). The sulfate RSCC is
0.980 in A and 0.753 in B, while heme RSCC is 0.975 and 0.972.

At 3.5 Å, no arginine side-chain nitrogen contacts both a sulfate oxygen and a
heme propionate oxygen in either `8E83` chain. This holds when allowing two
different side-chain nitrogens from the same arginine and at 3.2 and 4.0 Å.

| Chain | Arginine side chains contacting propionates | Arginine side chains contacting sulfate |
| --- | --- | --- |
| A | Arg433, Arg446 | Arg447 |
| B | Arg433 | Arg446, Arg447 |

The Arg446 backbone N in A is 2.97 Å from sulfate O1 while its side chain is
2.65 Å from heme O1D. This mixed backbone and side-chain topology explains how
the broader atlas anchor flag can be positive for A. In B, Arg446 NH1 is
3.08 Å from sulfate O3. In B the D propionate instead comes within 2.93 Å of
the Leu439 backbone N and 3.18 Å of the Leu440 backbone N. These distances
describe proximity and do not establish hydrogen-bond energetics. A `5YLW`
16-Cα overlay places the closest canonical propionate oxygen 3.32 Å and
4.03 Å from the nearest sulfate oxygen in A and B. Because the 16-Cα core RMSD
is ~3.74 Å in both overlays, the projected overlap distance is frame-sensitive
(`audit_coordinates.py` emits both `proximal_16ca` and `l_helix_12ca` overlays
for comparison).

At 3.5 Å (scoped to proximal sulfates ≤4.5 Å from Cys−5…+2), the strict
shared-side-chain topology occurs in four atlas background chain/site
observations from two UniProt enzymes (`2JJN A`, `7QWN A`, `7R3U A`, `8S4M A`).
The intersected atlas anchor proxy (`so4_near_cys_loop & so4_hbonds_prop_anchor`)
flags 55 background chains from six UniProt enzymes (with `P9WPP7` contributing
41 chains; raw `so4_hbonds_prop_anchor` without the `so4_near_cys_loop` filter
flags 77 background chains from seven enzymes). Excluding `so4_hbonds_prop_anchor`
chains from the negative arm yields four paired with/without-proximal-sulfate
enzymes, all outside the atlas Eukaryote stratum. The broader proximal-sulfate
definition (`so4_near_cys_loop`, excluding distal sulfate) yields 11 paired
enzymes, including one atlas Eukaryote. Neither provides a matched plant
CYP93C20 control.

When chains are collapsed to per-entry medians before taking within-enzyme
median differences between sulfate states (positive minus negative, curbing
multi-chain pseudoreplication; note root [README](../README.md) quotes
chain-pooled state medians `+3.15°` and `+0.147 Å` for the same 11 enzymes),
the signed ranges and largest absolute differences in the `STR-R02` 16-Cα frame
are:
- **11 proximal-sulfate paired enzymes:** tilt `-2.19°` to `+2.34°` (max abs `2.34°`), Fe shift `-0.079` to `+0.167 Å` (max abs `0.167 Å`), Fe–Sγ `-0.102` to `+0.086 Å`.
- **4 anchor-proxy paired enzymes (clean negative arm excluding `so4_hbonds_prop_anchor`):** tilt `+0.17°` to `+1.08°` (max abs `1.08°`), Fe shift `-0.061` to `+0.142 Å` (max abs `0.142 Å`), Fe–Sγ `-0.155` to `+0.086 Å`.

The two states may differ in construct or crystallization conditions and can
include distinct chains of the same entry. The observed differences describe the
sampled controls.

## ACBC-R04 · Crystal packing

At a 4.0 Å heavy-atom cutoff we searched for other-chain ASU contacts and
polymer symmetry mates near Cys−5…+2, the propionate oxygens and proximal sulfate
(excluding non-polymer water/ion bridges and residues outside Cys−5…+2 such as
Gly443, Leu439–440, Arg433, and the L-helix). All 11 contacts in these selections
came from chain A and a translated copy of chain A (PDB symmetry code `1_455`).
Arg447 NH2 approaches Gln170 O (3.02 Å) and Gln171 NE2 (2.99 Å). Sulfate O2
approaches Gln171 NE2 (3.85 Å). No propionate oxygen or selected chain-B atom
has a polymer packing contact at this cutoff. The search is local and does not
establish a background rate of proximal-Arg crystal contacts across canonical
P450s; it leaves indirect packing effects through other parts of the protein and
the rest of the lattice unresolved. `audit_coordinates.py` cross-checks
`gemmi.NeighborSearch` (`packing()`) against an independent explicit enumeration
of crystallographic symmetry operations and `[-1, 0, 1]^3` neighboring unit cells
(`packing_explicit_symmetry()`) and requires exact contact-identity parity.

## ACBC-R04b · Background crystal-packing rate & `8E83` Chain-B extended lattice (`E1`)

To resolve the two open boundaries left by `ACBC-R04` above (background rate of proximal packing across canonical P450s, and whether `8E83` Chain B receives indirect packing contacts just outside `Cys−5…+2`), [`audit_packing_background.py`](audit_packing_background.py) audits all `511` chains across all `279` `STR-R02` entries cryptographically verified (`279/279` SHA-256 match) against [`coordinate_manifest.tsv`](coordinate_manifest.tsv) ([`packing_background_511.tsv`](packing_background_511.tsv), [`packing_background_summary.json`](packing_background_summary.json)). Non-crystallographic symmetry (`_struct_ncs_oper`) images are cleared inside `audit_coordinates.clear_ncs_images()` before populating `gemmi.NeighborSearch` (`8` entries affected: `2C6H`, `2WHW`, `2WI9`, `2Y5N`, `4YT3`, `5FYF`, `7F3H`, `8HG9`, preventing `5FYF` NCS self-superposition artifacts), and **all `509/509` crystal chains** (`is_crystal = 1`, including both `8E83` chains and `5NCB A`) match an independent NumPy-vectorized explicit-symmetry oracle with **`0` mismatches**. Crystal-packing background rates exclude `8E83` (`2` chains), cryo-EM non-crystal entry `9WUK` (`2` chains, `O08394`, `is_crystal = 0`), and `5NCB A` (`1` unaligned crystal chain), leaving **`506` aligned crystal background chains** (`8` chains from `3EJB`, `3N9Y`, `3W9C`, `5GXG` lack `cyp_uniprot` and are excluded from enzyme-level counts, leaving **`157` best-resolution crystal UniProt enzyme representatives**). All `proximal-Arg` counts below are scoped specifically to **Cys-loop `Arg` residues (`Cys−5…+2`)** searched by `audit_coordinates.packing()`; Mann-Whitney `p`-values use the two-sided continuity-corrected normal approximation with tie correction (`mann_whitney_u_normal_approx`).

| Stratum (`STR-R02` 16-Cα frame, crystal background only, excluding `8E83`, cryo-EM `9WUK`, and unaligned `5NCB A`) | Packed / Total (`%`) | Median tilt: packed vs. unpacked | Max tilt: packed vs. unpacked | Tilt `p` | Median Fe shift: packed vs. unpacked | Fe-shift `p` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| All crystal chains (`n = 506`, clustered), any proximal packing (`≤ 4.0 Å`) | `196 / 506` (`38.74%`) | `6.96°` vs. `6.42°` | `16.01°` vs. `20.35°` | `0.0989` | `0.499` vs. `0.449 Å` | `0.0043`* |
| All crystal chains (`n = 506`, clustered), symmetry-mate packing (`≤ 4.0 Å`) | `145 / 506` (`28.66%`) | `6.74°` vs. `6.73°` | `15.90°` vs. `20.35°` | `0.7395` | `0.480` vs. `0.468 Å` | `0.4126` |
| All crystal chains (`n = 506`, clustered), Cys-loop Arg packing (`≤ 4.0 Å`) | `21 / 506` (`4.15%`) | `6.20°` vs. `6.79°` | `14.95°` vs. `20.35°` | `0.2554` | `0.537` vs. `0.465 Å` | `0.3640` |
| Best-res crystal enzyme reps (`n = 157`), any proximal packing | `64 / 157` (`40.76%`) | `6.83°` vs. `6.84°` | `15.90°` vs. `20.35°` | `0.3189` | `0.448` vs. `0.489 Å` | `0.1758` |
| Best-res crystal enzyme reps (`n = 157`), Cys-loop Arg packing | `11 / 157` (`7.01%`) | `6.13°` vs. `6.84°` | `8.29°` vs. `20.35°` | `0.1596` | `0.537` vs. `0.469 Å` | `0.7053` |

\*The unclustered chain-level Fe-shift `p = 0.0043` (`+0.050 Å`) is enzyme-clustered/pseudoreplicated (e.g., heavily multi-chain entries) and **reverses sign** after best-resolution enzyme deduplication (`n = 157`, `0.448` vs. `0.489 Å`, `p = 0.1758`).

- **Within-enzyme paired packed minus unpacked crystal controls (entry-median collapsed, curbing multi-chain pseudoreplication; note a single multi-chain entry with both packed and unpacked chains, e.g. `4L6G`, can contribute to both arms):**
  - Any proximal packing (`n = 32` paired enzymes): median `Δtilt = +0.08°` (`-13.49°` to `+1.72°`, Wilcoxon `p = 0.5685`), median `ΔFe = +0.024 Å` (`-0.538` to `+0.259 Å`, `p = 0.1038`).
  - Cys-loop Arg packing (`n = 7` paired enzymes): median `Δtilt = +0.07°` (`-13.49°` to `+1.36°`, exact Wilcoxon `p = 0.9375`), median `ΔFe = +0.028 Å` (`-0.538` to `+0.069 Å`, `p = 0.7812`).
- **`8E83` Chain A vs. Chain B extended proximal lattice (`Cys−15…+20`, full heme, proximal `SO4 601`; polymer water bridges `≤ 3.5 Å`):**
  - **Chain A (`Cys449`)** receives **`55` direct symmetry-mate contacts `≤ 4.0 Å`** (`44` pre-loop `−15…−6` including `Leu440.O–Gly479.N 2.769 Å`, `Phe442`, `Gly443`, `Leu439`, `Thr438`; `10` Cys-loop `−5…+2` including `Arg447` & `Met448`; `1` `SO4 601`; `233` total contacts at `≤ 5.0 Å`: `197` pre-loop, `33` Cys-loop, `3` `SO4 601`) plus **`2` polar single-water polymer symmetry bridges `≤ 3.5 Å`** (`A:PHE442.O–HOH833–GLY476.O` and `A:SO4601.O3–HOH834–GLY479.O`, both `1_455`).
  - **Chain B (`Cys449`)** has **`0` direct external contacts `≤ 4.0 Å`**, **`0` at `≤ 5.0 Å`**, and **`0` polar single-water polymer bridges `≤ 3.5 Å`** across the entire `Cys−15…+20` + heme + `SO4 601` window; its closest symmetry-mate atom is **`7.768 Å`** away (`B:GLN468.NE2` [offset `+19`] ↔ `B:LYS405.O`, `2_555`) and its closest ASU Chain-A atom is **`8.874 Å`** away (`B:HEM600.CMA` ↔ `A:PHE44.CE1`). Despite having zero local proximal packing, Chain B retains virtually the same extreme displacement (`41.26°` / `3.459 Å`, only `0.32°` / `0.098 Å` below Chain A's `41.58°` / `3.557 Å`, and still `2.03×` tilt / `2.75×` Fe-shift above the crystal background maximum `20.35°` / `1.256 Å`). **Confounder caveat:** Although deposited `8E83.cif.gz` records `0` `_refine_ls_restr_ncs` / `_struct_ncs_oper` entries, Chain A and Chain B share **`109` ASU dimer residue pairs `≤ 4.0 Å`** (and Chain B has `30` distant whole-chain symmetry-mate residue pairs elsewhere on the chain), so Chain B is not an independent crystallization replicate of Chain A; allosteric A–B dimer coupling and solution/catalytic activity remain outside the scope of static crystal coordinates.

## ACBC-R06 and R07 · Variation within enzymes and matched controls

Within each entry (excluding `8E83`, and excluding 4 entries with blank
`cyp_uniprot`: `3EJB`, `3N9Y`, `3W9C`, `5GXG`), we took ranges across chains
assigned to the same UniProt accession. Across entries, we took the range of the
entry medians for each accession. These are ranges of **scalar metrics relative
to `5YLW` in the `STR-R02` 16-Cα frame**, and are sensitive to differences in
ligand, construct, chain count per entry (up to 16 chains vs. 2 in `8E83`), and
the number of entries per enzyme.

| Background group | Groups with ≥2 measurements | Median tilt range | Largest tilt range | Median Fe-shift range | Largest Fe-shift range |
| --- | ---: | ---: | ---: | ---: | ---: |
| Within an entry and enzyme | 120 | 1.12° | 7.13° | 0.062 Å | 0.350 Å |
| Across entry medians within an enzyme | 27 | 1.63° | 13.49° | 0.157 Å | 0.538 Å |

The `8E83` A/B differences are `0.32°` and `0.098 Å` in the same atlas frame. The
P450 dataset contains only one entry for `8E83`'s enzyme, so there is no
across-entry range for it.

| Background filter | UniProt enzymes | Max tilt | Max Fe shift |
| --- | ---: | ---: | ---: |
| All | 159 | 20.35° | 1.256 Å |
| Resolution ≤2.0 Å | 108 | 19.23° | 1.256 Å |
| Distal water | 77 | 19.23° | 1.235 Å |
| Atlas Eukaryote | 41 | 11.81° | 1.256 Å |
| Atlas Eukaryote, ≤2.0 Å, distal water | 9 | 8.80° | 0.644 Å |
| Explicit Fe–Sγ link | 135 | 20.35° | 1.256 Å |

Each filter is applied before selecting the highest-resolution chain per UniProt
accession (breaking ties deterministically by `(res_A, pdb_id, chain)`). Because
`5NCB A` (`A0A076MY51`) has blank `STR-R02` aligned metrics, `All`, `Resolution ≤2.0 Å`,
and `Explicit Fe–Sγ link` have `158`, `107`, and `134` enzymes with non-blank
aligned tilt/Fe-shift values, respectively. The Fe shifts and tilts use the atlas
`5YLW` frame. The taxonomy filter uses the imperfect atlas label. For example,
the deposited sorghum cinnamate 4-hydroxylase `6VBY` falls under
`Prokaryote/Other` in the atlas. The all-chain coordinate comparisons and the
explicitly identified plant references provide complementary checks.

## Reproduction

Use the existing [STR-R02 full-atlas download routine](../STR-R02/build_str_r02_atlas.py)
(`--download`), or place the RCSB compressed mmCIF for every entry in the atlas
in a cache as `PDBID.cif.gz` or `pdb_0000pdbid.cif.gz`. The
[coordinate manifest](coordinate_manifest.tsv) records SHA-256 hashes of all 279
compressed RCSB files retrieved on `2026-12-15` (HTTP 200). `audit_atlas.py` and
`audit_coordinates.py` write raw replay tables to the ignored `results/` directory,
while `audit_packing_background.py` writes the compact committed `ACBC-R04b` summary
tables (`packing_background_511.tsv`, `packing_background_summary.json`) directly to
`--out-dir ACBC` (pass `--out-dir results/acbc_packing` for scratch replays).

```bash
python ACBC/audit_atlas.py --out-dir results/acbc
uv run ACBC/audit_coordinates.py --structures-dir structures --out-dir results/acbc --verify-manifest ACBC/coordinate_manifest.tsv
uv run ACBC/audit_packing_background.py --structures-dir structures --verify-manifest ACBC/coordinate_manifest.tsv --out-dir ACBC
python -m unittest discover -s tests -p "test_acbc.py" -v
```

The coordinate script reads the first model, includes positive-occupancy heavy
atoms with blank or A altloc, and cross-checks the chosen heme and cysteine
against the atlas Fe–Sγ distance. Sulfates are selected by heavy-atom distance
≤4.5 Å to Cys−5…+2. Sulfate topology and heme contact distances use deposited
coordinates. The crystal neighbor search uses crystallographic unit-cell images
and cross-checks against explicit symmetry-operation enumeration. Unavailable
frames are omitted from fits with incomplete windows. Missing files or
unresolved heme and cysteine matches are written to `coordinate_exclusions.tsv`.
The reported run had zero such exclusions and 6,132 fits. No coordinate files
are needed for the offline atlas replay or `tests/test_acbc.py`.
