# ACBC-R01–07 experimental P450 heme audit

The two chains of the isoflavone synthase structure 8E83 have exceptional heme
geometry relative to their own proximal backbone and across several reference
frames. Crystal packing contacts the proximal arginine in chain A. Both the
sulfate and packing comparisons use deposited crystal coordinates (E1). The
activity of the displaced conformation and the effects of removing sulfate from
CYP93C20 remain open.

## ACBC-R01 and R02 · Intrinsic geometry and reference sensitivity

Source cohort: the [STR-R02 atlas](../STR-R02/str_r02_heme_atlas.csv) at main
commit `df51122`. The coordinate replay prepared 511 chain frames from all
279 atlas entries, including both chains of 8E83. Geometry is per chain, so the
background ranges describe sampled structures.

| Intrinsic angle | 8E83 A | 8E83 B | Range, 509 background chains |
| --- | ---: | ---: | ---: |
| Heme normal to Cys-loop axis | 52.93° | 54.16° | 67.00–90.00° |
| Heme normal to L-helix axis | 50.37° | 49.90° | 71.62–89.98° |

The pyrrole-N cross product defines the heme normal and the proximal Cys
orients its sign. The intrinsic angles are acute angles measured against
Cα vectors from Cys−2 to Cys or Cys+3 to Cys+14. Neither uses an external
reference. The coordinate replay agrees with the recorded angles to atlas
rounding precision. For the legacy 5YLW 16-Cα fit it also reproduces all
available atlas tilt and displacement values within 0.005° and 0.0005 Å,
respectively. The atlas lacks aligned metrics for 5NCB A. The coordinate replay
includes 5NCB A because its core is available under the explicit altloc policy
below.

For each of four chain-A references, we fit three Cα windows with Kabsch
rotation: Cys−2…+13 (atlas frame), +3…+14 (L-helix region), and −4…+14
(extended proximal core). We compared both 8E83 chains with all 509 background
chains in each frame.

| Reference | Window | Background max tilt | Smaller 8E83 tilt | Background max Fe shift | Smaller 8E83 Fe shift |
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

5YLW and 6VBY are plant P450s. 1N40 is a bacterial proximal-sulfate
structure. 4TPN is bacterial TxtE and provides a high-tilt reference.
Both 8E83 chains exceed the Fe-shift range in all 12 frames and the tilt range
in 10. Absolute angles depend on the fit, especially when the proximal loop
is outside the window. The intrinsic angles establish the separation without
a superposition.

## ACBC-R03 and R05 · Sulfate and heme contacts

The published [assessment](https://doi.org/10.1038/s42003-026-10258-0) and
[reply](https://doi.org/10.1038/s42003-026-10257-1) disagree about the role of
proximal sulfate and the arginine network. Read these results together with the
[8E83 density audit](../STR-R01/wwpdb_density_summary.md). The sulfate RSCC is
0.980 in A and 0.753 in B, while heme RSCC is 0.975 and 0.972.

At 3.5 Å, no arginine side-chain nitrogen contacts both a sulfate oxygen and a
heme propionate oxygen in either 8E83 chain. This holds when allowing two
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
describe proximity and do not establish hydrogen-bond energetics. A 5YLW
16-Cα overlay places the closest canonical propionate oxygen 3.32 Å and
4.03 Å from the nearest sulfate oxygen in A and B. The core RMSD is ~3.74 Å
in both overlays, so the comparison is sensitive to the alignment.

At 3.5 Å the strict shared-side-chain topology occurs in four atlas background
chain/site observations from two UniProt enzymes (2JJN A, 7QWN A, 7R3U A,
8S4M A). The broader atlas anchor proxy flags 55 background chains from six
UniProt enzymes, with the largest group contributing 41 chains. It yields four
with/without-proximal-sulfate paired enzymes, all outside the atlas Eukaryote
stratum. The broader proximity definition yields 11 paired enzymes, including
one atlas Eukaryote. Neither provides a matched plant CYP93C20 control.

When chains are collapsed to per-entry medians before taking within-enzyme
median differences between sulfate states, the largest absolute differences
across the 11 enzymes are 2.34° and 0.167 Å in the STR-R02 frame. The four
anchor-proxy pairs give 1.08° and 0.062 Å. The two states may differ in construct
or crystallization conditions and can include distinct chains of the same
entry. The observed differences describe the sampled controls.

## ACBC-R04 · Crystal packing

At a 4.0 Å heavy-atom cutoff we searched for other-chain ASU contacts and
polymer symmetry mates near Cys−5…+2, the propionate oxygens and proximal sulfate.
All 11 contacts in these selections came from chain A and a translated copy of
chain A (PDB symmetry code `1_455`). Arg447 NH2 approaches Gln170 O (3.02 Å)
and Gln171 NE2 (2.99 Å). Sulfate O2 approaches Gln171 NE2 (3.85 Å). No
propionate oxygen or selected chain-B atom has a polymer packing contact at
this cutoff. The search is local. It leaves indirect packing effects through
other parts of the protein and the rest of the lattice unresolved. Explicit
enumeration of symmetry operations and the neighboring unit cells reproduced
all 11 contact identities.

## ACBC-R06 and R07 · Variation within enzymes and matched controls

Within each entry, we took ranges across chains assigned to the same UniProt
accession. Across entries, we took the range of the entry medians for each
accession. These are ranges of **scalar metrics relative to 5YLW in the
STR-R02 16-Cα frame**, and are sensitive to differences in ligand, construct and
the number of entries per enzyme.

| Background group | Groups with ≥2 measurements | Median tilt range | Largest tilt range | Median Fe-shift range | Largest Fe-shift range |
| --- | ---: | ---: | ---: | ---: | ---: |
| Within an entry and enzyme | 120 | 1.12° | 7.13° | 0.062 Å | 0.350 Å |
| Across entry medians within an enzyme | 27 | 1.63° | 13.49° | 0.157 Å | 0.538 Å |

The 8E83 A/B differences are 0.32° and 0.098 Å in the same atlas frame. The
P450 dataset contains only one entry for 8E83's enzyme, so there is no
across-entry range for it.

| Background filter | UniProt enzymes | Max tilt | Max Fe shift |
| --- | ---: | ---: | ---: |
| All | 159 | 20.35° | 1.256 Å |
| Resolution ≤2.0 Å | 108 | 19.23° | 1.256 Å |
| Distal water | 77 | 19.23° | 1.235 Å |
| Atlas Eukaryote | 41 | 11.81° | 1.256 Å |
| Atlas Eukaryote, ≤2.0 Å, distal water | 9 | 8.80° | 0.644 Å |
| Explicit Fe–Sγ link | 135 | 20.35° | 1.256 Å |

Each filter is applied before selecting the highest-resolution chain per
UniProt accession. The Fe shifts and tilts use the atlas 5YLW frame. The
taxonomy filter uses the imperfect atlas label. For example, the deposited
sorghum cinnamate 4-hydroxylase 6VBY falls under `Prokaryote/Other` in the
atlas. The all-chain coordinate comparisons and the explicitly identified
plant references provide complementary checks.

## Reproduction

Use the existing [STR-R01 download routine](../STR-R01/audit_str_r01.py), or
place the RCSB compressed mmCIF for every entry in the atlas in a cache, as
`PDBID.cif.gz` or `pdb_0000pdbid.cif.gz`. The
[coordinate manifest](coordinate_manifest.tsv) records SHA-256 hashes of the
compressed RCSB files retrieved on 2026-12-15 (HTTP 200). The scripts write
raw tables to the ignored `results/` directory.

```bash
python ACBC/audit_atlas.py --out-dir results/acbc
uv run ACBC/audit_coordinates.py --structures-dir structures --out-dir results/acbc
```

The coordinate script reads the first model, includes positive-occupancy heavy
atoms with blank or A altloc, and cross-checks the chosen heme and cysteine
against the atlas Fe–Sγ distance. Sulfates are selected by heavy-atom distance
≤4.5 Å to Cys−5…+2. Sulfate topology and heme contact distances use deposited
coordinates. The crystal neighbor search uses crystallographic unit-cell
images. Unavailable frames are omitted from fits with incomplete windows.
Missing files or unresolved heme and cysteine matches are written to
`coordinate_exclusions.tsv`. The reported run had zero such exclusions and
6,132 fits. No coordinate files are needed for the atlas replay.
