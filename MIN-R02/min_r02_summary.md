# MIN-R02 Evolutionary Boundary & Sequence Audit of `CYP736D` (`BcIFS` / `WYV92565.1`)

## 1. UniRef100 MMseqs2 Search Overview

- **Query:** `WYV92565.1` (*Iris domestica*, formerly *Belamcanda chinensis*, `BcIFS` / `CYP736D`, **531 aa**).
- **Total UniRef100 hits:** **6,947** (top 300 ranked by E-value archived in [`bcifs_mmseqs2.md`](bcifs_mmseqs2.md)). Note that `WYV92565.1` itself post-dates this ColabFold UniRef100 snapshot.
- **Rank #1 by E-value:** `A0A0G7ZNY2` (`E = 5.79e-146`, `42.8%` MMseqs2 identity, `94.7%` coverage).
- **Highest sequence identity:** `UPI00155A06C3` (`49.7%` MMseqs2 identity, rank #12 by E-value `6.80e-139`, `91.3%` coverage).
- **P450 Nomenclature Context:** The `43–50%` identity ceiling between `BcIFS` and `CYP736A/B/C/E` sits squarely inside the Cytochrome P450 Nomenclature Committee's canonical family/subfamily window (`> 40%` same family, `< 55%` distinct subfamily), consistent with its assignment as a distinct `CYP736D` subfamily rather than an unassignable orphan.

## 2. Individual Audit of the 4 Highest-Identity Uncharacterized Hits

All pairwise identities below were recomputed with Needleman–Wunsch affine-gap global alignment (`BLOSUM62`, `gap_open = -11`, `gap_extend = -1`). Obsolete UniProtKB accession `A0A5B7AFN4` resolves cleanly to UniParc `UPI0011B2A827`.

| Target Accession | Resolved ID | MMseqs2 Rank (E-value) | MMseqs2 Local ID | BLOSUM62 Aligned-Col ID | Length | Organism | Pre-Heme Motif | I-Helix Motif | `271–288` Q/E Tract |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- | :--- | :--- | :---: |
| `UPI00155A06C3` | `UPI00155A06C3` | #12 (`6.80e-139`) | 49.7% | 50.9% | 498 aa | *Vitis riparia* | `PFGSGRRGCPG` (`P`) | `AGSMDTSAT` | No |
| `UPI00155A9E82` | `UPI00155A9E82` | #18 (`1.74e-138`) | 47.4% | 50.9% | 494 aa | *Vitis riparia* | `PFGSGRRGCPG` (`P`) | `AASMDTSAT` | No |
| `A0A5B7AFN4` | `UPI0011B2A827` | #121 (`4.34e-135`) | 47.4% | 49.2% | 498 aa | *Davidia involucrata* | `PFGSGRRGCPG` (`P`) | `AASMDTSAT` | No |
| `A0A4S4E4Q8` | `A0A4S4E4Q8` | #15 (`1.27e-138`) | 46.5% | 48.2% | 503 aa | *Camellia sinensis var. sinensis* | `PFGAGRRGCPG` (`P`) | `AASMDTSST` | No |

**Takeaway:** All four highest-identity UniRef100 hits are **eudicots** (*Camellia sinensis var. sinensis*, *Davidia involucrata*, *Vitis riparia*) carrying the canonical `Pro` pre-heme residue (`PFGAGRRGCPG` / `PFGSGRRGCPG`), canonical Ala/Gly-rich plant `CYP736` I-helices aligned to `BcIFS` `EVFMDTLRT`, and no `Gln/Glu`-rich insertion. None are monocot `CYP736D` orthologs.

## 3. Rare Pre-Heme `Ser456` Variant Across UniProt `CYP736` (`n = 250`)

- **Motif-matching entries (`(.)F..G.R.C.G`):** **236 / 250**.
- **Pre-heme residue distribution:** `P`: 232, `L`: 2, `S`: 1, `A`: 1 (**232 / 236 = 98.3% `Pro`**).
- `BcIFS` (`WYV92565.1`) carries **`SFGSGRRICIG`** (`Ser456`). Across the 236 motif-matching UniProt `CYP736` entries, only **4** non-`Pro` variants occur:

| Accession | Pre-Heme Residue | Heme Motif | Length | BLOSUM62 Aligned-Col ID to BcIFS | Organism | Annotation |
| :--- | :---: | :--- | :---: | :---: | :--- | :--- |
| `A0A0G7ZNT2` | `L` | `LFGGGRRRCPG` | 496 aa | 40.1% | *Picea glauca* | Cytochrome P450 CYP736B16 |
| `A0A0G7ZNZ2` | `L` | `LFGGGRRRCPG` | 483 aa | 41.0% | *Picea glauca* | Cytochrome P450 CYP736B18 |
| `A0A0G7ZP13` | `S` | `SFGAGRRRCPG` | 512 aa | 42.0% | *Picea glauca* | Cytochrome P450 CYP736B6 |
| `A0A6P6G882` | `A` | `AFGSGRRMCPG` | 502 aa | 44.8% | *Ziziphus jujuba* | Cytochrome P450 CYP736A12 |

## 4. Sequence-Length & Insertion Audit (`BcIFS` vs. `CYP736A12` `A0A371G8U6`)

- **Pairwise BLOSUM62 alignment (`WYV92565.1`, 531 aa vs. `A0A371G8U6`, 497 aa):** **46.8%** aligned-column identity (**43.6%** global identity).
- **N-terminal leader:** The conserved `PLPPG` hinge begins at residue **43** in `WYV92565.1`, giving a **42-aa N-terminal leader** (residues `1–42`).
- **I-helix catalytic motifs:** `BcIFS` = **`EVFMDTLRT`** (pos `325`) vs. `CYP736A12` = **`AGSMDTSAT`** (pos `293`).
- **Insertions `≥ 4 aa` in `BcIFS` relative to `CYP736A12` (`BLOSUM62` alignment):**
  - `BcIFS[2..5]` (4 aa, after `A0A371G8U6` pos 1): `AAAA`
  - `BcIFS[12..20]` (9 aa, after `A0A371G8U6` pos 7): `ALLLGAGGG`
  - `BcIFS[39..43]` (5 aa, after `A0A371G8U6` pos 25): `SRQLP`
  - `BcIFS[271..278]` (8 aa, after `A0A371G8U6` pos 252): `KQQQQHDR`
  - `BcIFS[285..288]` (4 aa, after `A0A371G8U6` pos 258): `GSVV`

## 5. Methodological Scope & Next Steps (Phase II)

- `ncbi_asparagales_cyp736.json` (`0` hits) and `ncbi_monocot_cyp736.json` (`60` hits, mostly `CYP81E` and non-P450 isoflavone enzymes) document **annotation-based NCBI text queries**, confirming that monocot `CYP736` genes are largely unannotated by gene name in NCBI Protein. They are **not** substitutes for sequence-similarity mining.
- **Next Phase II steps (`GENOME-R01–R06`):** (1) execute taxonomy-guided nucleotide discovery ([`proposals/GENOME-wgs-tsa-discovery.md`](../proposals/GENOME-wgs-tsa-discovery.md)) — the bounded *Iris* (`txid26378`) annotation coverage audit (`48/49` Iridaceae assemblies unannotated) and 6-archive local TSA pilot (`901,030` transcripts, `49` MSA-verified ORFs across `47` transcripts and `5` *Iris* species, recovering all `3` public *Iris* `CYP736D` proteins at `100%` SHA-256 identity plus `3` unannotated species) are `completed` in [`MIN-R02/genome_pilot/README.md`](genome_pilot/README.md), while local splice-aware WGS `miniprot` reconstruction (`GENOME-R03`) and Iridaceae/Asparagales expansion remain `proposed`; (2) build a rooted maximum-likelihood phylogeny (`MAFFT` + `IQ-TREE`, `GENOME-R05`) with `CYP93C` and `CYP71` outgroups to test the evolutionary origin of `CYP736D`.
