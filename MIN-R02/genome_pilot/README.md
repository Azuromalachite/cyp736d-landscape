# GENOME-R01–R06 Bounded *Iris* (`txid26378`) Nucleotide Discovery Pilot

Executed `2026-12-10 UTC` under [`proposals/GENOME-wgs-tsa-discovery.md`](../../proposals/GENOME-wgs-tsa-discovery.md). All recovered nucleotide translations are tagged `evidence_tier = H` (sequence/homology hypotheses; never catalytic or ancestral proof). Raw `.fsa_nt.gz` Transcriptome Shotgun Assembly (TSA) archives (`~300 MB` compressed) remain outside Git with SHA-256 hashes, BioProject accessions, assemblers, and sequencing platforms logged in [`iris_tsa_scan_manifest.tsv`](iris_tsa_scan_manifest.tsv).

---

## 1. Live NCBI Coverage Audit & Remote QBLAST Feasibility Test (`GENOME-R01`, `2026-12-10 19:03–19:19 UTC`)

- **Nuclear protein-annotation gap verified ([`iris_coverage_audit.tsv`](iris_coverage_audit.tsv), `HTTP 200`):** Out of `8` *Iris* (`txid26378`) and `49` Iridaceae (`txid26339`) NCBI Whole-Genome Shotgun (WGS) assemblies, **only `1` (`GCA_029216955.1` *Iris pallida*, `PRJNA813844`) carries NCBI nuclear protein annotation (`48/49` Iridaceae and `7/8` *Iris* assemblies lack NCBI Protein `nr` annotation)**. MacNeill et al. (2026) DOI [`10.56179/001c.162758`](https://doi.org/10.56179/001c.162758) (*Biodiversity Genomes*, 2026-06-01, *"The complete genome sequences of 38 species of Iridaceae (Asparagales, Magnoliopsida)"*) verified Crossref `HTTP 200`.
- **Unannotated *Iris* TSA expression resources:** `6` *Iris* TSA master projects hold **`901,030` transcripts** across `5` species:
  - *Iris domestica* `GGPC01` (`PRJNA430284`, `Trinity r20140413p1`, Illumina HiSeq): `420,285` transcripts.
  - *Iris pallida* `GKDS01` (`140,135`) + `GKDR01` (`96,680`) (`PRJNA813844`, `Isoseq3 v0.4.0`, PacBio Sequel — same BioProject as annotated genome `GCA_029216955.1`): `236,815` transcripts.
  - *Iris dichotoma* `GJFB01` (`PRJNA729120`, `Trinity v2.5.1`, Illumina HiSeq): `111,482` transcripts.
  - *Iris germanica* `GIQU01` (`PRJNA638517`, `Trinity v2.5.1`, Illumina HiSeq): `99,061` transcripts.
  - *Iris pseudacorus* `GKZS01` (`PRJNA1180065`, `Trinity v2.15.0`, Illumina NextSeq): `33,387` transcripts.
- **Remote NCBI BLAST web API (QBLAST) operational test ([`iris_qblast_pilot_manifest.tsv`](iris_qblast_pilot_manifest.tsv)):** All `4` bounded *Iris* (`txid26378[ORGN]`) `TBLASTN` jobs (`BcIFS WYV92565.1` and `CYP736A12 A0A371G8U6` × `tsa_nt` and `wgs`, bounded pilot cap `HITLIST_SIZE = 500` vs. the `5,000` proposal ceiling) submitted cleanly (`HTTP 200`, Request Identifiers [RIDs] `HNXXS2HT014`, `HNXY6H1C014`, `HNXYK0XM014`, `HNXZ13XM016`), observing `≥ 12 s` spacing and `≥ 60 s` per-RID polling. All `4` returned `Status=WAITING` (`HTTP 200` `SearchInfo` polls) past the `480 s` script polling deadline (`2026-12-10T19:13:59Z`) and remained `Status=WAITING` on a manual follow-up check at `19:19 UTC` (`> 15 min`), logged distinctly as `TIMED_OUT` (not no-hit).
- **Local TSA pivot vs. WGS boundary:** Per [`proposals/GENOME-wgs-tsa-discovery.md`](../../proposals/GENOME-wgs-tsa-discovery.md) (*"Prefer local searches of scoped assemblies if remote search is capped or impractical; record measured cost before scaling"*), we ran a full local 6-frame open reading frame (ORF) + 4-seed `pyhmmer.hmmer.phmmer` (`E ≤ 1e-5`) scan across all `6` *Iris* TSA archives (`504.9 s` on `4` CPU threads against cached `.fsa_nt.gz`, `1,176,880` ORFs `≥ 120 aa`; initial live download + 1-thread run took `714.1 s`). Local TSA scanning covers spliced mRNA assemblies only; splice-aware genomic exon/intron reconstruction on the `7` unannotated *Iris* WGS assemblies (`GENOME-R03`, requiring `miniprot`, which is not installed locally) remains `proposed`.

---

## 2. Complete 6-Archive *Iris* TSA Recovery & `pyfamsa` MSA Landmark Audit (`GENOME-R02 / R04 / R06`)

All `6` TSA archives were searched with `4` seeds (`BcIFS WYV92565.1`, *I. pallida* `KAJ6813203.1`, *Asparagus* `ONK66679.1`, `CYP736A12 A0A371G8U6`; `E ≤ 1e-5`, bitscore `≥ 180` union pool `n = 111` ORFs). All `111` pooled ORFs were first aligned by `pyfamsa` multiple sequence alignment (MSA; `AGENTS.md` Invariant 2) alongside `BcIFS`, `KAJ6813203.1`, `KAJ6793392.1`, `ONK66679.1`, and `CYP736A12` before selecting the `49` candidates (`47` unique transcripts, `37` globally unique trimmed sequences, `25` non-subsumed unique sequences) that reach `≥ 55.0%` global `BLOSUM62` identity to `BcIFS` (`open = -10.0`, `extend = -0.5`, penalized end gaps, matches / ungapped pairs, query coverage [`qcov`] reported separately) or carry MSA-verified K-helix `EXXR`, axial `C464`, and pre-heme `S456=S` ([`iris_tsa_cyp736_candidates_msa.tsv`](iris_tsa_cyp736_candidates_msa.tsv)).

**Landmark convention:** The audit tracks both the **`ORTH-3WAY` 12-landmark set** (`L222, D322, V326, F327, D329, T330, L391, V394, I395, S456, C464, T507`, reported in `msa_orth12_matched / msa_orth12_observed`) and the **extended 14-landmark set** adding proximal aromatic-wall residues `F117` and `F129` (`msa_landmarks14_matched / msa_landmarks14_observed`). The 8-residue motif shorthand **`D329–T330–L391–V394–I395–S456–C464–T507`** summarizes I-helix acid-alcohol (`D329–T330`), Substrate Recognition Site 5 (`SRS5 = L391–V394–I395`), pre-heme position (`S456`), axial Cys (`C464`), and distal `T507` (`BcIFS` = `D–T–L–V–I–S–C–T`).

| Species (`TSA`, BioProject, Platform) | Transcripts | ORFs `≥ 120 aa` | `BcIFS` / `ONK` `phmmer` Hits | Audited ORFs / Transcripts / Uniq / Non-sub | MSA `S456=S` (`EXXR`+`C464`) [Full-len] | Key Recovered Transcripts (`H`, `BLOSUM62 -10/-0.5` vs. `BcIFS` / `ONK66679.1`) |
|---|---:|---:|---:|---|---:|---|
| *Iris domestica* (`GGPC01`, `PRJNA430284`, Illumina `Trinity`) | `420,285` | `160,319` | `465` / `432` | `4` / `4` / `3` / `2` | `3` [`3`] | **`GGPC01011939.1`** (`531 aa`, **`100.0%` id, `100.0%` qcov**, SHA `584ee5aa4dda` = **exact `BcIFS WYV92565.1` control**, `12/12` `ORTH-3WAY`, `14/14` ext.); `GGPC01006300.1` & `GGPC01156798.1` (identical `524 aa` trimmed protein `79a221d6b277`, `57.65%` vs. `BcIFS` / **`60.18%` vs. `ONK66679.1`**, `D–T–S–L–F–S–C–T`) |
| *Iris pallida* (`GKDS01` + `GKDR01`, `PRJNA813844`, PacBio `Isoseq3`) | `236,815` | `712,983` | `1,638` / `1,532` | `34` / `32` / `23` / `12` | `31` [`16`] | **`7` transcripts** (`5` `GKDS01` + `2` `GKDR01`; `514 aa`, `92.61%` id, `96.80%` qcov, SHA `e50d8d3d7739` = **exact `KAJ6813203.1` control**); **`6` `GKDS01` transcripts** (`518 aa`, `92.23%` id, `96.99%` qcov, SHA `982357c5c952` = **exact `KAJ6793392.1` control**); `GKDS01041124.1` & `GKDS01134553.1` flagged `frameshift_multi_orf_flag = 1` |
| *Iris dichotoma* (`GJFB01`, `PRJNA729120`, Illumina `Trinity`; unannotated in `nr`) | `111,482` | `165,345` | `383` / `372` | `7` / `7` / `7` / `7` | `7` [`6`] | **`GJFB01046870.1`** (`536 aa`, **`99.81%` id, `100.0%` qcov**, `14/14`) + `3` isoforms (`98.11–99.44%`); `GJFB01010591.1`, `GJFB01043336.1`, `GJFB01067650.1` (`57.65–59.18%` vs. `BcIFS` / **`60.22–64.06%` vs. `ONK66679.1`**, `D–T–S–L–F–S–C–T`) |
| *Iris germanica* (`GIQU01`, `PRJNA638517`, Illumina `Trinity`; unannotated in `nr`) | `99,061` | `85,553` | `173` / `162` | `2` / `2` / `2` / `2` | `2` [`2`] | **`GIQU01046142.1`** (`522 aa`, **`91.89%` id, `97.55%` qcov**, `14/14`, `H` — **not equated to unreleased `IgCYP736D1 AB538229`** without sequence verification); **`GIQU01019354.1`** (`517 aa`, `56.78%` vs. `BcIFS` / **`61.24%` vs. `ONK66679.1`**, `D–T–S–L–F–S–C–T`) |
| *Iris pseudacorus* (`GKZS01`, `PRJNA1180065`, Illumina `Trinity`; unannotated in `nr`) | `33,387` | `52,680` | `174` / `164` | `2` / `2` / `2` / `2` | `0` [`0`] | **`GKZS01012360.1`** (`398 aa` C-term partial, `81.16%` id, `74.95%` qcov, `11/12` `ORTH-3WAY` / `12/13` ext. match `BcIFS`, differing only at **`456 = Y`** — unverified single-contig `n = 1` 1-nt codon difference); **`GKZS01012359.1`** (`121 aa` N-term partial, `75.83%` id, `F117`; kept unconcatenated) |
| **Total (5 *Iris* species, 6 TSAs)** | **`901,030`** | **`1,176,880`** | **`2,833` / `2,662`** | **`49` / `47` / `37` / `25`** | **`43` [`27`]** | All `3/3` public *Iris* `CYP736D` proteins recovered at exact `100%` SHA-256 identity (`WYV92565.1`, `KAJ6813203.1`, `KAJ6793392.1`); `3` unannotated *Iris* species recovered |

### Key Scientific Findings (`H` tier only)

1. **All `3` public *Iris* `CYP736D` positive controls passed at `100%` SHA-256 identity:** *I. domestica* `GGPC01011939.1` (`584ee5aa4dda`) exactly recovers `BcIFS WYV92565.1`; `7` *I. pallida* `GKDS01`/`GKDR01` transcripts (`e50d8d3d7739`) exactly recover `KAJ6813203.1`; and `6` *I. pallida* `GKDS01` transcripts (`982357c5c952`) exactly recover `KAJ6793392.1`.
2. **Nuclear protein-annotation blind spot confirmed (`GENOME-R06`):** All `3` *Iris* species absent from NCBI `nr` for `CYP736D` (*I. dichotoma*, *I. germanica*, *I. pseudacorus*) yield high-identity `CYP736D` transcripts directly from public TSA (`99.81%`, `91.89%`, and `81.16%` `BLOSUM62` identity to `BcIFS`). Earlier protein-only sparsity therefore reflects absent nuclear annotation (`48/49` Iridaceae assemblies unannotated) rather than biological restriction to *I. domestica* and *I. pallida*.
3. **Conserved 3-species *Iris* `CYP736` paralog group (`S456=S`, `SRS5 = S–L–F`, I-helix `A–S`) shows higher pairwise identity to *Asparagus* `ONK66679.1` than to `BcIFS`:** In `3/5` sampled *Iris* TSA species (*I. domestica* `GGPC01006300.1`/`GGPC01156798.1`, *I. dichotoma* `GJFB01010591.1`/`GJFB01043336.1`/`GJFB01067650.1`, and *I. germanica* `GIQU01019354.1`; not detected in `GKDS01`/`GKDR01` or `GKZS01` — so not termed "pan-*Iris*"), a reproducible `CYP736` paralog group retains pre-heme **`S456=S`**, `D329–T330`, `F117/F129`, and `T507`, but carries divergent **`SRS5 = S–L–F`** (`S391–L394–F395`, distinct from both `BcIFS` `L–V–I` and *Asparagus* `ONK66679.1` `N303–I306–F307` / `XP_020270790.1` `S297–M300–F301` in [`ORTH-3WAY/results/asparagales_cyp736d_landmarks.tsv`](../../ORTH-3WAY/results/asparagales_cyp736d_landmarks.tsv)) and divergent I-helix **`A–S`** (vs. `V326–F327`). Crucially, every member of this group aligns at **`60.18–64.06%`** `BLOSUM62` identity to *Asparagus officinalis* `ONK66679.1` versus **`56.78–59.18%`** to `BcIFS` (whereas the *Iris* `CYP736D` orthologues align at `91.89–100.0%` to `BcIFS` and `52.37–54.65%` to `ONK66679.1`), showing why it must not be called a `BcIFS` "sister clade" prior to rooted maximum-likelihood (ML) phylogeny (`GENOME-R05` / `NEXT-C`).
4. **Provisional single-contig `Y456` variant & 5-species codon audit in *Iris* ([`audit_iris_preheme_codons.py`](audit_iris_preheme_codons.py) → [`iris_preheme_codon_audit.tsv`](iris_preheme_codon_audit.tsv)):** Live NCBI E-utilities retrieval (`2026-12-17 UTC`, `HTTP 200`) verifies that `GKZS01012359.1` (`Iripse#TRINITY_DN21936_c0_g1`, `363 nt`, `121 aa` N-term partial) and `GKZS01012360.1` (`Iripse#TRINITY_DN21936_c0_g2`, `1,197 nt`, `398 aa` + stop C-term partial) belong to the same Trinity component (`DN21936_c0`, `PRJNA1180065`). `GKZS01012360.1` retains `L–V–I` and `V–F` but encodes pre-heme codon **`TAT` (Tyr)** inside `TATTTCGGCTCCGGCAGGAGGATGTGTGTGGGG` (`YFGSGRRMCVG`), whereas all `4` `S456=S` *Iris* species (*I. domestica* `GGPC01011939.1`, *I. pallida* `GKDR01011500.1` & `GKDS01005134.1`, *I. dichotoma* `GJFB01046870.1`, *I. germanica* `GIQU01046142.1`) encode **`TCC` (Ser)** (`TCCTTCGGCTCCGGCAGGAGGATCTGCAT[A/T]GGG`, `SFGSGRRICIG`) — a **2-nucleotide codon difference (`TCC` vs. `TAT`)** resting on a single Trinity contig (`n = 1`), still requiring raw-read or WGS confirmation. Neither `S456=S / S–L–F` nor `Y456 / L–V–I` establishes isoflavone synthase (IFS) catalytic activity, substitution polarity, or evolutionary order without rooted ML phylogeny (`GENOME-R05`) and biochemical assays.

---

## 3. Stage 2 Non-*Iris* Iridaceae Control: *Freesia* (`GIYA01`, Crocoideae) TSA Audit

To test whether `CYP736D` (`S456=S` + `SRS5 = L–V–I`) or the 3-species *Iris* `S456=S / S–L–F` paralog group extends into sister subfamily **Crocoideae**, we scanned the only non-*Iris* Iridaceae TSA master recorded in [`iris_coverage_audit.tsv`](iris_coverage_audit.tsv) (`2026-12-10 UTC`): *Freesia hybrid cultivar* **`GIYA01`** (`taxid:867926`, `PRJNA656641`, `Freesia corm unigenes`, `Trinity NOV-2018`, `Illumina HiSeq`, `43,697` transcripts, `27,926` ORFs `≥ 120 aa`, SHA-256 `37fc121c7ad7`, live `2026-12-17 UTC` `HTTP 200`; [`freesia_giya01_scan_manifest.tsv`](freesia_giya01_scan_manifest.tsv), [`freesia_giya01_cyp736_candidates_msa.tsv`](freesia_giya01_cyp736_candidates_msa.tsv)) using the 4-seed `pyhmmer` (`E ≤ 1e-5`, bitscore `≥ 160.0` matching `run_iris_tsa_local_pilot.py`) + 4-seed `pyfamsa` MSA pipeline (`28.0 s` runtime):

- **Result (`H` tier):** **`0` `CYP736D`-level (`≥ 55%` `BcIFS`) hits and `0` MSA-verified `S456=S` transcripts** detected (`83` `BcIFS`, `83` `KAJ6813203.1`, `81` `ONK66679.1`, `85` `CYP736A12` `phmmer` hits `E ≤ 1e-5`; `31` pooled ORFs with bitscore `≥ 160.0`).
- **Closest *Freesia* transcripts (`2` audited rows meeting `BcIFS ≥ 45%` or `ONK66679 ≥ 48%` or `CYP736A12 ≥ 50%` or `S456=S`):** `GIYA01001212.1` (`321 aa` non-Met partial inside a `4,845 nt` transcript, `47.34%` id / `60.08%` qcov to `BcIFS`, `47.47%` id / `67.09%` qcov to `ONK66679.1`, `EXXR=ESLR`, `GM|DT|GLL|PCT`) and `GIYA01042149.1` (`241 aa` non-Met partial inside a `2,195 nt` transcript, `45.58%` id / `42.56%` qcov to `BcIFS`, `42.42%` id / `49.04%` qcov to `ONK66679.1`, `EXXR=ETLR`, `AG|ET|GLL|PCT`). Both carry canonical **`P456`**.
- **Scope & power caveat:** `GIYA01` is a single-organ corm transcriptome (`43,697` unigenes) with shallow/fragmented CYP recovery (`83` `phmmer` hits vs. `173–1,638` in *Iris*; both closest hits are truncated non-Met partials, including a `4,845 nt` transcript yielding only a `321 aa` ORF, consistent with partial assembly/intron retention), and even `2/5` *Iris* TSAs did not express the `S456=S / S–L–F` paralog group. Non-detection in *Freesia* corms therefore does **not** prove genomic absence in Crocoideae; Stage 3 WGS `miniprot` screening across non-*Iris* Iridaceae assemblies (`GENOME-R03`, Section 5 below) directly addresses this gap.

---

## 4. Wave 1 Non-*Iris* Asparagales TSA Sweep (`16` Genera, `4` Families)

Executed on WS2 (`2026-12-17 UTC`, live `HTTP 200` for all `16/16` TSA archives; [`wave1_asparagales/asparagales_wave1_manifest.tsv`](wave1_asparagales/asparagales_wave1_manifest.tsv), [`wave1_asparagales/asparagales_wave1_candidates.tsv`](wave1_asparagales/asparagales_wave1_candidates.tsv), [`wave1_asparagales/asparagales_wave1_s456_and_top.fasta`](wave1_asparagales/asparagales_wave1_s456_and_top.fasta)) using the 4-seed `pyhmmer` + `pyfamsa` MSA pipeline (`evidence_tier = H`):

- **Asparagaceae (`6` TSAs across `4` subfamilies):** Step-1 `AS|DT|SLF|SCT` (`S456=S`) extends well beyond *Asparagus* (`Asparagoideae`) into **`Lomandroideae`** (*Lomandra longifolia* `GFBB01022026.1`, `449 aa`, `52.69%` to `BcIFS` / `62.65%` to `ONK66679.1`, `AS|DT|SLF|SCT`; *Cordyline australis* `GFHQ01000906.1`, `130 aa` partial, `74.62%` to `ONK66679.1`, `AS|DT|ALF|---`) and **`Agavoideae`** (*Yucca gloriosa* `GFHP01031893.1`, `176 aa` partial, `78.74%` to `ONK66679.1`, `--|--|SLF|SCT`).
- **Asphodelaceae (`2` *Aloe vera* TSAs):** *Aloe vera* `GFOB01102989.1` (**full-length `523 aa`**, `55.10%` to `BcIFS` / `60.92%` to `ONK66679.1`, **`AS|DT|SLF|TCT`**) and `GFQR01077606.1` (`162 aa` partial, `62.5%` to `BcIFS` / `70.0%` to `ONK66679.1`, `AS|DT|SLF|TL-`) show the `AS|DT|SLF` scaffold extends into sister family Asphodelaceae (with `T456`, matching *Nemastylis*).
- **Amaryllidaceae (`4` TSAs) & Orchidaceae (`4` TSAs):** `0` `CYP736`-level Step-1 or Step-2 hits (`S456=S` transcripts at `31–39%` identity belong to distant non-`CYP736` clan-71 P450s).
- **Step-2 (`V326–F327` + `L391–V394–I395`):** **`0/16`** across all non-Iridaceae Asparagales TSAs.

---

## 5. Wave 2 Unannotated Iridaceae WGS `miniprot` Sweep (`8` Genomes, `GENOME-R03`)

Executed on WS2 (`2026-12-17 UTC`, `miniprot 0.18-r281 --gff --trans`, `20` CPUs, 5-protein query panel `BcIFS`, *Iris* `GGPC01006300.1`, *Asparagus* `ONK66679.1`, canonical `P456` `CYP736` `A0A0E3SY51`, and `GeCYP93C2` outgroup + `pyfamsa` MSA verification; [`wave2_iridaceae_wgs/run_iridaceae_wave2.py`](wave2_iridaceae_wgs/run_iridaceae_wave2.py), [`wave2_iridaceae_wgs/iridaceae_wgs_manifest.tsv`](wave2_iridaceae_wgs/iridaceae_wgs_manifest.tsv), [`wave2_iridaceae_wgs/iridaceae_wgs_cyp736_candidates.tsv`](wave2_iridaceae_wgs/iridaceae_wgs_cyp736_candidates.tsv), [`wave2_iridaceae_wgs/iridaceae_wgs_cyp736_candidates.faa`](wave2_iridaceae_wgs/iridaceae_wgs_cyp736_candidates.faa)). Combined with all `7/7` public NCBI Iridaceae TSAs (`6` *Iris* + `1` *Freesia*), this covers every Iridaceae subfamily and tribe with public assembled sequence data (`Crocoideae`, `Iridoideae: Irideae`, `Trimezieae`, `Tigridieae`; `evidence_tier = H`):

| Assembly (`clade`) | `CYP736` Loci | `S456=S` | `VF` / `LVI` | Top Intact Genomic Locus (`pyfamsa` MSA vs. `BcIFS` / `Iris SLF`) |
|---|---:|---:|---:|---|
| `GCA_051016665.1` *Eleutherine latifolia* (`Tigridieae`) | `1` | `1` | `0 / 0` | `WGS_GCA_051016665.1_12` (`495 aa`, `0` internal stops, `0` fs, **`85.22%`** to *Iris* `SLF`, **`AS\|DT\|SLF\|SCT`**) |
| `GCA_056523705.1` *Herbertia lahue* (`Tigridieae`) | `1` | `1` | `0 / 0` | `WGS_GCA_056523705.1_07` (`501 aa`, `0` stops, `0` fs, **`82.04%`** to *Iris* `SLF`, **`AS\|DT\|SLF\|SCT`**) |
| `GCA_051253715.1` *Nemastylis tenuis* (`Tigridieae`) | `1` | `0` | `0 / 0` | `WGS_GCA_051253715.1_02` (`501 aa`, `0` stops, `0` fs, **`80.64%`** to *Iris* `SLF`, **`AS\|DT\|SLF\|TCT`**, `S→T456`) |
| `GCA_056904815.1` *Tigridia tuitensis* (`Tigridieae`) | `8` | `0` | `0 / 0` | `206–209 aa` partial copies (`GG\|DS\|GLV\|TCT`, `AG\|DT\|TLP\|PCT`) |
| `GCA_056593135.1` *Trimezia candida* (`Trimezieae`) | `1` | `0` | `0 / 0` | `WGS_GCA_056593135.1_05` (`471 aa`, `GG\|DS\|GLV\|TCT`) |
| `GCA_966184185.1` *Crocus tommasinianus* (`Crocoideae`, Chr) | `1` | `0` | `0 / 0` | `WGS_GCA_966184185.1_26` (`502 aa`, `0` stops, `0` fs, **`70.43%`** to *Iris* `SLF`, **`AS\|DP\|SLF\|PCT`** — secondary `S→P456` reversion) |
| `GCA_025631175.1` *Iris virginica* (`Irideae`, `3.2 kb` N50) | `2` | `0` | `0 / 0` | `498 aa` canonical `P456` `CYP736` loci (`GS\|DT\|ALL\|PCV`, `AS\|ET\|GLL\|PCV`; fragmented draft skim) |
| `GCA_036927545.1` *Iris macrosiphon* (`Irideae`, subg. *Limniris*, `1.72 Mb` N50) | `3` | `1` | **`2 / 2`** | Step-1 `_03` (`526 aa`, scaffold `...004.1`, `83.88%` to *Iris* `SLF`, `AS\|DT\|SLF\|SCT`) **+** **`23 kb` inverted-tandem Step-2 pair `_12` & `_13`** (`509 aa` coding + terminal stop at pos `510`, `0` internal stops, `0` fs, scaffold `...016.1`, **`82.09%`** to `BcIFS`, **`VF\|DT\|LVI\|YCT`**, `RFLYFGSGRRMCVG`) |

- **Independent genomic confirmation of subgenus *Limniris* `Y456`:** The intact inverted-tandem `509 aa` pair in Californian *I. macrosiphon* (`GCA_036927545.1`, `VF|DT|LVI|YCT`, `11/12` landmarks identical to `BcIFS`, differing only at `S456→Y456`) independently reproduces *I. pseudacorus* `GKZS01012360.1`, refuting a single-contig TSA sequencing-artifact explanation for `Y456`.

---

## 6. Reproduction

```bash
# Local 6-archive Iris TSA scan + pyfamsa MSA (~8.4 min on 4 CPUs with cached .fsa_nt.gz;
# downloads ~300 MB compressed outside Git on first run):
uv run MIN-R02/genome_pilot/run_iris_tsa_local_pilot.py \
  --repo-root . --cache-dir /tmp/iris_tsa_cache --out-dir /tmp/iris_tsa_out --cpus 4

# 5-species Iris pre-heme codon & FASTA header audit (stdlib-only, live NCBI E-utilities):
python MIN-R02/genome_pilot/audit_iris_preheme_codons.py --out-tsv MIN-R02/genome_pilot/iris_preheme_codon_audit.tsv

# Stage 2 Freesia GIYA01 (Crocoideae) TSA scan (~28 s, ~12.7 MB compressed):
uv run MIN-R02/genome_pilot/run_freesia_giya01_pilot.py \
  --repo-root . --cache-dir /tmp/freesia_cache --out-dir MIN-R02/genome_pilot --cpus 4 --force-download

# Optional: reproduce the 4-job remote NCBI QBLAST TBLASTN feasibility test (requires real --email):
uv run MIN-R02/genome_pilot/run_iris_tblastn_pilot.py \
  --base-dir . --cache-dir /tmp/qblast_cache --out-dir /tmp/qblast_out --email you@example.org
```
