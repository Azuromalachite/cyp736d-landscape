# Package A — Seed and Provenance Audit (`SEED-R01` / `SEED-R02`)

## Status
- **`SEED-R01` (Seed Register):** Literature register established in [`seed_register.tsv`](seed_register.tsv) and [`resource_register.tsv`](resource_register.tsv) for *Iris domestica* (formerly *Belamcanda chinensis*) isoflavone synthase (`BcIFS`, subfamily `CYP736D`), *Iris germanica* (`IgIFS` / `IgCYP736D1`), and *Iris tectorum* (`ItIFS`). The **`OP413819` CDS ↔ `WYV92565.1` crosswalk is verified (`100%` exact SHA-256 match)**; `IgIFS`, `ItIFS`, and `IgCYP736D1` remain pending publisher-supplement sequence extraction.
- **`SEED-R02` (Hit Provenance):** Executed [`SEED-R02/fetch_provenance.py`](../SEED-R02/fetch_provenance.py) against live NCBI, UniProtKB, and UniParc APIs (**12 / 12 manifest records resolved, 0 retrieval/parse failures**: 1 local anchor file `WYV92565.1_local` + 2 live NCBI records `WYV92565.1` and `OP413819` + 9 live UniProtKB/UniParc hit records). Full machine-readable output is archived in [`SEED-R02/provenance_summary.json`](../SEED-R02/provenance_summary.json) and tabulated in [`SEED-R02/closest_hits.tsv`](../SEED-R02/closest_hits.tsv).

## Verified Crosswalk & Literature Evidence
- **Zhao et al. (2026), [Nature Communications](https://doi.org/10.1038/s41467-026-74916-x):** NCBI nucleotide accession **`OP413819`** (*Iris domestica* isoflavone synthase `IFS` mRNA, complete CDS) contains a single CDS (`1..1596`) with `/protein_id="WYV92565.1"` whose 531-aa translation matches local `MIN-R02/bcifs_wyv92565.fasta` identically (`sha256 = 584ee5aa4dda`, 0 differences; grouped as a 3-record exact-sequence group with `WYV92565.1_local` and live NCBI `WYV92565.1` in `provenance_summary.json`).
- **Residue-numbering verification (`L222` vs. `K222`):** Both `OP413819` and `WYV92565.1` carry **`Leu222` (`L`)**, **`Thr330` (`T`)**, and **`Ser456` (`S`)** (axial `Cys464` in `SFGSGRRICIG`), whereas Zhao et al. (Supplementary Fig. 72) cite catalytic triad residues `Lys222`, `Thr330`, and `Ser456`. Nearby lysines in `WYV92565.1` sit at `Lys209`, `Lys216`, `Lys238`, and `Lys247`. Do not map `Lys222` onto position 222 without verifying the source construct numbering from Supplementary Fig. 72.
- **Akashi et al. (2026), [Plant and Cell Physiology](https://doi.org/10.1093/pcp/pcag151):** Functional screening identified *Iris germanica* `CYP736D1` producing 2-hydroxyisoflavanone. Its sequence is not yet deposited in UniProtKB or NCBI Protein and remains tracked as `sequence_pending_external_supplement` without conflating it with `BcIFS` or `IgIFS`.

## Executed Provenance Audit of 9 Registered UniRef100 Hits
`MIN-R02/bcifs_mmseqs2.md` contains the top 300 UniRef100 MMseqs2 hits (out of 6,947 parsed from `uniref.a3m`) ranked by E-value. Live resolution of the 9 registered hits in [`SEED-R02/closest_hits.tsv`](../SEED-R02/closest_hits.tsv) (covering rank #1 by E-value plus the highest-identity hits at `46.5%–49.7%` in the 300-row excerpt; all 9 are uncharacterized TrEMBL/UniParc entries without biochemical assays) established:
- **Zero exact-sequence duplicates among the 9 hits:** All 9 targets have distinct SHA-256 hashes (lengths `479–520 aa`), proving that tied rounded MMseqs2 identities (`47.4%`, `47.0%`, `46.5%`) represent distinct proteins from distinct taxa.
- **Obsolete UniProtKB resolution:** `A0A5B7AFN4` is deleted/inactive in UniProtKB and resolves via `extraAttributes.uniParcId` to **`UPI0011B2A827`** (*Davidia involucrata*, 498 aa).
- **Taxonomic distribution (0 monocots among the 9 audited hits):** 8 hits are eudicots (*Vitis riparia* ×2 [with *V. piasezkii* also linked on `UPI00155A06C3`], *Davidia involucrata*, *Aquilegia coerulea*, *Syzygium oleosum*, *Parasponia andersonii*, *Camellia sinensis var. sinensis*, *Nyssa sinensis*) and rank #1 by E-value (`A0A0G7ZNY2`, `42.8%`) is a conifer (*Picea glauca*). Note that E-value ranks 2–11 and remaining `>=45%` hits outside these 9 rows were not individually fetched here.
- **Seed panel on `main`:** `MIN-R01/min_r01_curated_seeds.fasta` holds 8 Pfam `PF00067` (Cytochrome P450)-validated unique sequences; `BcIFS` (`WYV92565.1`) remains the sole verified `CYP736D` sequence anchor.

## Reproduction
Requires Python 3.10+ (stdlib only), outbound HTTPS access (NCBI/UniProt), and local `MIN-R02/bcifs_wyv92565.fasta`. From repository root:
```bash
python3 SEED-R02/fetch_provenance.py --out results/package-a --write-summary SEED-R02/provenance_summary.json
```

## Release Gate for Package B (`PROFILE-R01`)
- [x] `OP413819` CDS crosswalk to `WYV92565.1` verified (`exact_match = True`, `L222 / T330 / S456`)
- [ ] Independent publication-supported `IgIFS` / `ItIFS` / `IgCYP736D1` sequences recovered from publisher supplements
- [x] Exact-sequence duplicates verified across all resolved records (`0` among the 9 audited hits; `OP413819` grouped as `WYV92565.1` CDS alias in `provenance_summary.json`; all 9 hits verified as uncharacterized database entries without biochemical assays)
- [ ] At least two distinct validated `CYP736D` sequences for a multi-seed profile (singleton mode required until additional *Iris* sequences are recovered)
- [x] Registered top-9 hit source organisms, active/deleted status, `uniParcId` links, and SHA-256 hashes resolved (`0` failures)
- [ ] Full 6,947-hit FASTA export archived with database snapshot
