# MIN-R01 — `CYP736` & Control Seed Audit

- **Study ID:** `MIN-R01`
- **Phase / Program:** `Phase I / CYP736 Seed Audit`
- **Status:** `completed`
- **Evidence Tier:** `E2`, `H` (curated biochemically characterized seeds alongside UniProtKB/NCBI sequence snapshots)
- **Runtime:** `stdlib` (Python 3.10+ standard library only)

## Plain-Language Summary

`MIN-R01` assembles the Pfam `PF00067`-validated functional seed panel and reference query snapshots anchoring downstream sequence and HMM analyses. It curates `8` verified, motif-checked (`FxxGxRxCxG`, `ExxR`, N-terminal Pro-rich hinge, `450–560 aa`) sequences in [`min_r01_curated_seeds.fasta`](min_r01_curated_seeds.fasta)—monocot `CYP736D` (`BcIFS` / `WYV92565.1`, *Iris domestica*, `531 aa`, `SFGSGRRICIG`), `4` `CYP736A` controls, and `3` legume `CYP93C` isoflavone synthase controls—alongside a `250`-entry UniProtKB `CYP736` snapshot (`uniprot_cyp736_250.json`).

**Scope & non-claims:** `uniprot_cyp736_250.json` stores the first `250` results of a capped UniProt text query (a lower bound that omits later *Iris pallida* deposits `A0AAX6DNM9`/`A0AAX6DNI0`). Four Akashi et al. (2026) *Iris* accessions (`AB538229`, `LC177363`, `LC942400`, `LC942401`, live-confirmed ENA `404` / NCBI `400` on `2026-12-09 UTC`) and two genome-locus controls (`LjCYP736A2`, `CtF6H_CYP706S4`) are tracked explicitly in the manifest without inferring their sequences.

## Files

| File | Description |
| :--- | :--- |
| [`min_r01_seed_manifest.csv`](min_r01_seed_manifest.csv) | `15`-row functional seed and control manifest (`8` in FASTA, `1` verified in [`../CYP71F/README.md`](../CYP71F/README.md), `4` unreleased INSDC *Iris* accessions, `2` pending external deposits). |
| [`min_r01_curated_seeds.fasta`](min_r01_curated_seeds.fasta) | `8` `PF00067`- and motif-validated unique P450 seed protein sequences (`BcIFS`, `4` `CYP736A`, `3` `CYP93C`). |
| [`uniprot_cyp736_250.json`](uniprot_cyp736_250.json) | Compact `250`-entry UniProtKB `CYP736` (`PF00067`) snapshot used for pre-heme motif scans (`MIN-R02`) and neighborhood panels (`PHASE-V`). |
| [`min_r01_seed_hits.json`](min_r01_seed_hits.json) | Raw `PF00067`-filtered UniProtKB search results across `5` targeted family/taxon queries (`CYP736D_or_Iridaceae`, `CYP736A_family`, `CYP93C_family`, `Triticum_CYP71F`, `Carthamus_P450`). |
| [`ncbi_cyp736d_query.json`](ncbi_cyp736d_query.json) | NCBI Protein keyword query snapshot (`5` records returned for `CYP736D`/`CYP736A` seed terms). |
| [`fetch_seeds.py`](fetch_seeds.py) | Step 1 stdlib script querying UniProtKB (`PF00067`-filtered) to write `min_r01_seed_hits.json` and `uniprot_cyp736_250.json`. |
| [`fetch_seed_fastas.py`](fetch_seed_fastas.py) | Step 2 stdlib script fetching explicit curated accessions, validating P450 motifs, deduplicating exact sequences, and writing the FASTA and manifest. |

## Related Studies

- `CYP736D` sequence-boundary audit and *Iris* TSA/WGS pilot: [`../MIN-R02/README.md`](../MIN-R02/README.md)
- Package A seed register and live provenance audit: [`../SEED-R01/README.md`](../SEED-R01/README.md), [`../SEED-R02/README.md`](../SEED-R02/README.md)
