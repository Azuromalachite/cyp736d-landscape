# SEED-R01 — Package A *Iris* `CYP736D` Seed & Resource Register

- **Study ID:** `SEED-R01`
- **Phase / Program:** `Phase II / Package A Seeds`
- **Status:** `partial`
- **Evidence Tier:** `E2`, `H` (published biochemical isoflavone synthase reports paired with sequence-provenance registers)
- **Runtime:** `data_only` (0 Python scripts; curated report and TSV registers only)

## Plain-Language Summary

`SEED-R01` maintains the Package A literature seed and public genomic-resource registers for *Iris* isoflavone synthase (`CYP736D`) sequences across Zhao et al. (2026) and Akashi et al. (2026). It documents the verified `100%` SHA-256 crosswalk between NCBI nucleotide CDS `OP413819` (`1..1596`) and protein `WYV92565.1` (`531 aa`, `sha256 = 584ee5aa4dda`), confirming **`Leu222`**, **`Thr330`**, and **`Ser456`** (flagging the `Lys222` numbering discrepancy with Zhao et al. Supplementary Fig. 72), and synthesizes the live provenance audit executed in [`../SEED-R02/README.md`](../SEED-R02/README.md).

**Scope & non-claims:** Status remains `partial` because `IgIFS` and `ItIFS` sequences remain pending publisher-supplement extraction and four Akashi et al. (2026) INSDC accessions (`AB538229`, `LC177363`, `LC942400`, `LC942401`) returned live ENA `404` / NCBI `400` (`2026-12-09 UTC`). Unreleased accessions are never inferred or equated to `BcIFS` or unverified TSA transcripts, and `BcIFS` (`WYV92565.1`) remains the sole verified `CYP736D` seed anchor in this package.

## Files

| File | Description |
| :--- | :--- |
| [`package_a_report.md`](package_a_report.md) | Package A synthesis report covering `SEED-R01` seed status, the `OP413819` ↔ `WYV92565.1` crosswalk (`L222`/`T330`/`S456`), `SEED-R02` hit provenance, and `PROFILE-R01` release gates. |
| [`seed_register.tsv`](seed_register.tsv) | `8`-row *Iris* `CYP736D` seed register (`2` verified exact-match `BcIFS` records, `2` pending supplement extraction, `4` unreleased INSDC accessions). |
| [`resource_register.tsv`](resource_register.tsv) | `6`-row public *Iris* SRA BioProject, *I. pallida* genome assembly (`GCA_029216955.1`), and TSA (`GKDS00000000`, `GKDR00000000`) register. |

## Related Studies

- Live hit provenance and SHA-256 verification: [`../SEED-R02/README.md`](../SEED-R02/README.md)
- Downstream HMM profile workflow gated by Package A: [`../PROFILE-R01/README.md`](../PROFILE-R01/README.md)
