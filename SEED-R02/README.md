# SEED-R02 — Independent Hit Provenance & Crosswalk Audit

- **Study ID:** `SEED-R02`
- **Phase / Program:** `Phase II / Independent Seed Expansion`
- **Status:** `partial`
- **Evidence Tier:** `H` (public database sequence provenance without biochemical assays on audited hits)
- **Runtime:** `stdlib` (Python 3.10+ standard library only)

## Plain-Language Summary

`SEED-R02` runs live NCBI, UniProtKB, and UniParc provenance verification for the *Iris domestica* `BcIFS` anchor (`WYV92565.1` / `OP413819`) and `9` registered closest UniRef100 MMseqs2 hits from [`../MIN-R02/bcifs_mmseqs2.md`](../MIN-R02/bcifs_mmseqs2.md) (rank `#1` by E-value plus the highest-identity hits at `46.5%–49.7%`), resolving `12/12` manifest records with `0` failures (`2026-12-08 UTC`). It confirms that obsolete UniProtKB `A0A5B7AFN4` resolves cleanly to UniParc `UPI0011B2A827` (*Davidia involucrata*, `498 aa`), that all `9` hits carry distinct SHA-256 sequence hashes (`479–520 aa`, `8` eudicots + `1` conifer *Picea glauca*, `0` monocots), and that local `WYV92565.1`, live NCBI `WYV92565.1`, and `OP413819` CDS form one exact-sequence group (`584ee5aa4dda`, `L222 / T330 / S456`).

**Scope & non-claims:** All `9` audited UniRef100 hits are uncharacterized TrEMBL/UniParc entries (`H` tier) without biochemical assays. Status remains `partial` because only `9` selected rows of the top-`300` MMseqs2 excerpt (and not the full `6,947`-hit archive) were fetched here, and exact sequence grouping does not imply identical taxonomy or verified enzymatic function.

## Files

| File | Description |
| :--- | :--- |
| [`closest_hits.tsv`](closest_hits.tsv) | `9`-row provenance table of audited UniRef100 hits with MMseqs2 rank/metrics, resolved accessions, lengths, SHA-256 prefixes, and primary organisms. |
| [`provenance_summary.json`](provenance_summary.json) | Machine-readable provenance receipt for all `12` resolved records (`0` unresolved) with UTC timestamps, HTTP `200` statuses, raw/sequence SHA-256 digests, and exact-sequence groups. |
| [`fetch_provenance.py`](fetch_provenance.py) | Stdlib-only script querying NCBI/UniProtKB/UniParc, resolving deleted UniProtKB records to UniParc, and verifying the `OP413819` ↔ `WYV92565.1` CDS crosswalk. |

## Related Studies

- Package A narrative report and seed register: [`../SEED-R01/README.md`](../SEED-R01/README.md)
- Source MMseqs2 table and boundary audit: [`../MIN-R02/README.md`](../MIN-R02/README.md)
