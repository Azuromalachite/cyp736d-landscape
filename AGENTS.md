# cyp736d-landscape — repository operating guidance

Read this before changing anything. Keep this file lean: durable defect analyses and artefact notes live in [`docs/decisions.md`](docs/decisions.md), branch/promotion rules in [`docs/lanes-and-promotion.md`](docs/lanes-and-promotion.md), the machine-checked study map in [`contracts/studies.json`](contracts/studies.json), and the modularization roadmap in [`proposals/MOD-modularization-roadmap.md`](proposals/MOD-modularization-roadmap.md).

## What this is

A structural and sequence audit around one question: is the displaced heme in legume isoflavone synthase `8E83` (`CYP93C`, *Medicago truncatula*, `2.00 Å`) an evolved catalytic specialization or a crystallization artefact? Supporting studies supply the global PDB P450 heme-geometry atlas, convergently evolved monocot IFS `CYP736D` (`BcIFS` / `WYV92565.1`, *Iris domestica*) and its nucleotide/protein neighbourhood, co-folding panels, and rice CYPome motif audits.

**Status: research code under active audit.** Correctness of recorded numbers takes priority over API stability; during active script migration, follow entry-point compatibility rules in [`proposals/MOD-modularization-roadmap.md`](proposals/MOD-modularization-roadmap.md).

## Run & verify

Four runtime classes are tracked in [`contracts/studies.json`](contracts/studies.json):
- **Standard library only (`Python 3.10+`):** `STR-R02`, `MIN-R01`, `SEED-R02`, `PROFILE-R01`, `NEXT-I-III`, `ACT-BENCH`, `src/cyp_landscape/`, `tools/`, `tests/`, and `docs/readme_claim_audit_checks.py`.
- **`uv run` + PEP 723 `# /// script`:** `STR-R03`, `MECH`, `CYP71F`, `ORTH-3WAY`, `PHASE-V`, `NEXT-E`, and `ACT`.
- **Mixed:** `STR-R01` (stdlib + PEP 723 `audit_8e83_wwpdb_density.py`), `MIN-R02` (stdlib + PEP 723 `genome_pilot/`), `LANDSCAPE` (`B2`/`C` stdlib; `D/compare_models.py` requires `numpy`), and `ACBC` (`audit_atlas.py` stdlib; `audit_coordinates.py` PEP 723).
- **Data/summary only (0 Python scripts):** `COFOLD`, `SEED-R01`.

```bash
python3 -I -X utf8 tools/check_repo.py                  # tracked index hygiene, links, contracts
python3 -I -X utf8 tools/check_mutants.py               # planted-defect mutation gate
PYTHONPATH=src python3 -m unittest discover -s tests -v
python3 -m unittest discover -s PROFILE-R01/tests -v
python3 docs/readme_claim_audit_checks.py               # committed-table & README check (must exit 0)
python3 MIN-R02/analyze_cyp736_boundary.py --out-json /tmp/r.json && cmp /tmp/r.json MIN-R02/cyp736_boundary_audit.json
```

On Windows PowerShell set `$env:PYTHONIOENCODING="utf-8"`. Root-anchored `/results/` is ignored in `.gitignore` and rejected by `tools/check_repo.py`. Activate opt-in local protected-branch hooks per clone:

```bash
git config core.hooksPath .githooks
python3 -I -X utf8 tools/check_local_main_guard.py --check-config
```

## Scientific invariants — do not regress these

1. **The comparison frame is part of the number.** `STR-R01/R02/R03` compute `Fe shift` and `heme tilt` by superposing the **16-residue proximal Cys-loop + L-helix Cα core (`Cys-2..Cys+13`) onto `5YLW` chain A**. `LANDSCAPE/D` (`anchor` / `direct`) and `NEXT-E` (`core_anchor`, `Distal_10A`) use distinct frames and must never be compared directly. State the frame beside every RMSD or tilt.
2. **A regex motif hit is a hypothesis until MSA confirms it.** Verify positional motifs (`EXXR+8/+11`, `SRS5/6`, pre-heme `FxxGxRxCxG`) at the true K-helix `EXXR` via MSA (`pyfamsa`), never by regex offset alone (see `docs/decisions.md` ADR-03 #1).
3. **One record per accession/version; deduplicate sequence bytes separately and preserve aliases.** Seven accession registers already exist — do not add an eighth. Reuse existing registers and log SHA-256 digests.
4. **Alignment identities require matched alignment policies.** Six policies are live: `BLOSUM62 −10/−0.5` Biopython (`CYP71F`, `NEXT-E`, `PHASE-V`, `ORTH-3WAY`, `STR-R03`, `ACT`, `MIN-R02/genome_pilot` TSA scans), `BLOSUM62 −10/−0.5` stdlib Gotoh (`LANDSCAPE/B2`, plus `−12/−1` stability check), `BLOSUM62 −11/−1` stdlib Gotoh (`MIN-R02`), `match=2/mismatch=−1, −5/−0.5` (`STR-R03/crosswalk_8e83.py`), `5`-sequence `pyfamsa` MSA aligned-residue identity (`MIN-R02/genome_pilot/wave2_iridaceae_wgs`), and `261`-taxon `MAFFT --auto` MSA aligned-residue identity (`PHASE-V/ml_expanded/ml_expanded_12landmarks.tsv`). Record backend, matrix, gap penalties, terminal-gap policy, denominator, and coverage with every percentage; never mix policies silently.
5. **Aligned-column identity ≠ aligned-residue identity.** They differ by `2.6–5.8` points in `LANDSCAPE/B2` (`matches / columns` vs. `matches / ungapped pairs`). Note `ORTH-3WAY/results/asparagales_cyp736d_landmarks.tsv` computes aligned-residue identity while naming its denominator column `aligned_cols` (`F25`). Always state the denominator explicitly.
6. **Evidence tier travels with the claim.** Closed tiers: `E1` (experimental structure/density), `E2` (`E2_in_vivo`, `E2_partner`: direct biochemical assay), `M2` (computational model — never catalytic proof), `H` / `H_function` (homology/phylogeny without assay). Preserve existing tier columns and prefer `evidence_tier`.
7. **Ligand density qualifies a structure before docking.** Run `PHASE-V/audit_density_wwpdb.py` before admitting any structure to a docking or benchmark panel (`8X3E` failed at `RSCC = 0.485`; `7CB9` at `0.574`).
8. **Record AF3 templates.** All 11 AF3 jobs retrieved `5YLW`/`6VBY`/`6B82` and zero retrieved `8E83` (`STR-R03/template_manifest.tsv`); if a future run retrieves `8E83`, agreement cannot count as independent corroboration.
9. **One geometry, one chain, one record.** Keep per-chain figures per-chain (`8E83` `Arg446.NH1–O1D`: `2.65 Å` in A vs. `5.49 Å` in B). In `STR-R02` atlas statistics, deduplicate by best-resolution representative per UniProt accession (`F5`) and separate disjoint vs. overlapping `SO4` arms (`F4`: 7 enzymes appear in both).
10. **Homology & HMM bounds (`F1`, `F22`–`F24`, `C7`–`C8`).** The older `49.7%` `BcIFS` max-identity ceiling is superseded by *I. pallida* `KAJ6813203.1` (`92.61%`) and `KAJ6793392.1` (`92.23%`) plus TSA recoveries; `BcIFS` carries `L222` (vs. published `K222`, `SEED-R01`). Never sum overlapping `UniRef + BFD/Env` ColabFold archives (`F22`), never equate NCBI organism strings with species (`F23`), always treat 250-UniProt / 300-MMseqs2 / 500-`clustered_nr` caps as lower bounds (`F24`), never claim cross-validation for the singleton `CYP736D` HMM (`C7`/`C8`), and never treat missing HMM scores (`NA`) as biological negatives.

## Known artefacts & deliberately absent claims

- **Known artefacts (details in [`docs/decisions.md`](docs/decisions.md) ADR-02):** Boltz-2.1 elongates `Fe–Sγ` (`3.006–3.059 Å`) across all 11 models (never initialize MD from these coordinates); Boltz-2.1 ternary runs are `n = 1`; AF3 vs. AFDB `3Di` differences (`12.5–25.0%`) are ligand-confounded.
- **No `8E83` mechanism verdict** and **no MD / Compound I / reaction barriers**. The earlier `30`-tip Kimura-NJ trees remain exploratory, while the `261`-taxon WS2 `IQ-TREE 3.1.4` `Q.PLANT+I+R7` ML + ASR tree (unrooted Newick, outgroup-bipartition evaluated on `Q43147` + `Q05047`) is now executed under `PHASE-V/ml_expanded/` (`H` tier, never catalytic proof; `evolution-run.md` trimming/clustering sensitivity checks remain pending).
- **Four unreleased INSDC *Iris* accessions (`AB538229`, `LC177363`, `LC942400`, `LC942401`)** remain `manual_pending` (`ENA 404 / NCBI 400`, `2026-12-09 UTC`). Never infer their sequences or equate TSA hits (e.g. `GIQU01046142.1`) to them.
- **External compute / paid APIs:** Never trigger paid cloud/API runs or bulk genome downloads without explicit user authorization.

## Conventions & change discipline

- **Units, naming & status vocabularies:** Å, degrees, `snake_case` for new data/scripts; distinguish **task/register `status`** (`completed`, `partial`, `proposed`, `deferred`, plus `conditional` in `MOD-task-register.tsv`) from **execution-receipt `status`** (`schemas/receipt.schema.json`: `completed`, `partial`, `empty`, `capped`, `timed_out`, `failed`, `unavailable`) and **source-manifest `outcome`** (`schemas/source_manifest.schema.json`). Live queries log UTC timestamp and HTTP status (or `null` when no HTTP response is received).
- **Changing a number:** Search across `README.md`, directory READMEs, and `docs/readme-claim-audit.md`; `python3 docs/readme_claim_audit_checks.py` must exit 0.
- **Scope & review:** Make the smallest sufficient change, never weaken QC/tests/guards to pass, keep raw structures/archives/PDFs/weights out of Git, and register any new top-level directory in [`contracts/studies.json`](contracts/studies.json) and `README.md`. Follow [`docs/lanes-and-promotion.md`](docs/lanes-and-promotion.md).
