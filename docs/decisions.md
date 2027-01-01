# Architecture & Scientific Audit Decisions (`docs/decisions.md`)

Append-only record of durable repository conventions, known model artefacts, and historical defects caught during multi-persona (EGM) audits so they are not reintroduced. Operational rules live in [`AGENTS.md`](../AGENTS.md); the modularization queue lives in [`proposals/MOD-modularization-roadmap.md`](../proposals/MOD-modularization-roadmap.md).

---

## ADR-01 — Vocabulary crosswalk and immutable historical study directories

Five vocabularies coexist across historical commits and prose:
- **Phases:** `I`, `II`, `III`, `IV`, `V-A`, `V-B`
- **Packages:** `A`, `B`, `I–III`, `VII`, `VIII`, `X`, `XIII`, `XVI`
- **Workstreams:** `B2`, `C`, `D` (all inside `LANDSCAPE/`)
- **Round codes:** `STR-R01..R03`, `MIN-R01..R02`, `SEED-R01..R02`, `PROFILE-R01`, `ACT-R01/R02`, `ORTH-R01..R03`, `ORTH-3WAY`, `CYP71F-R01..R06`, `RICE-R02..R04`, `FU04`
- **Roadmap bundles:** `NEXT-A` … `NEXT-J` (10 bundles, 60 tasks in `proposals/`)

**Decision:** Do not bulk-rename the 18 existing top-level study directories while `docs/readme_claim_audit_checks.py` and published links reference them. Instead, maintain one machine-checked directory registry in [`contracts/studies.json`](../contracts/studies.json) (enforced by [`tools/check_repo.py`](../tools/check_repo.py)) alongside [`proposals/NEXT-existing-work-crosswalk.tsv`](../proposals/NEXT-existing-work-crosswalk.tsv), centralize reusable code in `src/cyp_landscape/`, and preserve legacy entry points until differential parity passes (`MOD-R13`).

## ADR-02 — Known model artefacts (never present as catalytic findings)

1. **Boltz-2.1 `Fe–Sγ` elongation:** Across all 11 distinct Boltz-2.1 models in `NEXT-E` (7 models) and `COFOLD` (8 models, 4 shared), `Fe–Sγ` sits at `3.006–3.059 Å` (`0.66–0.72 Å` above the PDB median `2.342 Å`, `0.79–0.84 Å` above the AF3 median `2.218 Å`, with Fe displaced `+0.217` to `+0.269 Å` distally) — consistent with lacking an explicit `Fe–Sγ` covalent restraint. `STR-R03-FU04/06` and `RICE-R03` stay `partial`. See the offline root-cause audit and prospective falsification protocol in [`docs/heme_rca.md`](heme_rca.md) ([`tools/heme_rca.py`](../tools/heme_rca.py); causal attribution on `HOLD`). **Never initialize MD from these coordinates.**
2. **Boltz-2.1 ternary runs are `n = 1`:** Every substrate-distance comparison from them is a single sample; multi-seed verification remains open.
3. **AF3 vs. AlphaFold DB `3Di` sensitivity is ligand-confounded:** For the two sequences modeled both ways in `NEXT-E` (`GeCYP93C2`, `MtCYP93C20`), heme-bound AF3 and heme-free AFDB differ in `3Di` state at 2 and 4 of 16 distal positions (`12.5–25.0%`). Treat as a ligand-confounded sensitivity observation, not a calibrated universal noise floor.
4. **AF3 template provenance:** All 11 AF3 Server jobs retrieved `5YLW`/`6VBY`/`6B82` and zero retrieved `8E83` (`STR-R03/template_manifest.tsv`). This excludes direct `8E83` template retrieval, not canonical-template or training exposure.

## ADR-03 — Historical defects caught and guarded against recurrence

1. **Regex false positive on a deleted helix (Phase IV → Phase V-B):** `NEXT-E` initially reported `A0A0N7KM29` (`OsF5HL`) as the sole rice `SRS5`/`SRS6` `L–V–T` triad. `PHASE-V`'s `pyfamsa` MSA audit (`PHASE-V/rice-lvt-audit.tsv`, `PHASE-V/rice-audit.md`) showed a **37-aa internal deletion removing the canonical K-helix `EXXR` and all of `SRS5`**; the regex matched upstream J-helix `ELKR`. RefSeq `XP_015642625.2` (`LOW QUALITY PROTEIN`, carrying `1` internal `X` at the end of the restored 37-aa segment) restores `EVLR` → `L–R–T`. Corrected count: **0/204 true triads** (enforces Invariant 2).
2. **Structure passing visual inspection but failing ligand density:** `8X3E` entered a docking shortlist and was removed only after live wwPDB validation (`RSCC = 0.485`, `RSR = 0.234`, 3 clashes; `7CB9` failed at `RSCC = 0.574`) (enforces Invariant 7).
3. **Stale derived files surviving a fix:** Commit `5004635` removed stale pre-PR#6 TSVs left behind after regeneration in a different directory. Enforces single-owner registers and SHA-256 crosswalks (Invariant 3).
4. **Broken relative Markdown link (`PHASE-V/rice-audit.md`):** Originally linked nonexistent `../NEXT-I-III/chemotaxonomy_atlas.tsv`; fixed to `../NEXT-I-III/rice_genistein.tsv` and guarded across all tracked `.md` files by `tools/check_repo.py`.
5. **Windows encoding / CRLF hygiene:** Seven legacy JSON/CSV blobs in `COFOLD/` and `STR-R03/` held CRLF, and three `subprocess` calls in `docs/readme_claim_audit_checks.py` and `tests/test_readme_claim_audit_checks.py` omitted `encoding="utf-8"`. Fixed and permanently guarded by `.gitattributes`, `tools/check_repo.py`, and native-locale Windows CI.

## ADR-04 — Existing follow-up candidates (not automatic authorization)

- Give `STR-R01`, `STR-R02`, `MIN-R01`, `MIN-R02`, `SEED-R01`, `SEED-R02`, `ACT`, and `ACT-BENCH` concise `README.md` indexes.
- Qualify heme-aware modeling before any multi-seed Boltz-2.1 follow-up; an explicit restraint is an unvalidated proposal.
- Run the pending `IQ-TREE2` ML placement for rice `CYP84A` (`PHASE-V`) and *Iris* TSA candidates (`GENOME-R05`) on `WS2`.
- Complete `MOD MS2–MS3` shared adapters in `src/cyp_landscape/` before scaling taxonomy-guided nucleotide discovery (`GENOME-R03`).
