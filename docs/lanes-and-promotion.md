# Lanes and promotion

| Lane | Location / branch | Merge policy |
|---|---|---|
| Scratch | Outside Git checkout (or ignored `/results/`) | Never |
| Sprint | `sprint/<topic>-<date>` | Never |
| Promotion | `promote/<topic>` fresh from `main` | Independent review and applicable offline tests |
| Maintenance | `feat/*`, `fix/*`, `docs/*`, `chore/*` | Reviewed PR for nontrivial changes |

## Working rules

- **Sprints** allow rapid exploration without relaxing data hygiene or scientific scope. Outputs remain exploratory and are never merged directly into `main`.
- **Promotion** re-implements or packages only surviving, verified methods on a fresh branch from `main`, disclosing any prior exploration and stating evidence tiers (`E1` / `E2` / `M2` / `H`) and non-claims explicitly.
- **Direct commits/pushes to `main`** are blocked locally by opt-in [`.githooks/`](../.githooks/pre-commit) (`git config core.hooksPath .githooks`) and verified in CI by [`tools/check_local_main_guard.py`](../tools/check_local_main_guard.py).
- **Independent review** covers the actual diff and head SHA before merging nontrivial changes. Work from committed artifacts, re-derive claims independently where feasible, and distinguish author checks from independent reproduction.
- **Guards must be able to fail:** every check in [`tools/`](../tools/README.md) ships with `--self-test` or planted-defect mutation coverage ([`tools/mutants.tsv`](../tools/mutants.tsv)). No review or verification is claimed merely because a PR exists.
