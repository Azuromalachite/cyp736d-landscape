# Repository Guards (`tools/`)

Self-testing, standard-library-only repository checks verified in [`.github/workflows/offline-regression.yml`](../.github/workflows/offline-regression.yml) and [`tests/test_repo_guards.py`](../tests/test_repo_guards.py). Every `check_*.py` script supports `--self-test`, planting defects in isolated fixtures and requiring exact detection.

| Guard | What it enforces |
|---|---|
| [`check_repo.py`](check_repo.py) | Reads only tracked Git index blobs (`git cat-file --batch`, failing on unmerged stages and skipping symlinks/submodules) and checks `.gitattributes` + LF line endings + UTF-8 BOM + `.githooks/*` executable mode (`100755`), valid UTF-8 & zero merge-conflict markers (including `diff3`), explicit `encoding=` on Python text/archive-text/`subprocess` I/O, relative Markdown link resolution (CommonMark fence tracking), data-boundary hygiene (root `results/`, any-depth `structures/`, banned raw archives/structures/weights/PDFs), strict JSON / rectangular TSV & CSV / TOML validity, and canonical study directory registration in [`contracts/studies.json`](../contracts/studies.json). |
| [`check_local_main_guard.py`](check_local_main_guard.py) | Verifies tracked `100755` hook modes and exercises [`.githooks/pre-commit`](../.githooks/pre-commit) and [`.githooks/pre-push`](../.githooks/pre-push) both directly and end-to-end via real `git -c core.hooksPath=... commit` and `push` in isolated throwaway repositories (`--check-config` verifies effective `core.hooksPath == .githooks`). |
| [`check_mutants.py`](check_mutants.py) | Runs clean baselines then kills every single-line planted defect listed in [`mutants.tsv`](mutants.tsv) across `src/cyp_landscape/` and `docs/readme_claim_audit_checks.py` in isolated temporary copies (`--self-test` proves surviving/malformed mutants fail loudly). |
| [`heme_rca.py`](heme_rca.py) | Stdlib-only offline root-cause audit for Boltz-2.1 `Fe–Sγ` elongation ([`docs/heme_rca.md`](../docs/heme_rca.md), [`docs/heme_rca.json`](../docs/heme_rca.json), [`tests/test_heme_rca.py`](../tests/test_heme_rca.py)). Supports `--self-test` (planted AST/mmCIF/receipt/JSON defects), `--out-json` pure UTF-8 LF replay, optional `--boltz-root` pinned AST extraction, and optional external `--archives` / `--receipts` verification. |

## Opt-in local hook activation

Git does not automatically enable `.githooks/` on `git clone`. Activate per clone:

```bash
git config core.hooksPath .githooks
python3 -I -X utf8 tools/check_local_main_guard.py --check-config
```
