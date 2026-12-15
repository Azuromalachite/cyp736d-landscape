# Repository Guards (`tools/`)

Self-testing, standard-library-only repository checks verified in [`.github/workflows/offline-regression.yml`](../.github/workflows/offline-regression.yml) and [`tests/test_repo_guards.py`](../tests/test_repo_guards.py). Every `check_*.py` script supports `--self-test`, planting defects in isolated fixtures and requiring exact detection.

| Guard | What it enforces |
|---|---|
| [`check_repo.py`](check_repo.py) | Reads only tracked Git index blobs (`git cat-file --batch`, failing on unmerged stages and skipping symlinks/submodules) and checks `.gitattributes` + LF line endings + UTF-8 BOM + `.githooks/*` executable mode (`100755`), valid UTF-8 & zero merge-conflict markers (including `diff3`), explicit `encoding=` on Python text/archive-text/`subprocess` I/O, relative Markdown link resolution (with CommonMark fence tracking), data-boundary hygiene (root `results/`, any-depth `structures/`, banned raw archives/structures/weights/PDFs), and strict JSON / rectangular TSV & CSV / TOML validity. |
| [`check_local_main_guard.py`](check_local_main_guard.py) | Verifies tracked `100755` hook modes and exercises [`.githooks/pre-commit`](../.githooks/pre-commit) and [`.githooks/pre-push`](../.githooks/pre-push) both directly and end-to-end via real `git -c core.hooksPath=... commit` and `push` in isolated throwaway repositories (`--check-config` verifies effective `core.hooksPath == .githooks`). |

## Opt-in local hook activation

Git does not automatically enable `.githooks/` on `git clone`. Activate per clone:

```bash
git config core.hooksPath .githooks
python3 -I -X utf8 tools/check_local_main_guard.py --check-config
```
