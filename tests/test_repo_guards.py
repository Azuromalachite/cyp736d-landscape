"""Fast unit tests for tools/check_repo.py pure checks and index integration.

Subprocess-heavy `--self-test` and throwaway-Git hook suites run directly once
in CI (`.github/workflows/offline-regression.yml`) so `unittest discover -s tests`
stays fast (<1 s) without duplicating subprocess churn.
"""

from __future__ import annotations

import importlib.util
import sys
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def _load_check_repo():
    spec = importlib.util.spec_from_file_location("check_repo", REPO / "tools" / "check_repo.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["check_repo"] = mod
    spec.loader.exec_module(mod)
    return mod


check_repo = _load_check_repo()


class RepoGuardsUnitTests(unittest.TestCase):
    def test_clean_fixture_passes_all_checks(self) -> None:
        blobs, modes = check_repo.clean_fixture_state()
        results = check_repo.run_checks_on_state(blobs, modes)
        self.assertEqual([(r.name, r.findings) for r in results if r.findings], [])

    def test_live_repo_index_passes(self) -> None:
        results = check_repo.run_all_checks(REPO)
        self.assertEqual([(r.name, r.findings) for r in results if r.findings], [])

    def test_io_open_filename_with_b_is_not_bypassed(self) -> None:
        blobs, modes = check_repo.clean_fixture_state()
        blobs["pkg/mod.py"] = b'import io\ndef f():\n    return io.open("table.tsv", "r").read()\n'
        res = {r.name: r for r in check_repo.run_checks_on_state(blobs, modes)}
        self.assertTrue(res["declared_encoding"].findings)

    def test_gzip_text_and_subprocess_require_encoding(self) -> None:
        blobs, modes = check_repo.clean_fixture_state()
        blobs["pkg/mod.py"] = (
            b'import gzip, subprocess\n'
            b'def f(p):\n'
            b'    gzip.open(p, "rt")\n'
            b'    subprocess.run(["echo"], text=True)\n'
        )
        res = {r.name: r for r in check_repo.run_checks_on_state(blobs, modes)}
        self.assertEqual(len(res["declared_encoding"].findings), 2)

    def test_non_executable_hook_and_bom_and_nested_structures_fail(self) -> None:
        blobs, modes = check_repo.clean_fixture_state()
        modes[".githooks/pre-commit"] = "100644"
        blobs["data/table.tsv"] = b"\xef\xbb\xbfa\tb\n1\t2\n"
        blobs["STR-R01/structures/x.txt"] = b"x\n"
        modes["STR-R01/structures/x.txt"] = "100644"
        res = {r.name: r for r in check_repo.run_checks_on_state(blobs, modes)}
        self.assertEqual(len(res["gitattributes_lf"].findings), 2)
        self.assertEqual(len(res["data_boundary_hygiene"].findings), 1)

    def test_markdown_4tick_fence_does_not_mask_broken_link(self) -> None:
        blobs, modes = check_repo.clean_fixture_state()
        blobs["docs/guide.md"] = b"````md\n```\ncode\n```\n````\n[broken](missing.md)\n"
        res = {r.name: r for r in check_repo.run_checks_on_state(blobs, modes)}
        self.assertEqual(len(res["markdown_links"].findings), 1)

    def test_study_registry_rejects_phantom_infra_and_import_mismatch(self) -> None:
        blobs, modes = check_repo.clean_fixture_state()
        blobs["data/run.py"] = b"from cyp_landscape.sequence import helper\n"
        modes["data/run.py"] = "100644"
        blobs["contracts/studies.json"] = (
            b'{"schema_version": 1, "infrastructure_dirs": [".githooks", "contracts", "docs", "pkg", "src", "ghost"], '
            b'"studies": [{"id": "DATA", "dir": "data", "phase_or_program": "Demo", "status": "completed", '
            b'"evidence_tiers": ["H"], "runtime": "stdlib", "entry_doc": "README.md", '
            b'"migration_status": "unmigrated", "shared_owners": []}]}\n'
        )
        res = {r.name: r for r in check_repo.run_checks_on_state(blobs, modes)}
        self.assertGreaterEqual(len(res["study_registry_contract"].findings), 3)


if __name__ == "__main__":
    unittest.main()
