#!/usr/bin/env python3
"""Planted-defect mutation gate for core library and claim-audit logic (MOD-R20).

Copies `src/`, `docs/`, and `tests/` into an isolated temporary directory so the
working tree is never modified. Executes tests inside `python -S` (no host
`site-packages` or editable `.pth` installs) with ambient `PYTHON*` env vars
stripped and verifies `cyp_landscape.__file__` resolves inside the sandbox.

A mutant counts as `KILLED` ONLY when unittest runs >= 1 test, exits with
`rc == 1`, reports assertion `failures=` (`FAIL:`), and has ZERO `errors=`
(rejecting `ImportError`, `_FailedTest`, `NameError`, `KeyError`, and other
crash-kills).

Usage:
    python3 -I -X utf8 tools/check_mutants.py              # run full mutant table
    python3 -I -X utf8 tools/check_mutants.py --self-test  # prove meta-checks work

Exit codes:
    0  baseline passed and every mutant was cleanly killed by assertions
    1  baseline failed or at least one mutant survived / crashed / malformed
    2  usage or execution error
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEFAULT_MUTANTS = REPO / "tools" / "mutants.tsv"
ALLOWED_TARGET_DIRS = ("src", "docs")
COPY_DIRS = ("src", "docs", "tests")

RAN_RE = re.compile(r"^Ran (\d+) tests? in ", re.MULTILINE)
FAILED_RE = re.compile(r"^FAILED \(([^)]+)\)\s*$", re.MULTILINE)

# Isolated runner executed under `python -S` so host site-packages / editable
# installs cannot shadow the mutated sandbox `src/` tree.
_SANDBOX_RUNNER = r"""
import pathlib, sys, unittest

sandbox = pathlib.Path(sys.argv[1]).resolve()
test_rel = sys.argv[2]
src_dir = (sandbox / "src").resolve()
sys.path.insert(0, str(src_dir))

import cyp_landscape
pkg_file = pathlib.Path(cyp_landscape.__file__).resolve()
if not pkg_file.is_relative_to(src_dir):
    raise SystemExit(f"SANDBOX_LEAK: cyp_landscape imported from {pkg_file}, expected under {src_dir}")

res = unittest.main(module=None, argv=["unittest", test_rel], exit=False)
raise SystemExit(0 if res.result.wasSuccessful() else 1)
"""


def load_mutants(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rows = list(reader)
    required = {"name", "file", "test_file", "original", "mutant"}
    if not rows:
        raise ValueError(f"empty mutants table: {path}")
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise ValueError(f"mutants table missing columns {sorted(missing)}: {path}")
    seen: set[str] = set()
    for idx, row in enumerate(rows, 2):
        if None in row or any(v is None for v in row.values()):
            raise ValueError(f"{path}:{idx}: ragged TSV row")
        name = row["name"].strip()
        if not name or name in seen:
            raise ValueError(f"{path}:{idx}: empty or duplicate mutant name: {name!r}")
        if not row["file"].strip() or not row["test_file"].strip():
            raise ValueError(f"{path}:{idx}: empty file or test_file")
        if not row["original"] or not row["mutant"]:
            raise ValueError(f"{path}:{idx}: empty original or mutant snippet")
        if row["original"] == row["mutant"]:
            raise ValueError(f"{path}:{idx}: mutant identical to original")
        seen.add(name)
    return rows


def _prepare_sandbox(repo_root: Path, tmp_dir: Path) -> Path:
    sandbox = (tmp_dir / "repo").resolve()
    sandbox.mkdir(parents=True, exist_ok=True)
    for d in COPY_DIRS:
        src_d = repo_root / d
        if src_d.is_dir():
            shutil.copytree(
                src_d,
                sandbox / d,
                ignore=shutil.ignore_patterns("__pycache__", "*.pyc"),
            )
    return sandbox


def _validate_contained_py(sandbox: Path, rel: str, allowed_dirs: tuple[str, ...]) -> tuple[Path | None, str | None]:
    norm = rel.replace("\\", "/")
    p = Path(norm)
    if p.is_absolute() or ".." in p.parts:
        return None, f"disallowed path traversal or absolute path: {rel!r}"
    resolved = (sandbox / p).resolve()
    if resolved.suffix != ".py":
        return None, f"target must be a .py file: {rel!r}"
    if not any(resolved.is_relative_to((sandbox / d).resolve()) for d in allowed_dirs):
        return None, f"path {rel!r} escapes allowed roots {allowed_dirs}"
    if not resolved.is_file():
        return None, f"file not found in sandbox: {rel!r}"
    return resolved, None


def _clean_child_env() -> dict[str, str]:
    env = {k: v for k, v in os.environ.items() if not k.upper().startswith("PYTHON")}
    env["PYTHONIOENCODING"] = "utf-8"
    return env


def _run_unittest(sandbox: Path, test_rel: str) -> tuple[int, str]:
    proc = subprocess.run(
        [sys.executable, "-S", "-X", "utf8", "-c", _SANDBOX_RUNNER, str(sandbox), test_rel],
        cwd=sandbox,
        env=_clean_child_env(),
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=False,
    )
    combined = (proc.stdout + "\n" + proc.stderr).strip()
    return proc.returncode, combined


def _is_assertion_kill(rc: int, out: str) -> tuple[bool, str]:
    """Return (killed_cleanly, reason). Rejects crashes, loader errors, and 0-test runs."""
    if "SANDBOX_LEAK:" in out:
        return False, "sandbox leaked to host package"
    if "unittest.loader._FailedTest" in out or "Failed to import test module" in out:
        return False, "unittest loader import crash (not an assertion kill)"
    m_ran = RAN_RE.search(out)
    if not m_ran or int(m_ran.group(1)) < 1:
        return False, "zero tests ran"
    m_fail = FAILED_RE.search(out)
    if rc != 1 or not m_fail:
        return False, f"unexpected rc={rc} or missing FAILED summary"
    summary = m_fail.group(1)
    if "errors=" in summary:
        return False, f"crash/error kill ({summary}); require assertion failures only"
    if "failures=" not in summary or "FAIL:" not in out:
        return False, f"no assertion FAIL recorded ({summary})"
    return True, summary


def run_table(rows: list[dict[str, str]], repo_root: Path, *, verbose: bool = True) -> tuple[int, list[str]]:
    """Run clean baselines then all mutants. Returns (exit_code, messages)."""
    messages: list[str] = []
    test_files = sorted({r["test_file"].replace("\\", "/") for r in rows})

    # 1. Clean baseline check (including path containment)
    with tempfile.TemporaryDirectory() as td:
        sandbox = _prepare_sandbox(repo_root, Path(td))
        for tf in test_files:
            _, err = _validate_contained_py(sandbox, tf, ("tests",))
            if err:
                messages.append(f"FAIL  invalid test_file {tf!r}: {err}")
                return 1, messages
            rc, out = _run_unittest(sandbox, tf)
            m_ran = RAN_RE.search(out)
            if rc != 0 or not m_ran or int(m_ran.group(1)) < 1:
                tail = out.splitlines()[-1] if out else ""
                messages.append(f"FAIL  baseline {tf} failed (rc={rc}): {tail}")
                return 1, messages
            if verbose:
                messages.append(f"OK    baseline {tf} ({m_ran.group(1)} tests)")

    # 2. Mutants
    killed = 0
    failed = False
    for row in rows:
        name = row["name"]
        rel_file = row["file"].replace("\\", "/")
        test_rel = row["test_file"].replace("\\", "/")
        original = row["original"]
        mutant = row["mutant"]

        with tempfile.TemporaryDirectory() as td:
            sandbox = _prepare_sandbox(repo_root, Path(td))
            target_path, err = _validate_contained_py(sandbox, rel_file, ALLOWED_TARGET_DIRS)
            if err or target_path is None:
                messages.append(f"FAIL  {name}: {err}")
                failed = True
                continue
            _, t_err = _validate_contained_py(sandbox, test_rel, ("tests",))
            if t_err:
                messages.append(f"FAIL  {name}: {t_err}")
                failed = True
                continue

            src = target_path.read_text(encoding="utf-8")
            count = src.count(original)
            if count != 1:
                messages.append(f"FAIL  {name}: original snippet matched {count} times in {rel_file} (expected 1)")
                failed = True
                continue
            mutated = src.replace(original, mutant, 1)
            try:
                compile(mutated, rel_file, "exec")
            except SyntaxError as exc:
                messages.append(f"FAIL  {name}: mutant introduces SyntaxError ({exc})")
                failed = True
                continue
            target_path.write_text(mutated, encoding="utf-8", newline="\n")
            rc, out = _run_unittest(sandbox, test_rel)
            ok, reason = _is_assertion_kill(rc, out)
            if ok:
                killed += 1
                if verbose:
                    messages.append(f"KILLED {name:32s} ({reason}; {rel_file} -> {test_rel})")
            else:
                messages.append(f"REJECTED/SURVIVED {name:24s} ({reason}; {rel_file} -> {test_rel})")
                failed = True

    messages.append(f"SUMMARY: {killed}/{len(rows)} mutants killed by assertions")
    return (1 if failed else 0), messages


def run_self_test(repo_root: Path) -> int:
    """Prove surviving, missing, syntax-broken, crash-kill, import-crash, and traversal mutants fail."""
    cases: list[tuple[str, dict[str, str], str]] = [
        (
            "surviving_noop_mutant",
            {
                "name": "noop",
                "file": "src/cyp_landscape/registry.py",
                "test_file": "tests/test_sequence.py",
                "original": "    return list(seen.values()), aliases",
                "mutant": "    return list(seen.values()), aliases  # noop",
            },
            "REJECTED/SURVIVED",
        ),
        (
            "missing_original_snippet",
            {
                "name": "missing",
                "file": "src/cyp_landscape/registry.py",
                "test_file": "tests/test_sequence.py",
                "original": "THIS_SNIPPET_DOES_NOT_EXIST_12345",
                "mutant": "pass",
            },
            "matched 0 times",
        ),
        (
            "syntax_error_mutant",
            {
                "name": "syntax",
                "file": "src/cyp_landscape/registry.py",
                "test_file": "tests/test_sequence.py",
                "original": "    return list(seen.values()), aliases",
                "mutant": "    return (((",
            },
            "SyntaxError",
        ),
        (
            "runtime_nameerror_crash_kill",
            {
                "name": "nameerror_crash",
                "file": "src/cyp_landscape/registry.py",
                "test_file": "tests/test_sequence.py",
                "original": "    return list(seen.values()), aliases",
                "mutant": "    return UNDEFINED_NAME_CRASH, aliases",
            },
            "crash/error kill",
        ),
        (
            "module_import_crash_kill",
            {
                "name": "import_crash",
                "file": "src/cyp_landscape/registry.py",
                "test_file": "tests/test_sequence.py",
                "original": "from .sequence import sequence_sha256",
                "mutant": "import nonexistent_module_xyz_12345",
            },
            "loader import crash",
        ),
        (
            "path_traversal_escape",
            {
                "name": "traversal",
                "file": "src/../../outside.py",
                "test_file": "tests/test_sequence.py",
                "original": "a",
                "mutant": "b",
            },
            "path traversal",
        ),
    ]
    for label, row, expect_substr in cases:
        rc, msgs = run_table([row], repo_root, verbose=False)
        joined = " | ".join(msgs)
        if rc != 1 or expect_substr not in joined:
            print(f"SELF-TEST FAIL: {label} expected rc=1 & {expect_substr!r}, got rc={rc}, msgs={msgs}", file=sys.stderr)
            return 1
        print(f"SELF-TEST OK    {label:30s} -> caught ({expect_substr})")

    print(f"SELF-TEST PASSED ({len(cases)}/{len(cases)} meta-mutation checks caught)")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Run planted-defect mutation gate (tools/mutants.tsv).")
    ap.add_argument("--mutants", type=Path, default=DEFAULT_MUTANTS, help="Path to mutants TSV")
    ap.add_argument("--repo", type=Path, default=REPO, help="Repository root")
    ap.add_argument("--self-test", action="store_true", help="Prove surviving/crash/invalid mutants are caught")
    args = ap.parse_args(argv)

    repo = args.repo.resolve()
    if args.self_test:
        try:
            return run_self_test(repo)
        except Exception as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 2

    try:
        rows = load_mutants(args.mutants.resolve())
        rc, msgs = run_table(rows, repo, verbose=True)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    for m in msgs:
        print(m)
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
