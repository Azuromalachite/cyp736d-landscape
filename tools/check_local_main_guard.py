#!/usr/bin/env python3
"""Verify that .githooks/pre-commit and .githooks/pre-push exist, are executable, and refuse main.

Executes both hooks in isolated throwaway Git repositories both directly (covering
near-miss branches, remote-ref matching, detached HEAD, multi-ref pushes, and
no-trailing-newline stdin) AND end-to-end through real `git commit` and `git push`
via `core.hooksPath` against a local bare remote. Verifies exact exit code `1`
and refusal stderr markers so shell crashes cannot masquerade as refusals.

`--self-test` plants 8 defects (including non-executable mode) into temporary
hook copies and requires each to be caught.
`--check-config` verifies effective `core.hooksPath` points to `.githooks`.

Exit codes: 0 pass, 1 hook or config failure, 2 refusal / execution error.
"""

from __future__ import annotations

import argparse
import os
import posixpath
import shutil
import stat
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
HOOKS = ("pre-commit", "pre-push")
ZERO = "0" * 40
SHA = "1" * 40
REFUSE, ALLOW = "refuse", "allow"


class Refusal(Exception):
    """Raised when the guard cannot execute hooks and refuses a vacuous pass."""


def _isolated_git_env() -> dict[str, str]:
    env = os.environ.copy()
    env["GIT_CONFIG_GLOBAL"] = os.devnull
    env["GIT_CONFIG_NOSYSTEM"] = "1"
    return env


def _is_wsl_stub(path: str) -> bool:
    if os.name != "nt":
        return False
    norm = os.path.normcase(os.path.abspath(path))
    return norm.endswith(os.path.normcase(os.path.join("system32", "bash.exe")))


def find_bash() -> str:
    """Locate a POSIX shell matching what Git uses to execute hooks.

    On Windows, derive Git for Windows' bash from `git --exec-path` first and
    explicitly reject the `System32\\bash.exe` WSL stub.
    """
    candidates: list[str] = []
    if os.name == "nt":
        ep = subprocess.run(
            ["git", "--exec-path"],
            capture_output=True,
            text=True,
            encoding="utf-8",
            check=False,
        )
        if ep.returncode == 0 and ep.stdout.strip():
            exec_path = Path(ep.stdout.strip()).resolve()
            for parent in [exec_path, *exec_path.parents]:
                candidates.append(str(parent / "bin" / "bash.exe"))
                candidates.append(str(parent / "usr" / "bin" / "bash.exe"))
        for env_key in ("ProgramFiles", "ProgramW6432", "ProgramFiles(x86)"):
            base = os.environ.get(env_key)
            if base:
                candidates.extend([
                    os.path.join(base, "Git", "bin", "bash.exe"),
                    os.path.join(base, "Git", "usr", "bin", "bash.exe"),
                ])
    for name in ("bash", "sh"):
        found = shutil.which(name)
        if found:
            candidates.append(found)
    for cand in candidates:
        if os.path.isfile(cand) and not _is_wsl_stub(cand):
            return cand
    raise Refusal("no usable POSIX bash/sh found to execute .githooks scripts")


def _git(cwd: Path, *args: str, check: bool = True) -> subprocess.CompletedProcess[str]:
    proc = subprocess.run(
        ["git", *args],
        cwd=cwd,
        env=_isolated_git_env(),
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=False,
    )
    if check and proc.returncode != 0:
        raise RuntimeError(f"git {' '.join(args)} failed (rc={proc.returncode}): {proc.stderr.strip()}")
    return proc


def _run_hook(bash: str, hook_path: Path, cwd: Path, args: list[str], stdin_text: str = "") -> tuple[int, str]:
    proc = subprocess.run(
        [bash, str(hook_path), *args],
        cwd=cwd,
        env=_isolated_git_env(),
        input=stdin_text,
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=False,
    )
    return proc.returncode, proc.stderr


def check_index_hook_modes(repo_root: Path) -> list[str]:
    """Verify `.githooks/pre-commit` and `.githooks/pre-push` are tracked with mode 100755."""
    proc = subprocess.run(
        ["git", "ls-files", "-s", "--", ".githooks/pre-commit", ".githooks/pre-push"],
        cwd=repo_root,
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=False,
    )
    if proc.returncode != 0:
        return [f"git ls-files failed checking .githooks modes: {proc.stderr.strip()}"]
    found: dict[str, str] = {}
    for line in proc.stdout.splitlines():
        if "\t" not in line:
            continue
        meta, path = line.split("\t", 1)
        found[path] = meta.split()[0]
    findings: list[str] = []
    for name in HOOKS:
        rel = f".githooks/{name}"
        mode = found.get(rel)
        if mode is None:
            findings.append(f"{rel}: not tracked in Git index")
        elif mode != "100755":
            findings.append(f"{rel}: tracked Git mode is {mode}, expected 100755 (run git update-index --chmod=+x {rel})")
    return findings


def exercise_hooks(hooks_dir: Path, bash: str, *, check_posix_exec: bool = True) -> list[str]:
    """Run direct + real end-to-end Git commit/push matrices against hooks in `hooks_dir`."""
    findings: list[str] = []
    for name in HOOKS:
        p = hooks_dir / name
        if not p.is_file():
            findings.append(f"missing hook: {p}")
            continue
        raw = p.read_bytes()
        if not raw.startswith(b"#!/bin/sh"):
            findings.append(f"{name}: missing #!/bin/sh shebang")
        if b"\r\n" in raw:
            findings.append(f"{name}: contains CRLF line endings")
        if check_posix_exec and os.name != "nt" and not os.access(p, os.X_OK):
            findings.append(f"{name}: file is not executable (missing +x)")
    if findings:
        return findings

    pre_commit = hooks_dir / "pre-commit"
    pre_push = hooks_dir / "pre-push"

    with tempfile.TemporaryDirectory() as td:
        base = Path(td)
        tmp = base / "work"
        bare = base / "remote.git"
        tmp.mkdir()
        bare.mkdir()

        _git(bare, "init", "-q", "--bare")
        _git(tmp, "init", "-q", "-b", "main")
        _git(tmp, "config", "user.email", "hooktest@example.invalid")
        _git(tmp, "config", "user.name", "hooktest")
        _git(tmp, "remote", "add", "origin", str(bare))
        (tmp / "f.txt").write_text("hi\n", encoding="utf-8")
        _git(tmp, "add", "f.txt")
        _git(tmp, "commit", "-q", "--no-verify", "--no-gpg-sign", "-m", "init")

        # 1. End-to-end real Git dispatch via core.hooksPath (commit + push)
        (tmp / "f.txt").write_text("direct main edit\n", encoding="utf-8")
        _git(tmp, "add", "f.txt")
        e2e_commit_main = _git(tmp, "-c", f"core.hooksPath={hooks_dir}", "commit", "--no-gpg-sign", "-m", "blocked", check=False)
        if e2e_commit_main.returncode != 1 or "pre-commit: refusing" not in e2e_commit_main.stderr:
            findings.append(
                f"e2e git commit on main: expected rc=1 + refusal stderr, got rc={e2e_commit_main.returncode} ({e2e_commit_main.stderr.strip()[:120]})"
            )
        e2e_push_main = _git(tmp, "-c", f"core.hooksPath={hooks_dir}", "push", "origin", "main", check=False)
        if e2e_push_main.returncode != 1 or "pre-push: refusing" not in e2e_push_main.stderr:
            findings.append(
                f"e2e git push to main: expected rc=1 + refusal stderr, got rc={e2e_push_main.returncode} ({e2e_push_main.stderr.strip()[:120]})"
            )
        _git(tmp, "checkout", "-q", "-b", "feat/e2e")
        e2e_commit_feat = _git(tmp, "-c", f"core.hooksPath={hooks_dir}", "commit", "-q", "--no-gpg-sign", "-m", "allowed", check=False)
        if e2e_commit_feat.returncode != 0:
            findings.append(f"e2e git commit on feat/e2e failed (rc={e2e_commit_feat.returncode}): {e2e_commit_feat.stderr.strip()}")
        e2e_push_feat = _git(tmp, "-c", f"core.hooksPath={hooks_dir}", "push", "-q", "origin", "feat/e2e", check=False)
        if e2e_push_feat.returncode != 0:
            findings.append(f"e2e git push on feat/e2e failed (rc={e2e_push_feat.returncode}): {e2e_push_feat.stderr.strip()}")

        # 2. Exhaustive direct pre-commit matrix
        commit_cases = [
            ("main", REFUSE),
            ("master", REFUSE),
            ("feat/main-guard", ALLOW),
            ("fix/master-plan", ALLOW),
            ("HEAD~0", ALLOW),
        ]
        for target, expect in commit_cases:
            if target == "HEAD~0":
                _git(tmp, "checkout", "-q", "--detach", "HEAD")
            else:
                _git(tmp, "checkout", "-q", "-B", target)
            rc, stderr = _run_hook(bash, pre_commit, tmp, [])
            if expect == REFUSE:
                if rc != 1 or "pre-commit: refusing" not in stderr:
                    findings.append(f"pre-commit on {target!r}: expected rc=1 + refusal stderr, got rc={rc}")
            else:
                if rc != 0:
                    findings.append(f"pre-commit on {target!r}: expected rc=0, got rc={rc}")

        # 3. Exhaustive direct pre-push matrix (including no-trailing-newline EOF)
        push_cases = [
            ("push_main", f"refs/heads/main {SHA} refs/heads/main {SHA}\n", REFUSE),
            ("push_main_no_eol", f"refs/heads/main {SHA} refs/heads/main {SHA}", REFUSE),
            ("push_master", f"refs/heads/master {SHA} refs/heads/master {SHA}\n", REFUSE),
            ("push_feat_to_main", f"refs/heads/feat/x {SHA} refs/heads/main {SHA}\n", REFUSE),
            ("delete_main", f"(delete) {ZERO} refs/heads/main {SHA}\n", REFUSE),
            ("multi_ref_with_main", f"refs/heads/feat/x {SHA} refs/heads/feat/x {ZERO}\nrefs/heads/feat/x {SHA} refs/heads/main {SHA}\n", REFUSE),
            ("push_feature", f"refs/heads/feat/main-guard {SHA} refs/heads/feat/main-guard {ZERO}\n", ALLOW),
            ("push_tag_main", f"refs/tags/main {SHA} refs/tags/main {ZERO}\n", ALLOW),
        ]
        for label, stdin_lines, expect in push_cases:
            rc, stderr = _run_hook(bash, pre_push, tmp, ["origin", "https://example.invalid/repo.git"], stdin_lines)
            if expect == REFUSE:
                if rc != 1 or "pre-push: refusing" not in stderr:
                    findings.append(f"pre-push case {label}: expected rc=1 + refusal stderr, got rc={rc}")
            else:
                if rc != 0:
                    findings.append(f"pre-push case {label}: expected rc=0, got rc={rc}")

    return findings


def check_local_config(repo_root: Path) -> list[str]:
    proc = subprocess.run(
        ["git", "config", "--get", "core.hooksPath"],
        cwd=repo_root,
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=False,
    )
    val = proc.stdout.strip()
    norm = posixpath.normpath(val.replace("\\", "/")) if val else ""
    if proc.returncode != 0 or norm != ".githooks":
        return [
            f"effective core.hooksPath is {val!r}, expected '.githooks' "
            "(wire locally with: git config core.hooksPath .githooks)"
        ]
    return []


def run_self_test(hooks_dir: Path, bash: str) -> int:
    """Plant 8 defects in temporary hook copies and verify every defect is caught."""
    defects: list[tuple[str, str, str, str]] = [
        ("missing_pre_commit", "pre-commit", "__DELETE__", ""),
        ("missing_pre_push", "pre-push", "__DELETE__", ""),
        ("crlf_pre_commit", "pre-commit", "__CRLF__", ""),
        ("crash_rc2_not_refusal", "pre-commit", "__CRASH__", ""),
        ("pre_commit_allows_main", "pre-commit", "main | master)", "never_matches)"),
        ("pre_commit_blocks_detached", "pre-commit", 'if [ -z "$branch" ]; then\n    exit 0', 'if [ -z "$branch" ]; then\n    exit 1'),
        ("pre_push_allows_main", "pre-push", "refs/heads/main | refs/heads/master)", "refs/heads/never)"),
        ("pre_push_blocks_feature", "pre-push", "refs/heads/main | refs/heads/master)", "refs/heads/*)"),
    ]
    if os.name != "nt":
        defects.append(("non_executable_pre_commit", "pre-commit", "__CHMOD_NOEXEC__", ""))

    for label, hook_name, target, repl in defects:
        with tempfile.TemporaryDirectory() as td:
            tmp_hooks = Path(td)
            for name in HOOKS:
                dst = tmp_hooks / name
                shutil.copyfile(hooks_dir / name, dst)
                dst.chmod(dst.stat().st_mode | stat.S_IXUSR)
            p = tmp_hooks / hook_name
            if target == "__DELETE__":
                p.unlink()
            elif target == "__CRLF__":
                p.write_bytes(p.read_bytes().replace(b"\n", b"\r\n"))
            elif target == "__CRASH__":
                p.write_text("#!/bin/sh\nexit 2\n", encoding="utf-8", newline="\n")
            elif target == "__CHMOD_NOEXEC__":
                p.chmod(0o644)
            else:
                txt = p.read_text(encoding="utf-8")
                if target not in txt:
                    print(f"SELF-TEST ERROR: pattern not found in {hook_name} for {label}", file=sys.stderr)
                    return 2
                p.write_text(txt.replace(target, repl, 1), encoding="utf-8", newline="\n")
            findings = exercise_hooks(tmp_hooks, bash)
            if not findings:
                print(f"SELF-TEST FAIL: planted defect {label!r} was NOT detected", file=sys.stderr)
                return 1
            print(f"SELF-TEST OK    {label:28s} -> {findings[0]}")
    print(f"SELF-TEST PASSED ({len(defects)}/{len(defects)} planted hook defects caught)")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Verify .githooks protected-branch guards.")
    ap.add_argument("--repo", type=Path, default=REPO, help="Repository root (default: this repo)")
    ap.add_argument("--check-config", action="store_true", help="Also verify effective core.hooksPath == .githooks")
    ap.add_argument("--self-test", action="store_true", help="Plant hook defects and verify each is caught")
    args = ap.parse_args(argv)

    repo = args.repo.resolve()
    hooks_dir = repo / ".githooks"
    try:
        bash = find_bash()
        if args.self_test:
            return run_self_test(hooks_dir, bash)
        findings = check_index_hook_modes(repo)
        findings.extend(exercise_hooks(hooks_dir, bash))
        if args.check_config:
            findings.extend(check_local_config(repo))
    except (Refusal, RuntimeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    if findings:
        for f in findings:
            print(f"FAIL  {f}", file=sys.stderr)
        return 1
    print(f"OK    .githooks/pre-commit and .githooks/pre-push verified (mode=100755, shell={bash})")
    if args.check_config:
        print("OK    effective core.hooksPath == .githooks")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
