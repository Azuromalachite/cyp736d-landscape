#!/usr/bin/env python3
"""Repository hygiene and structural integrity guard (stdlib-only).

Reads only what Git tracks (the Git index via `git ls-files -s -z` and
`git cat-file --batch`), so untracked scratch files can neither fail nor
satisfy a check, and Windows working-tree `core.autocrlf` conversions never
mask or fabricate CRLF blobs.

Usage:
    python3 -I -X utf8 tools/check_repo.py              # check this repository
    python3 -I -X utf8 tools/check_repo.py PATH         # check another checkout
    python3 -I -X utf8 tools/check_repo.py --self-test  # plant defects, require detection

Exit codes:
    0  all checks passed
    1  at least one finding
    2  usage or execution error
"""

from __future__ import annotations

import argparse
import ast
import csv
import io
import json
import os
import posixpath
import re
import subprocess
import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import unquote

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.10 fallback
    tomllib = None  # type: ignore[assignment]

REPO = Path(__file__).resolve().parents[1]

EOL_RULE = re.compile(r"^\*\s+text=auto\s+eol=lf\s*$", re.MULTILINE)
FENCE_OPEN_RE = re.compile(r"^[ ]{0,3}(`{3,}|~{3,})(.*)$")
INLINE_CODE_RE = re.compile(r"(`+)(?!`)(.+?)(?<!`)\1(?!`)")
MD_LINK_RE = re.compile(
    r"\[[^\]\n]*\]\(\s*(?:<([^>\n]+)>|([^\s)]+))(?:\s+(?:\"[^\"\n]*\"|'[^'\n]*'))?\s*\)"
)
SCHEME_RE = re.compile(r"^[A-Za-z][A-Za-z0-9+.\-]*:")
CONFLICT_START_RE = re.compile(r"^<{7}(?: |\r?$)")
CONFLICT_BASE_RE = re.compile(r"^\|{7}(?: |\r?$)")
CONFLICT_MID_RE = re.compile(r"^={7}[ \t]*\r?$")
CONFLICT_END_RE = re.compile(r"^>{7}(?: |\r?$)")

BINARY_EXTS = frozenset({
    ".png", ".jpg", ".jpeg", ".gif", ".webp", ".ico",
    ".pdf", ".gz", ".zip", ".tar", ".tgz", ".bz2", ".xz",
    ".h5", ".hdf5", ".pt", ".pth", ".ckpt", ".safetensors",
})

BANNED_EXTENSIONS = (
    ".cif", ".cif.gz", ".mmcif", ".mmcif.gz", ".pdb", ".pdb.gz",
    ".fsa_nt.gz", ".fna.gz", ".fastq", ".fastq.gz", ".bam", ".cram",
    ".zip", ".tar", ".tar.gz", ".tgz", ".tar.bz2", ".tar.xz", ".pdf",
    ".pt", ".pth", ".ckpt", ".safetensors", ".h5", ".hdf5",
    ".pyc", ".whl", ".pkl", ".npy", ".npz",
)
BANNED_ROOT_PREFIXES = ("results/",)
BANNED_ANY_DEPTH_DIRS = frozenset({"structures", "__pycache__"})
BANNED_BASENAMES = frozenset({
    "_batch_meta.json",
    "pdb_p450_hem_entries.json",
    "pdb_p450_metadata.json",
})
FILE_ARG_OPEN_RECEIVERS = frozenset({"io", "builtins", "codecs"})
ARCHIVE_OPEN_RECEIVERS = frozenset({"gzip", "bz2", "lzma"})
BINARY_ONLY_OPEN_RECEIVERS = frozenset({"tarfile", "zipfile", "urllib", "request"})
SUBPROCESS_CALLS = frozenset({"run", "Popen", "check_output", "check_call"})


@dataclass
class CheckResult:
    name: str
    scope: int = 0
    unit: str = "examined"
    findings: list[str] = field(default_factory=list)

    def fail(self, msg: str) -> None:
        self.findings.append(msg)


def _isolated_git_env() -> dict[str, str]:
    env = os.environ.copy()
    env["GIT_CONFIG_GLOBAL"] = os.devnull
    env["GIT_CONFIG_NOSYSTEM"] = "1"
    return env


def _git_run(
    root: Path,
    *args: str,
    input_bytes: bytes | None = None,
    isolated: bool = False,
) -> bytes:
    proc = subprocess.run(
        ["git", *args],
        cwd=root,
        input=input_bytes,
        env=_isolated_git_env() if isolated else None,
        capture_output=True,
        check=False,
    )
    if proc.returncode != 0:
        err = proc.stderr.decode("utf-8", errors="replace").strip()
        raise RuntimeError(f"git {' '.join(args)} failed (rc={proc.returncode}): {err}")
    return proc.stdout


def _is_binary_path(path: str) -> bool:
    return Path(path).suffix.lower() in BINARY_EXTS


def load_index_state(root: Path) -> tuple[dict[str, bytes], dict[str, str]]:
    """Return (text_or_empty_blobs, modes) from Git index, failing on unmerged stages.

    Skips submodules (`160000`) and symlinks (`120000`). Binary blobs are recorded
    in `modes` (and `blobs` as empty bytes) without loading large binary contents
    into memory twice.
    """
    stage_out = _git_run(root, "ls-files", "-s", "-z")
    entries: list[tuple[str, str, str]] = []
    modes: dict[str, str] = {}
    blobs: dict[str, bytes] = {}

    for rec in stage_out.split(b"\x00"):
        if not rec:
            continue
        meta, path_b = rec.split(b"\t", 1)
        parts = meta.decode("ascii").split()
        mode, sha, stage = parts[0], parts[1], parts[2]
        path = path_b.decode("utf-8")
        if stage != "0":
            raise RuntimeError(f"unmerged Git index entry (stage {stage}): {path}")
        if mode in ("160000", "120000"):
            continue  # submodule or symlink
        modes[path] = mode
        if _is_binary_path(path):
            blobs[path] = b""
        else:
            entries.append((path, mode, sha))

    if not entries:
        return blobs, modes

    batch_in = "".join(f"{sha}\n" for _, _, sha in entries).encode("ascii")
    raw = _git_run(root, "cat-file", "--batch", input_bytes=batch_in)

    pos = 0
    for path, _, sha in entries:
        nl = raw.find(b"\n", pos)
        if nl == -1:
            raise RuntimeError(f"truncated git cat-file header for {path} ({sha})")
        header = raw[pos:nl].decode("ascii")
        parts = header.split()
        if len(parts) < 3 or parts[1] != "blob":
            raise RuntimeError(f"unexpected git cat-file header for {path} ({sha}): {header!r}")
        size = int(parts[2])
        start = nl + 1
        end = start + size
        if end >= len(raw) or raw[end : end + 1] != b"\n":
            raise RuntimeError(f"truncated git cat-file payload for {path} ({sha})")
        blobs[path] = raw[start:end]
        pos = end + 1
    if pos != len(raw):
        raise RuntimeError(f"unexpected trailing bytes in git cat-file output ({len(raw) - pos} extra)")
    return blobs, modes


def check_gitattributes_and_lf(blobs: dict[str, bytes], modes: dict[str, str]) -> CheckResult:
    res = CheckResult("gitattributes_lf", unit="text blobs")
    ga = blobs.get(".gitattributes")
    if ga is None:
        res.fail("missing tracked .gitattributes")
    else:
        ga_text = ga.decode("utf-8", errors="replace")
        if not EOL_RULE.search(ga_text):
            res.fail(".gitattributes missing required `* text=auto eol=lf` rule")

    for path, mode in sorted(modes.items()):
        if path.startswith(".githooks/") and mode != "100755":
            res.fail(f"{path}: Git index mode is {mode}, expected 100755 (executable)")

    for path, data in sorted(blobs.items()):
        if _is_binary_path(path):
            continue
        res.scope += 1
        if data.startswith(b"\xef\xbb\xbf"):
            res.fail(f"{path}: UTF-8 BOM committed in Git index")
        if b"\r\n" in data:
            res.fail(f"{path}: CRLF line endings committed in Git index")
        elif b"\r" in data:
            res.fail(f"{path}: bare CR line endings committed in Git index")
    if res.scope == 0:
        res.fail("no tracked text blobs examined")
    return res


def _update_fence_state(line: str, fence: tuple[str, int] | None) -> tuple[tuple[str, int] | None, bool]:
    """Track CommonMark fenced code blocks by (char, length). Returns (new_fence, is_fence_line)."""
    if fence is None:
        m = FENCE_OPEN_RE.match(line)
        if m:
            marker, info = m.group(1), m.group(2)
            # Backtick info strings cannot contain backticks (avoids inline ```code``` false opens)
            if marker[0] == "`" and "`" in info:
                return None, False
            return (marker[0], len(marker)), True
        return None, False
    fchar, flen = fence
    stripped = line.lstrip(" ")
    leading_spaces = len(line) - len(stripped)
    if leading_spaces <= 3 and stripped.startswith(fchar * flen):
        rest = stripped.lstrip(fchar)
        if rest.strip() == "":
            return None, True
    return fence, False


def check_utf8_and_conflicts(blobs: dict[str, bytes]) -> CheckResult:
    res = CheckResult("utf8_and_conflicts", unit="text blobs")
    for path, data in sorted(blobs.items()):
        if _is_binary_path(path):
            continue
        res.scope += 1
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError as exc:
            res.fail(f"{path}: invalid UTF-8 ({exc})")
            continue
        for lineno, line in enumerate(text.splitlines(), 1):
            if (
                CONFLICT_START_RE.match(line)
                or CONFLICT_BASE_RE.match(line)
                or CONFLICT_MID_RE.match(line)
                or CONFLICT_END_RE.match(line)
            ):
                res.fail(f"{path}:{lineno}: leftover Git merge-conflict marker ({line[:16]!r})")
    if res.scope == 0:
        res.fail("no tracked text blobs examined")
    return res


def _extract_mode_arg(node: ast.Call, pos_idx: int) -> str | None:
    if len(node.args) > pos_idx and isinstance(node.args[pos_idx], ast.Constant) and isinstance(node.args[pos_idx].value, str):
        return node.args[pos_idx].value
    for kw in node.keywords:
        if kw.arg == "mode" and isinstance(kw.value, ast.Constant) and isinstance(kw.value.value, str):
            return kw.value.value
    return None


def _has_non_null_encoding(node: ast.Call, positional_idx: int | None = None) -> bool:
    for kw in node.keywords:
        if kw.arg == "encoding":
            return not (isinstance(kw.value, ast.Constant) and kw.value.value is None)
    if positional_idx is not None and len(node.args) > positional_idx:
        arg = node.args[positional_idx]
        if isinstance(arg, ast.Constant) and arg.value is None:
            return False
        return True
    return False


def _receiver_name(fn: ast.Attribute) -> str | None:
    recv = fn.value
    if isinstance(recv, ast.Name):
        return recv.id
    if isinstance(recv, ast.Attribute):
        return recv.attr
    return None


def check_declared_encoding(blobs: dict[str, bytes]) -> CheckResult:
    res = CheckResult("declared_encoding", unit="python files")
    for path, data in sorted(blobs.items()):
        if not path.lower().endswith(".py"):
            continue
        res.scope += 1
        try:
            src = data.decode("utf-8")
            tree = ast.parse(src, filename=path)
        except (UnicodeDecodeError, SyntaxError) as exc:
            res.fail(f"{path}: cannot parse Python AST ({exc})")
            continue
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            fn = node.func
            if isinstance(fn, ast.Name) and fn.id == "open":
                mode = _extract_mode_arg(node, pos_idx=1)
                if (mode is None or "b" not in mode) and not _has_non_null_encoding(node, positional_idx=3):
                    res.fail(f"{path}:{node.lineno}: text open() without explicit encoding=")
            elif isinstance(fn, ast.Attribute) and fn.attr == "read_text":
                if not _has_non_null_encoding(node, positional_idx=0):
                    res.fail(f"{path}:{node.lineno}: read_text() without explicit encoding=")
            elif isinstance(fn, ast.Attribute) and fn.attr == "write_text":
                if not _has_non_null_encoding(node, positional_idx=1):
                    res.fail(f"{path}:{node.lineno}: write_text() without explicit encoding=")
            elif isinstance(fn, ast.Attribute) and fn.attr == "open":
                rname = _receiver_name(fn)
                if rname in BINARY_ONLY_OPEN_RECEIVERS:
                    continue
                if rname in FILE_ARG_OPEN_RECEIVERS:
                    mode = _extract_mode_arg(node, pos_idx=1)
                    enc_idx = 2 if rname == "codecs" else 3
                    if (mode is None or "b" not in mode) and not _has_non_null_encoding(node, positional_idx=enc_idx):
                        res.fail(f"{path}:{node.lineno}: {rname}.open() without explicit encoding=")
                elif rname in ARCHIVE_OPEN_RECEIVERS:
                    # gzip/bz2/lzma default to binary; require encoding= whenever text mode ('t') is requested
                    mode = _extract_mode_arg(node, pos_idx=1)
                    if mode is not None and "t" in mode and not _has_non_null_encoding(node, positional_idx=3):
                        res.fail(f"{path}:{node.lineno}: {rname}.open(..., {mode!r}) without explicit encoding=")
                else:
                    # Path.open(mode='r', buffering=-1, encoding=None, ...)
                    mode = _extract_mode_arg(node, pos_idx=0)
                    if (mode is None or "b" not in mode) and not _has_non_null_encoding(node, positional_idx=2):
                        res.fail(f"{path}:{node.lineno}: .open() without explicit encoding=")
            elif isinstance(fn, ast.Attribute) and fn.attr in SUBPROCESS_CALLS:
                rname = _receiver_name(fn)
                if rname == "subprocess":
                    kws = {k.arg: k.value for k in node.keywords}
                    t_val = kws.get("text") or kws.get("universal_newlines")
                    if isinstance(t_val, ast.Constant) and t_val.value is True and not _has_non_null_encoding(node):
                        res.fail(f"{path}:{node.lineno}: subprocess.{fn.attr}(..., text=True) without explicit encoding=")
    if res.scope == 0:
        res.fail("no tracked Python files examined")
    return res


def check_markdown_links(blobs: dict[str, bytes]) -> CheckResult:
    res = CheckResult("markdown_links", unit="markdown files")
    tracked_files = set(blobs.keys())
    tracked_dirs: set[str] = {"", "."}
    for p in tracked_files:
        parts = p.split("/")
        for i in range(1, len(parts)):
            tracked_dirs.add("/".join(parts[:i]))

    for path, data in sorted(blobs.items()):
        if not path.lower().endswith(".md"):
            continue
        res.scope += 1
        text = data.decode("utf-8", errors="replace")
        fence: tuple[str, int] | None = None
        base_dir = posixpath.dirname(path)
        for lineno, line in enumerate(text.splitlines(), 1):
            fence, is_fence_line = _update_fence_state(line, fence)
            if is_fence_line or fence is not None:
                continue
            stripped = INLINE_CODE_RE.sub("", line)
            for m in MD_LINK_RE.finditer(stripped):
                target = m.group(1) if m.group(1) is not None else m.group(2)
                if target.startswith("#") or target.startswith("//") or SCHEME_RE.match(target):
                    continue
                path_part = unquote(target.split("#", 1)[0].split("?", 1)[0])
                if not path_part:
                    continue
                if path_part.startswith("/"):
                    resolved = posixpath.normpath(path_part.lstrip("/"))
                else:
                    resolved = posixpath.normpath(posixpath.join(base_dir, path_part))
                if resolved == ".." or resolved.startswith("../") or (
                    resolved not in tracked_files and resolved.rstrip("/") not in tracked_dirs
                ):
                    res.fail(f"{path}:{lineno}: broken relative link `{target}` -> `{resolved}`")
    if res.scope == 0:
        res.fail("no tracked Markdown files examined")
    return res


def check_data_boundary_hygiene(blobs: dict[str, bytes]) -> CheckResult:
    res = CheckResult("data_boundary_hygiene", unit="tracked paths")
    for path in sorted(blobs.keys()):
        res.scope += 1
        low = path.lower()
        parts = low.split("/")
        base = parts[-1]
        parent_dirs = set(parts[:-1])
        if any(low.startswith(pref) for pref in BANNED_ROOT_PREFIXES):
            res.fail(f"{path}: forbidden tracked root prefix (keep local/untracked)")
        elif parent_dirs & BANNED_ANY_DEPTH_DIRS:
            bad_dir = sorted(parent_dirs & BANNED_ANY_DEPTH_DIRS)[0]
            res.fail(f"{path}: forbidden tracked `{bad_dir}/` directory (matches .gitignore)")
        elif base in BANNED_BASENAMES:
            res.fail(f"{path}: forbidden tracked scratch/batch metadata file")
        elif any(low.endswith(ext) for ext in BANNED_EXTENSIONS):
            res.fail(f"{path}: forbidden tracked raw archive/structure/binary asset")
    if res.scope == 0:
        res.fail("no tracked paths examined")
    return res


def _reject_json_constant(token: str) -> None:
    raise ValueError(f"non-standard JSON constant not allowed: {token}")


def check_structured_files(blobs: dict[str, bytes]) -> CheckResult:
    """Validate tracked JSON (strict), TSV (unquoted rectangular rows), CSV (rectangular), and TOML/uv.lock."""
    res = CheckResult("structured_files", unit="JSON/TSV/CSV/TOML files")
    for path, data in sorted(blobs.items()):
        low = path.lower()
        if low.endswith(".json"):
            res.scope += 1
            try:
                json.loads(data.decode("utf-8"), parse_constant=_reject_json_constant)
            except Exception as exc:
                res.fail(f"{path}: invalid JSON ({exc})")
        elif low.endswith(".tsv"):
            res.scope += 1
            try:
                text = data.decode("utf-8")
            except UnicodeDecodeError as exc:
                res.fail(f"{path}: invalid UTF-8 TSV ({exc})")
                continue
            raw_lines = text.splitlines()
            header_idx = None
            ncol = 0
            for idx, ln in enumerate(raw_lines, 1):
                if ln == "":
                    continue
                if header_idx is None:
                    header_idx = idx
                    ncol = len(ln.split("\t"))
                    if ncol < 2:
                        res.fail(f"{path}:{idx}: TSV header has fewer than 2 columns ({ncol})")
                        break
                else:
                    got = len(ln.split("\t"))
                    if got != ncol:
                        res.fail(f"{path}:{idx}: TSV row has {got} columns, expected {ncol}")
                        break
            if header_idx is None:
                res.fail(f"{path}: empty TSV")
        elif low.endswith(".csv"):
            res.scope += 1
            try:
                text = data.decode("utf-8")
                rows = list(csv.reader(io.StringIO(text)))
            except Exception as exc:
                res.fail(f"{path}: invalid CSV ({exc})")
                continue
            nonempty = [(idx, r) for idx, r in enumerate(rows, 1) if r]
            if not nonempty:
                res.fail(f"{path}: empty CSV")
                continue
            ncol = len(nonempty[0][1])
            if ncol < 2:
                res.fail(f"{path}:{nonempty[0][0]}: CSV header has fewer than 2 columns ({ncol})")
                continue
            for idx, r in nonempty[1:]:
                if len(r) != ncol:
                    res.fail(f"{path}:{idx}: CSV row has {len(r)} columns, expected {ncol}")
                    break
        elif (low.endswith(".toml") or low == "uv.lock") and tomllib is not None:
            res.scope += 1
            try:
                tomllib.loads(data.decode("utf-8"))
            except Exception as exc:
                res.fail(f"{path}: invalid TOML ({exc})")
    if res.scope == 0:
        res.fail("no tracked structured files examined")
    return res


STUDIES_CONTRACT = "contracts/studies.json"
VALID_STUDY_STATUSES = frozenset({"completed", "partial", "proposed", "deferred"})
VALID_EVIDENCE_TIERS = frozenset({"E1", "E2", "E2_in_vivo", "E2_partner", "M2", "H", "H_function"})
VALID_RUNTIMES = frozenset({"stdlib", "uv_pep723", "mixed", "data_only"})
VALID_MIGRATION_STATUSES = frozenset({"unmigrated", "partial", "migrated"})
STUDY_ALLOWED_KEYS = frozenset({
    "id", "dir", "phase_or_program", "status", "evidence_tiers",
    "runtime", "entry_doc", "migration_status", "shared_owners",
})


def _extract_cyp_landscape_imports(src: str, filename: str) -> set[str]:
    """Return `src/cyp_landscape/<mod>.py` paths imported via AST from `cyp_landscape`."""
    found: set[str] = set()
    try:
        tree = ast.parse(src, filename=filename)
    except SyntaxError:
        return found
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module:
            if node.module.startswith("cyp_landscape."):
                mod = node.module.split(".")[1]
                found.add(f"src/cyp_landscape/{mod}.py")
            elif node.module == "cyp_landscape":
                for alias in node.names:
                    found.add(f"src/cyp_landscape/{alias.name}.py")
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.startswith("cyp_landscape."):
                    mod = alias.name.split(".")[1]
                    found.add(f"src/cyp_landscape/{mod}.py")
    return found


def check_study_registry_contract(blobs: dict[str, bytes]) -> CheckResult:
    """Validate contracts/studies.json against tracked dirs, PEP 723 headers, and AST imports."""
    res = CheckResult("study_registry_contract", unit="registry entries")
    raw = blobs.get(STUDIES_CONTRACT)
    if raw is None:
        res.fail(f"missing tracked {STUDIES_CONTRACT}")
        return res
    try:
        doc = json.loads(raw.decode("utf-8"), parse_constant=_reject_json_constant)
    except Exception as exc:
        res.fail(f"{STUDIES_CONTRACT}: invalid JSON ({exc})")
        return res

    sv = doc.get("schema_version") if isinstance(doc, dict) else None
    if not isinstance(doc, dict) or type(sv) is not int or sv != 1:
        res.fail(f"{STUDIES_CONTRACT}: schema_version must be integer 1")
        return res
    infra = doc.get("infrastructure_dirs")
    studies = doc.get("studies")
    if not isinstance(infra, list) or not isinstance(studies, list) or not studies:
        res.fail(f"{STUDIES_CONTRACT}: infrastructure_dirs and non-empty studies lists required")
        return res

    banned_roots = {p.rstrip("/") for p in BANNED_ROOT_PREFIXES}
    forbidden_top = banned_roots | BANNED_ANY_DEPTH_DIRS
    tracked_top_dirs = {p.split("/", 1)[0] for p in blobs if "/" in p} - banned_roots

    infra_set: set[str] = set()
    for idx, d in enumerate(infra):
        if not isinstance(d, str) or not d or "/" in d or d in (".", ".."):
            res.fail(f"{STUDIES_CONTRACT}: infrastructure_dirs[{idx}] invalid single-segment name {d!r}")
            continue
        if d in infra_set:
            res.fail(f"{STUDIES_CONTRACT}: duplicate infrastructure_dir {d!r}")
            continue
        if d.lower() in forbidden_top:
            res.fail(f"{STUDIES_CONTRACT}: forbidden directory {d!r} cannot be listed in infrastructure_dirs")
            continue
        infra_set.add(d)
    for d in sorted(infra_set - tracked_top_dirs):
        res.fail(f"{STUDIES_CONTRACT}: phantom infrastructure_dir `{d}` has no tracked files")

    seen_ids: set[str] = set()
    study_dirs: set[str] = set()

    for idx, entry in enumerate(studies):
        res.scope += 1
        if not isinstance(entry, dict):
            res.fail(f"{STUDIES_CONTRACT}: studies[{idx}] must be object")
            continue
        extra_keys = set(entry.keys()) - STUDY_ALLOWED_KEYS
        if extra_keys:
            res.fail(f"{STUDIES_CONTRACT}: studies[{idx}] unexpected keys {sorted(extra_keys)}")
        sid = entry.get("id")
        sdir = entry.get("dir")
        if not isinstance(sid, str) or not sid:
            res.fail(f"{STUDIES_CONTRACT}: studies[{idx}] missing id")
            sid = f"studies[{idx}]"
        elif sid in seen_ids:
            res.fail(f"{STUDIES_CONTRACT}: duplicate study id {sid!r}")
        else:
            seen_ids.add(sid)

        valid_sdir = isinstance(sdir, str) and bool(sdir) and "/" not in sdir and sdir not in (".", "..")
        if not valid_sdir:
            res.fail(f"{STUDIES_CONTRACT}: {sid} invalid single-segment dir {sdir!r}")
        elif sdir in study_dirs or sdir in infra_set or sdir.lower() in forbidden_top:
            res.fail(f"{STUDIES_CONTRACT}: {sid} duplicate/overlapping/forbidden dir {sdir!r}")
        else:
            study_dirs.add(sdir)

        prog = entry.get("phase_or_program")
        if not isinstance(prog, str) or not prog.strip():
            res.fail(f"{STUDIES_CONTRACT}: {sid} missing phase_or_program")
        st = entry.get("status")
        if not isinstance(st, str) or st not in VALID_STUDY_STATUSES:
            res.fail(f"{STUDIES_CONTRACT}: {sid} invalid status {st!r}")
        tiers = entry.get("evidence_tiers")
        if (
            not isinstance(tiers, list)
            or not tiers
            or any(not isinstance(t, str) or t not in VALID_EVIDENCE_TIERS for t in tiers)
            or len(set(tiers)) != len(tiers)
        ):
            res.fail(f"{STUDIES_CONTRACT}: {sid} invalid or duplicate evidence_tiers {tiers!r}")
        rt = entry.get("runtime")
        if not isinstance(rt, str) or rt not in VALID_RUNTIMES:
            res.fail(f"{STUDIES_CONTRACT}: {sid} invalid runtime {rt!r}")
        ms = entry.get("migration_status")
        if not isinstance(ms, str) or ms not in VALID_MIGRATION_STATUSES:
            res.fail(f"{STUDIES_CONTRACT}: {sid} invalid migration_status {ms!r}")

        entry_doc = entry.get("entry_doc")
        if not isinstance(entry_doc, str) or entry_doc not in blobs:
            res.fail(f"{STUDIES_CONTRACT}: {sid} entry_doc not tracked: {entry_doc!r}")
        elif valid_sdir and not entry_doc.startswith(f"{sdir}/"):
            res.fail(f"{STUDIES_CONTRACT}: {sid} entry_doc {entry_doc!r} must live inside `{sdir}/`")

        owners = entry.get("shared_owners")
        declared_owners: set[str] = set()
        if not isinstance(owners, list) or any(not isinstance(o, str) for o in owners):
            res.fail(f"{STUDIES_CONTRACT}: {sid} shared_owners must be list of strings")
        else:
            for o in owners:
                if o in declared_owners:
                    res.fail(f"{STUDIES_CONTRACT}: {sid} duplicate shared_owner {o!r}")
                elif not (o.startswith("src/cyp_landscape/") and o.endswith(".py") and o in blobs):
                    res.fail(f"{STUDIES_CONTRACT}: {sid} shared_owner must be tracked under src/cyp_landscape/*.py: {o!r}")
                else:
                    declared_owners.add(o)
            if ms == "unmigrated" and declared_owners:
                res.fail(f"{STUDIES_CONTRACT}: {sid} migration_status is unmigrated but shared_owners is non-empty")
            if ms in ("partial", "migrated") and not declared_owners:
                res.fail(f"{STUDIES_CONTRACT}: {sid} migration_status is {ms!r} but shared_owners is empty")

        # Cross-check runtime and shared_owners against tracked `<sdir>/**/*.py` blobs
        if valid_sdir and sdir in tracked_top_dirs:
            study_pys = {p: d for p, d in blobs.items() if p.startswith(f"{sdir}/") and p.lower().endswith(".py")}
            pep_count = 0
            actual_imports: set[str] = set()
            for p, d in study_pys.items():
                txt = d.decode("utf-8", errors="replace")
                if "# /// script" in txt:
                    pep_count += 1
                actual_imports |= {imp for imp in _extract_cyp_landscape_imports(txt, p) if imp in blobs}
            if rt == "data_only" and study_pys:
                res.fail(f"{STUDIES_CONTRACT}: {sid} declared data_only but tracks {len(study_pys)} .py file(s)")
            elif rt in ("stdlib", "uv_pep723", "mixed") and not study_pys:
                res.fail(f"{STUDIES_CONTRACT}: {sid} declared runtime={rt!r} but tracks 0 .py files")
            elif rt == "stdlib" and pep_count > 0:
                res.fail(f"{STUDIES_CONTRACT}: {sid} declared stdlib but has {pep_count} PEP 723 script(s)")
            elif rt == "uv_pep723" and pep_count == 0:
                res.fail(f"{STUDIES_CONTRACT}: {sid} declared uv_pep723 but has 0 PEP 723 scripts")
            if isinstance(owners, list) and actual_imports != declared_owners:
                res.fail(
                    f"{STUDIES_CONTRACT}: {sid} shared_owners {sorted(declared_owners)} != AST imports {sorted(actual_imports)}"
                )

    registered_dirs = infra_set | study_dirs
    for d in sorted(tracked_top_dirs - registered_dirs):
        res.fail(f"{STUDIES_CONTRACT}: unregistered top-level tracked directory `{d}`")
    for d in sorted(study_dirs - tracked_top_dirs):
        res.fail(f"{STUDIES_CONTRACT}: registered study directory `{d}` has no tracked files")
    return res


def run_checks_on_state(blobs: dict[str, bytes], modes: dict[str, str]) -> list[CheckResult]:
    return [
        check_gitattributes_and_lf(blobs, modes),
        check_utf8_and_conflicts(blobs),
        check_declared_encoding(blobs),
        check_markdown_links(blobs),
        check_data_boundary_hygiene(blobs),
        check_structured_files(blobs),
        check_study_registry_contract(blobs),
    ]


def run_all_checks(root: Path) -> list[CheckResult]:
    blobs, modes = load_index_state(root)
    return run_checks_on_state(blobs, modes)


def clean_fixture_state() -> tuple[dict[str, bytes], dict[str, str]]:
    blobs: dict[str, bytes] = {
        ".gitattributes": b"* text=auto eol=lf\n",
        ".githooks/pre-commit": b"#!/bin/sh\nexit 0\n",
        "README.md": b"# Demo\n\nSee [doc](docs/guide.md) and [root](.).\n",
        "docs/guide.md": b"# Guide\n\n````md\n```python\nprint('ok')\n```\n````\nSee [back](../README.md).\n",
        "pkg/mod.py": (
            b'import gzip, io, subprocess\n'
            b'from pathlib import Path\n\n'
            b'def f(p: Path) -> str:\n'
            b'    _ = p.open("rb").read()\n'
            b'    _ = io.open(p, "rb").read()\n'
            b'    _ = gzip.open(p, "rt", encoding="utf-8").read()\n'
            b'    _ = subprocess.run(["echo"], text=True, encoding="utf-8")\n'
            b'    return p.read_text("utf-8")\n'
        ),
        "data/meta.json": b'{"ok": true}\n',
        "data/table.tsv": b"a\tb\n1\t2\n",
        "data/table.csv": b"a,b\n1,2\n",
        "pyproject.toml": b'[project]\nname = "demo"\nversion = "0.1.0"\n',
        "src/cyp_landscape/sequence.py": b"def helper():\n    return 1\n",
        "contracts/studies.json": (
            b'{"schema_version": 1, "infrastructure_dirs": [".githooks", "contracts", "docs", "pkg", "src"], '
            b'"studies": [{"id": "DATA", "dir": "data", "phase_or_program": "Demo", "status": "completed", '
            b'"evidence_tiers": ["H"], "runtime": "data_only", "entry_doc": "data/meta.json", '
            b'"migration_status": "unmigrated", "shared_owners": []}]}\n'
        ),
    }
    modes = {p: ("100755" if p.startswith(".githooks/") else "100644") for p in blobs}
    return blobs, modes


def run_self_test() -> int:
    """Verify clean baseline + all planted defects (in-memory + real Git index integration)."""
    base_blobs, base_modes = clean_fixture_state()
    base_bad = [r for r in run_checks_on_state(base_blobs, base_modes) if r.findings]
    if base_bad:
        print(f"SELF-TEST FAIL: clean baseline failed: {[(r.name, r.findings) for r in base_bad]}", file=sys.stderr)
        return 1

    # In-memory planted defects: assert exact target check fails AND all other checks stay clean
    cases: list[tuple[str, str, dict[str, bytes], dict[str, str]]] = [
        ("crlf_blob", "gitattributes_lf", {"docs/guide.md": b"line1\r\nline2\r\n"}, {}),
        ("utf8_bom", "gitattributes_lf", {"data/table.tsv": b"\xef\xbb\xbfa\tb\n1\t2\n"}, {}),
        ("missing_gitattributes_rule", "gitattributes_lf", {".gitattributes": b"*.png binary\n"}, {}),
        ("hook_not_executable", "gitattributes_lf", {}, {".githooks/pre-commit": "100644"}),
        ("conflict_marker", "utf8_and_conflicts", {"docs/guide.md": b"<<<<<<< HEAD\na\n=======\nb\n>>>>>>> feat\n"}, {}),
        ("diff3_base_marker", "utf8_and_conflicts", {"docs/guide.md": b"||||||| base\nold\n"}, {}),
        ("invalid_utf8", "utf8_and_conflicts", {"docs/guide.md": b"bad \xff\xfe bytes\n"}, {}),
        ("missing_open_encoding", "declared_encoding", {"pkg/mod.py": b'def f(p):\n    return open(p).read()\n'}, {}),
        ("io_open_b_filename_bypass", "declared_encoding", {"pkg/mod.py": b'import io\ndef f():\n    return io.open("table.tsv", "r").read()\n'}, {}),
        ("gzip_text_missing_encoding", "declared_encoding", {"pkg/mod.py": b'import gzip\ndef f(p):\n    return gzip.open(p, "rt").read()\n'}, {}),
        ("subprocess_text_missing_enc", "declared_encoding", {"pkg/mod.py": b'import subprocess\ndef f():\n    return subprocess.run(["x"], text=True)\n'}, {}),
        ("null_encoding", "declared_encoding", {"pkg/mod.py": b'def f(p):\n    return p.read_text(encoding=None)\n'}, {}),
        ("broken_md_link", "markdown_links", {"README.md": b"See [missing](docs/nope.md).\n"}, {}),
        ("broken_link_after_4tick_fence", "markdown_links", {"docs/guide.md": b"````md\n```\ncode\n```\n````\n[missing](nope.md)\n"}, {}),
        ("banned_cif", "data_boundary_hygiene", {"model.cif": b"data_demo\n"}, {"model.cif": "100644"}),
        ("banned_nested_structures", "data_boundary_hygiene", {"data/structures/x.txt": b"x\n"}, {"data/structures/x.txt": "100644"}),
        ("banned_results_prefix", "data_boundary_hygiene", {"results/out.tsv": b"a\tb\n1\t2\n"}, {"results/out.tsv": "100644"}),
        ("malformed_json_nan", "structured_files", {"data/meta.json": b'{"v": NaN}\n'}, {}),
        ("ragged_tsv", "structured_files", {"data/table.tsv": b"a\tb\n1\t2\t3\n"}, {}),
        ("ragged_csv", "structured_files", {"data/table.csv": b"a,b\n1,2,3\n"}, {}),
        ("unregistered_top_dir", "study_registry_contract", {"mystery/note.txt": b"hi\n"}, {"mystery/note.txt": "100644"}),
        (
            "bad_study_status",
            "study_registry_contract",
            {
                "contracts/studies.json": (
                    b'{"schema_version": 1, "infrastructure_dirs": [".githooks", "contracts", "docs", "pkg", "src"], '
                    b'"studies": [{"id": "DATA", "dir": "data", "phase_or_program": "Demo", "status": "pending", '
                    b'"evidence_tiers": ["H"], "runtime": "data_only", "entry_doc": "data/meta.json", '
                    b'"migration_status": "unmigrated", "shared_owners": []}]}\n'
                )
            },
            {},
        ),
        (
            "results_in_infra_dirs",
            "study_registry_contract",
            {
                "contracts/studies.json": (
                    b'{"schema_version": 1, "infrastructure_dirs": [".githooks", "contracts", "docs", "pkg", "src", "results"], '
                    b'"studies": [{"id": "DATA", "dir": "data", "phase_or_program": "Demo", "status": "completed", '
                    b'"evidence_tiers": ["H"], "runtime": "data_only", "entry_doc": "data/meta.json", '
                    b'"migration_status": "unmigrated", "shared_owners": []}]}\n'
                )
            },
            {},
        ),
        (
            "phantom_infra_dir",
            "study_registry_contract",
            {
                "contracts/studies.json": (
                    b'{"schema_version": 1, "infrastructure_dirs": [".githooks", "contracts", "docs", "pkg", "src", "ghost"], '
                    b'"studies": [{"id": "DATA", "dir": "data", "phase_or_program": "Demo", "status": "completed", '
                    b'"evidence_tiers": ["H"], "runtime": "data_only", "entry_doc": "data/meta.json", '
                    b'"migration_status": "unmigrated", "shared_owners": []}]}\n'
                )
            },
            {},
        ),
        (
            "entry_doc_outside_study_dir",
            "study_registry_contract",
            {
                "contracts/studies.json": (
                    b'{"schema_version": 1, "infrastructure_dirs": [".githooks", "contracts", "docs", "pkg", "src"], '
                    b'"studies": [{"id": "DATA", "dir": "data", "phase_or_program": "Demo", "status": "completed", '
                    b'"evidence_tiers": ["H"], "runtime": "data_only", "entry_doc": "README.md", '
                    b'"migration_status": "unmigrated", "shared_owners": []}]}\n'
                )
            },
            {},
        ),
        (
            "data_only_with_py_script",
            "study_registry_contract",
            {"data/run.py": b"x = 1\n"},
            {"data/run.py": "100644"},
        ),
        (
            "shared_owners_import_mismatch",
            "study_registry_contract",
            {
                "data/run.py": b"from cyp_landscape.sequence import helper\n",
                "contracts/studies.json": (
                    b'{"schema_version": 1, "infrastructure_dirs": [".githooks", "contracts", "docs", "pkg", "src"], '
                    b'"studies": [{"id": "DATA", "dir": "data", "phase_or_program": "Demo", "status": "completed", '
                    b'"evidence_tiers": ["H"], "runtime": "stdlib", "entry_doc": "data/meta.json", '
                    b'"migration_status": "unmigrated", "shared_owners": []}]}\n'
                ),
            },
            {"data/run.py": "100644"},
        ),
    ]

    for case_name, expected_check, blob_muts, mode_muts in cases:
        b = dict(base_blobs)
        m = dict(base_modes)
        b.update(blob_muts)
        m.update(mode_muts)
        results = {r.name: r for r in run_checks_on_state(b, m)}
        if not results[expected_check].findings:
            print(f"SELF-TEST FAIL: planted defect {case_name!r} NOT caught by {expected_check!r}", file=sys.stderr)
            return 1
        unexpected = [k for k, r in results.items() if k != expected_check and r.findings]
        if unexpected:
            print(f"SELF-TEST FAIL: {case_name!r} unexpectedly triggered {unexpected}", file=sys.stderr)
            return 1
        print(f"SELF-TEST OK    {case_name:32s} -> caught by {expected_check}")

    # Real Git index integration test: inject raw CRLF blob via hash-object + update-index
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        _git_run(tmp, "init", "-q", isolated=True)
        _git_run(tmp, "config", "core.autocrlf", "false", isolated=True)
        for rel, content in base_blobs.items():
            dest = tmp / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(content)
        _git_run(tmp, "add", ".", isolated=True)
        _git_run(tmp, "update-index", "--chmod=+x", ".githooks/pre-commit", isolated=True)
        clean_res = [r for r in run_all_checks(tmp) if r.findings]
        if clean_res:
            print(f"SELF-TEST FAIL: Git index baseline failed: {[(r.name, r.findings) for r in clean_res]}", file=sys.stderr)
            return 1
        sha = _git_run(tmp, "hash-object", "-w", "--stdin", input_bytes=b"a\r\nb\r\n", isolated=True).decode("ascii").strip()
        _git_run(tmp, "update-index", "--cacheinfo", f"100644,{sha},docs/guide.md", isolated=True)
        idx_res = {r.name: r for r in run_all_checks(tmp)}
        if not idx_res["gitattributes_lf"].findings:
            print("SELF-TEST FAIL: real Git index CRLF blob NOT caught", file=sys.stderr)
            return 1
        print(f"SELF-TEST OK    {'git_index_raw_crlf_integration':32s} -> caught by gitattributes_lf")

    print(f"SELF-TEST PASSED ({len(cases) + 1}/{len(cases) + 1} planted defects caught)")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Check tracked Git index hygiene and structural integrity.")
    ap.add_argument("path", nargs="?", type=Path, default=REPO, help="Repository checkout to inspect (default: repo root)")
    ap.add_argument("--self-test", action="store_true", help="Plant defects and verify exact detection")
    args = ap.parse_args(argv)

    if args.self_test:
        try:
            return run_self_test()
        except Exception as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 2

    try:
        results = run_all_checks(args.path.resolve())
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    print("Scope: Git index (unstaged working-tree edits are not examined)")
    failed = False
    for r in results:
        status = "FAIL" if r.findings else "OK  "
        print(f"{status}  {r.name:24s} ({r.scope} {r.unit})")
        for f in r.findings[:20]:
            print(f"      - {f}")
        if len(r.findings) > 20:
            print(f"      - ... (+{len(r.findings) - 20} more)")
        if r.findings:
            failed = True
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
