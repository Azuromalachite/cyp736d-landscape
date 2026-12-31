"""Provenance hashing, deterministic LF JSON I/O, and exact label rarefaction (stdlib-only).

All file writes emit UTF-8 with LF line endings regardless of host OS locale.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
from collections import Counter
from pathlib import Path
from typing import Any, Sequence

_SHA256_RE = re.compile(r"^[0-9a-fA-F]{64}$")


def sha256_bytes(data: bytes) -> str:
    """Return the lowercase hexadecimal SHA-256 digest of *data*."""
    if not isinstance(data, (bytes, bytearray, memoryview)):
        raise TypeError(f"sha256_bytes expects bytes-like input, got {type(data).__name__}")
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    """Stream *path* in binary mode and return its lowercase SHA-256 hex digest."""
    target = Path(path)
    if not target.is_file():
        raise ValueError(f"cannot hash missing file: {target}")
    h = hashlib.sha256()
    with target.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def write_json_lf(path: Path, payload: object) -> str:
    """Write *payload* as deterministic UTF-8 LF JSON and return its SHA-256 digest.

    Uses ``sort_keys=True, indent=2, ensure_ascii=False, allow_nan=False`` with a
    single trailing LF byte, written in binary mode to bypass host newline translation.
    """
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, sort_keys=True, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    raw = text.encode("utf-8")
    target.write_bytes(raw)
    return sha256_bytes(raw)


def verify_file_digests(root: Path, digests: dict[str, str]) -> None:
    """Verify every relative path in *digests* under *root*; raise ``ValueError`` on any error."""
    base = Path(root)
    if not isinstance(digests, dict):
        raise ValueError("digests must be a dict mapping relative paths to SHA-256 hex strings")
    for rel_path, expected in sorted(digests.items()):
        if not isinstance(rel_path, str) or not rel_path:
            raise ValueError(f"invalid relative path key: {rel_path!r}")
        if not isinstance(expected, str) or not _SHA256_RE.match(expected):
            raise ValueError(f"invalid SHA-256 digest for {rel_path}: {expected!r}")
        target = base / rel_path
        if not target.is_file():
            raise ValueError(f"missing file for digest verification: {rel_path}")
        actual = sha256_file(target)
        if actual != expected.lower():
            raise ValueError(
                f"SHA-256 mismatch for {rel_path}: expected {expected.lower()}, got {actual}"
            )


def _validate_int(value: Any, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"{name} must be an integer (bool rejected), got {value!r}")
    return value


def exact_rarefaction(counts: Sequence[int], n: int) -> tuple[float, float]:
    """Return ``(expected_distinct, variance)`` under uniform sampling without replacement.

    Parameters
    ----------
    counts:
        Positive integer category sizes ``[N_1, ..., N_S]`` with ``N = sum(counts)``.
        Booleans, non-integers, and counts ``<= 0`` raise ``ValueError``.
    n:
        Sample draw size with ``0 <= n <= sum(counts)``. Booleans and out-of-range
        values raise ``ValueError``.

    Notes
    -----
    Uses exact binomial counts via :func:`math.comb` and :func:`math.fsum` for the
    Heck-van Belle-Simberloff hypergeometric expectation and variance:

    - ``q_i = C(N - N_i, n) / C(N, n)`` (0 if ``N - N_i < n``)
    - ``E[S_n] = S - sum_i q_i``
    - ``Var(S_n) = sum_i q_i(1 - q_i) + 2 sum_{i < j} (q_ij - q_i q_j)``
      where ``q_ij = C(N - N_i - N_j, n) / C(N, n)``.
    """
    draw = _validate_int(n, "n")
    validated: list[int] = []
    for idx, c in enumerate(counts):
        val = _validate_int(c, f"counts[{idx}]")
        if val <= 0:
            raise ValueError(f"counts[{idx}] must be > 0, got {val}")
        validated.append(val)

    total = sum(validated)
    if draw < 0 or draw > total:
        raise ValueError(f"n must satisfy 0 <= n <= sum(counts) ({total}), got {draw}")

    n_categories = len(validated)
    if draw == 0 or n_categories == 0:
        return 0.0, 0.0
    if draw == total:
        return float(n_categories), 0.0

    denom = math.comb(total, draw)
    freq = Counter(validated)

    def _absent_prob(removed: int) -> float:
        rem = total - removed
        if rem < draw:
            return 0.0
        return math.comb(rem, draw) / denom

    q_by_count = {c: _absent_prob(c) for c in freq}
    expected = n_categories - math.fsum(m * q_by_count[c] for c, m in freq.items())

    var_terms: list[float] = []
    unique_counts = sorted(freq.items())
    for i, (c1, m1) in enumerate(unique_counts):
        q1 = q_by_count[c1]
        var_terms.append(m1 * q1 * (1.0 - q1))
        if m1 > 1:
            q11 = _absent_prob(2 * c1)
            var_terms.append(m1 * (m1 - 1) * (q11 - q1 * q1))
        for c2, m2 in unique_counts[i + 1 :]:
            q2 = q_by_count[c2]
            q12 = _absent_prob(c1 + c2)
            var_terms.append(2 * m1 * m2 * (q12 - q1 * q2))

    variance = math.fsum(var_terms)
    if variance < 0.0 and variance > -1e-12:
        variance = 0.0
    return expected, variance


def label_diversity(
    labels: Sequence[str],
    draw_sizes: Sequence[int] = (25, 50, 100, 150, 200),
) -> dict[str, Any] | None:
    """Compute concentration, effective diversity, top-6 breakdown, and exact rarefaction.

    Returns ``None`` if *labels* is empty. Ties in ``largest_six`` are broken
    deterministically in ascending alphabetical order of label; ``tied_at_sixth``
    lists all labels sharing the 6th-place count whenever a tie spans the 6th/7th
    boundary (empty list otherwise).
    """
    if not labels:
        return None
    for idx, lbl in enumerate(labels):
        if not isinstance(lbl, str) or not lbl:
            raise ValueError(f"labels[{idx}] must be a non-empty string, got {lbl!r}")

    n = len(labels)
    counts_by_label = Counter(labels)
    distinct = len(counts_by_label)
    count_values = list(counts_by_label.values())

    hhi = math.fsum((c / n) ** 2 for c in count_values)
    inverse_simpson = 1.0 / hhi

    ranked = sorted(counts_by_label.items(), key=lambda kv: (-kv[1], kv[0]))
    top6 = ranked[:6]
    largest_six = [
        {"label": lbl, "count": cnt, "share": cnt / n}
        for lbl, cnt in top6
    ]
    top6_count = sum(cnt for _, cnt in top6)

    if len(ranked) > 6 and ranked[6][1] == ranked[5][1]:
        sixth_count = ranked[5][1]
        tied_at_sixth = [lbl for lbl, cnt in ranked if cnt == sixth_count]
    else:
        tied_at_sixth = []

    rarefaction: dict[str, dict[str, float | int]] = {}
    for raw_k in draw_sizes:
        k = _validate_int(raw_k, "draw_size")
        if k < 0:
            raise ValueError(f"draw_size must be >= 0, got {k}")
        if k <= n:
            exp_d, var_d = exact_rarefaction(count_values, k)
            rarefaction[str(k)] = {
                "draw_size": k,
                "expected": exp_d,
                "sd": math.sqrt(var_d),
                "variance": var_d,
            }

    return {
        "n": n,
        "distinct": distinct,
        "hhi": hhi,
        "inverse_simpson": inverse_simpson,
        "top6_count": top6_count,
        "top6_share": top6_count / n,
        "largest_six": largest_six,
        "tied_at_sixth": tied_at_sixth,
        "rarefaction": rarefaction,
    }
