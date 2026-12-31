"""Redundancy weighting, weighted mutual information, and phylogenetic null tests (stdlib-only).

Provides deterministic, dependency-free statistical primitives for sequence-panel
de-redundancy, landmark co-occurrence audits, lineage-blocked permutation tests,
distance-matched empirical background percentiles, and Wilson proportion intervals.
"""

from __future__ import annotations

import math
import random
from collections import defaultdict
from typing import Any, Iterable, Sequence

_DEFAULT_GAPS: frozenset[str] = frozenset({"-", ".", "X", ""})
_SYMMETRY_TOL: float = 1e-9
_DIAGONAL_TOL: float = 1e-9


def _validate_int(value: Any, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"{name} must be an integer (bool rejected), got {value!r}")
    return value


def _validate_finite_float(value: Any, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite real number (bool rejected), got {value!r}")
    out = float(value)
    if not math.isfinite(out):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return out


def _validate_sequence(seq: Any, name: str) -> None:
    if isinstance(seq, (str, bytes, bytearray)) or not isinstance(seq, Sequence):
        raise ValueError(f"{name} must be a non-string Sequence, got {type(seq).__name__}")


def _shannon_entropy_bits(probabilities: Iterable[float]) -> float:
    h = -math.fsum(p * math.log2(p) for p in probabilities if p > 0.0)
    if h < 0.0 and h > -1e-12:
        return 0.0
    return h


def _quantile_linear(sorted_values: Sequence[float], q: float) -> float:
    """Return R-type-7 linear-interpolated quantile for non-empty sorted values."""
    n = len(sorted_values)
    if n == 1:
        return sorted_values[0]
    pos = q * (n - 1)
    lo = math.floor(pos)
    hi = math.ceil(pos)
    if lo == hi:
        return sorted_values[lo]
    frac = pos - lo
    return sorted_values[lo] + frac * (sorted_values[hi] - sorted_values[lo])


def kish_effective_sample_size(weights: Sequence[float]) -> float:
    """Return Kish's effective sample size ``(sum w)^2 / sum(w^2)``.

    Rejects empty sequences, booleans, non-finite values, negative weights,
    and all-zero weight vectors. Scales internally by ``max(weights)`` to
    prevent floating-point overflow/underflow while preserving exact scale
    invariance.
    """
    _validate_sequence(weights, "weights")
    if len(weights) == 0:
        raise ValueError("weights must be non-empty")

    vals: list[float] = []
    for idx, raw in enumerate(weights):
        w = _validate_finite_float(raw, f"weights[{idx}]")
        if w < 0.0:
            raise ValueError(f"weights[{idx}] must be >= 0, got {w}")
        vals.append(w)

    max_w = max(vals)
    if max_w <= 0.0:
        raise ValueError("weights must have a strictly positive sum")

    scaled = [w / max_w for w in vals]
    sum_w = math.fsum(scaled)
    sum_w_sq = math.fsum(w * w for w in scaled)
    return (sum_w * sum_w) / sum_w_sq


def cluster_redundancy_weights(
    identities: Sequence[Sequence[float]],
    threshold: float = 0.8,
) -> tuple[list[float], float]:
    """Compute inverse-neighbor sequence-clustering weights and Kish N_eff.

    For an ``n x n`` symmetric pairwise identity matrix with unit diagonal and
    entries in ``[0, 1]``, assigns each sequence weight
    ``w_i = 1 / count_j(identities[i][j] >= threshold)`` (with self always
    counted) and returns ``(weights, kish_effective_sample_size(weights))``.
    """
    thresh = _validate_finite_float(threshold, "threshold")
    if not (0.0 < thresh <= 1.0):
        raise ValueError(f"threshold must satisfy 0 < threshold <= 1, got {thresh}")

    _validate_sequence(identities, "identities")
    n = len(identities)
    if n == 0:
        raise ValueError("identities matrix must be non-empty")

    matrix: list[list[float]] = []
    for i, row in enumerate(identities):
        _validate_sequence(row, f"identities[{i}]")
        if len(row) != n:
            raise ValueError(
                f"identities matrix must be square ({n}x{n}), row {i} has length {len(row)}"
            )
        parsed_row: list[float] = []
        for j, raw in enumerate(row):
            val = _validate_finite_float(raw, f"identities[{i}][{j}]")
            if not (0.0 <= val <= 1.0):
                raise ValueError(
                    f"identities[{i}][{j}] must be in [0, 1], got {val}"
                )
            parsed_row.append(val)
        matrix.append(parsed_row)

    for i in range(n):
        if abs(matrix[i][i] - 1.0) > _DIAGONAL_TOL:
            raise ValueError(
                f"identities diagonal must equal 1.0 (tol={_DIAGONAL_TOL}), "
                f"got identities[{i}][{i}]={matrix[i][i]}"
            )
        for j in range(i + 1, n):
            if abs(matrix[i][j] - matrix[j][i]) > _SYMMETRY_TOL:
                raise ValueError(
                    f"identities matrix must be symmetric (tol={_SYMMETRY_TOL}), "
                    f"mismatch at ({i}, {j}): {matrix[i][j]} vs {matrix[j][i]}"
                )

    weights: list[float] = []
    for i in range(n):
        neighbors = 1 + sum(1 for j in range(n) if j != i and matrix[i][j] >= thresh)
        weights.append(1.0 / neighbors)

    return weights, kish_effective_sample_size(weights)


def weighted_entropy_and_mi(
    states_a: Sequence[str],
    states_b: Sequence[str],
    weights: Sequence[float] | None = None,
    *,
    skip_gaps: frozenset[str] = _DEFAULT_GAPS,
) -> dict[str, Any]:
    """Compute weighted Shannon entropies and mutual information (in bits).

    Pairs where either state belongs to ``skip_gaps`` are excluded before
    computing Kish ``N_eff``, ``H(A)``, ``H(B)``, ``H(A, B)``, ``I(A; B)``,
    and normalized mutual information ``I(A; B) / min(H(A), H(B))`` (``None``
    when either marginal column is invariant or no valid pairs remain).
    """
    _validate_sequence(states_a, "states_a")
    _validate_sequence(states_b, "states_b")
    n_total = len(states_a)
    if len(states_b) != n_total:
        raise ValueError(
            f"states_a and states_b must have equal length, got {n_total} and {len(states_b)}"
        )

    for idx, s in enumerate(states_a):
        if not isinstance(s, str):
            raise ValueError(f"states_a[{idx}] must be str, got {type(s).__name__}")
    for idx, s in enumerate(states_b):
        if not isinstance(s, str):
            raise ValueError(f"states_b[{idx}] must be str, got {type(s).__name__}")

    if isinstance(skip_gaps, (str, bytes, bytearray)) or not isinstance(
        skip_gaps, (set, frozenset)
    ):
        raise ValueError("skip_gaps must be a set or frozenset of strings")
    for token in skip_gaps:
        if not isinstance(token, str):
            raise ValueError(f"skip_gaps entries must be str, got {type(token).__name__}")

    parsed_weights: list[float] | None = None
    if weights is not None:
        _validate_sequence(weights, "weights")
        if len(weights) != n_total:
            raise ValueError(
                f"weights length ({len(weights)}) must match states length ({n_total})"
            )
        parsed_weights = []
        for idx, raw in enumerate(weights):
            w = _validate_finite_float(raw, f"weights[{idx}]")
            if w < 0.0:
                raise ValueError(f"weights[{idx}] must be >= 0, got {w}")
            parsed_weights.append(w)

    valid_pairs: list[tuple[str, str, float]] = []
    for idx in range(n_total):
        a, b = states_a[idx], states_b[idx]
        if a in skip_gaps or b in skip_gaps:
            continue
        w = 1.0 if parsed_weights is None else parsed_weights[idx]
        valid_pairs.append((a, b, w))

    n_valid = len(valid_pairs)
    n_skipped = n_total - n_valid
    if n_valid == 0:
        return {
            "n_total": n_total,
            "n_valid": 0,
            "n_skipped": n_skipped,
            "weight_sum": 0.0,
            "kish_n_eff": 0.0,
            "h_a": None,
            "h_b": None,
            "h_joint": None,
            "mi": None,
            "nmi": None,
        }

    valid_weights = [w for _, _, w in valid_pairs]
    weight_sum = math.fsum(valid_weights)
    if weight_sum <= 0.0:
        raise ValueError("valid pairs must have a strictly positive total weight")

    n_eff = kish_effective_sample_size(valid_weights)

    w_a: dict[str, list[float]] = defaultdict(list)
    w_b: dict[str, list[float]] = defaultdict(list)
    w_ab: dict[tuple[str, str], list[float]] = defaultdict(list)
    for a, b, w in valid_pairs:
        w_a[a].append(w)
        w_b[b].append(w)
        w_ab[(a, b)].append(w)

    probs_a = [math.fsum(ws) / weight_sum for ws in w_a.values()]
    probs_b = [math.fsum(ws) / weight_sum for ws in w_b.values()]
    probs_ab = [math.fsum(ws) / weight_sum for ws in w_ab.values()]

    h_a = _shannon_entropy_bits(probs_a)
    h_b = _shannon_entropy_bits(probs_b)
    h_joint = _shannon_entropy_bits(probs_ab)

    mi_raw = h_a + h_b - h_joint
    mi = 0.0 if mi_raw < 0.0 else mi_raw

    min_h = min(h_a, h_b)
    if min_h <= 1e-15:
        mi = 0.0
        nmi: float | None = None
    else:
        if mi > min_h and mi - min_h <= 1e-12:
            mi = min_h
        nmi = min(1.0, mi / min_h)

    return {
        "n_total": n_total,
        "n_valid": n_valid,
        "n_skipped": n_skipped,
        "weight_sum": weight_sum,
        "kish_n_eff": n_eff,
        "h_a": h_a,
        "h_b": h_b,
        "h_joint": h_joint,
        "mi": mi,
        "nmi": nmi,
    }


def lineage_blocked_permutation_test(
    values: Sequence[float],
    labels: Sequence[int],
    blocks: Sequence[str],
    *,
    n_permutations: int = 1000,
    seed: int = 0,
) -> dict[str, Any]:
    """Deterministic within-block permutation test for difference in means (label 1 - label 0).

    Preserves exact positive/negative label counts inside every block. When
    labels are globally valid (both ``0`` and ``1`` present) but constant inside
    every block (100% lineage-confounded), returns ``informative_blocks = 0``
    and ``p_two_sided = None`` rather than a misleading null p-value.

    Two-sided p-values measure deviation around the exact analytical within-block
    null expectation ``null_expected_diff`` (which equals ``0`` whenever block
    margins are balanced) using the Phipson-Smyth ``(k + 1) / (B + 1)`` estimator.
    """
    _validate_sequence(values, "values")
    _validate_sequence(labels, "labels")
    _validate_sequence(blocks, "blocks")

    n = len(values)
    if n == 0:
        raise ValueError("values, labels, and blocks must be non-empty")
    if len(labels) != n or len(blocks) != n:
        raise ValueError(
            f"values ({n}), labels ({len(labels)}), and blocks ({len(blocks)}) "
            "must have equal length"
        )

    n_perm = _validate_int(n_permutations, "n_permutations")
    if n_perm < 1:
        raise ValueError(f"n_permutations must be >= 1, got {n_perm}")
    seed_int = _validate_int(seed, "seed")

    parsed_values = [_validate_finite_float(v, f"values[{i}]") for i, v in enumerate(values)]
    parsed_labels: list[int] = []
    for i, raw_lbl in enumerate(labels):
        lbl = _validate_int(raw_lbl, f"labels[{i}]")
        if lbl not in (0, 1):
            raise ValueError(f"labels[{i}] must be 0 or 1, got {lbl}")
        parsed_labels.append(lbl)

    parsed_blocks: list[str] = []
    for i, blk in enumerate(blocks):
        if not isinstance(blk, str) or not blk:
            raise ValueError(f"blocks[{i}] must be a non-empty string, got {blk!r}")
        parsed_blocks.append(blk)

    n_pos = sum(parsed_labels)
    n_neg = n - n_pos
    if n_pos == 0 or n_neg == 0:
        raise ValueError("labels must contain at least one 0 and one 1")

    obs_pos_sum = math.fsum(v for v, y in zip(parsed_values, parsed_labels) if y == 1)
    obs_neg_sum = math.fsum(v for v, y in zip(parsed_values, parsed_labels) if y == 0)
    obs_diff = (obs_pos_sum / n_pos) - (obs_neg_sum / n_neg)
    total_sum = math.fsum(parsed_values)

    grouped: dict[str, list[tuple[float, int]]] = defaultdict(list)
    for v, y, b in zip(parsed_values, parsed_labels, parsed_blocks):
        grouped[b].append((v, y))

    informative: list[tuple[list[float], int]] = []
    fixed_pos_vals: list[float] = []
    expected_pos_terms: list[float] = []

    for blk_name in sorted(grouped.keys()):
        items = grouped[blk_name]
        b_vals = [v for v, _ in items]
        k_b = sum(y for _, y in items)
        m_b = len(b_vals)
        b_mean = math.fsum(b_vals) / m_b
        expected_pos_terms.append(k_b * b_mean)
        if 0 < k_b < m_b:
            informative.append((b_vals, k_b))
        elif k_b == m_b:
            fixed_pos_vals.extend(b_vals)

    n_blocks = len(grouped)
    n_informative = len(informative)
    exp_pos_sum = math.fsum(expected_pos_terms)
    null_expected_diff = (exp_pos_sum / n_pos) - ((total_sum - exp_pos_sum) / n_neg)

    if n_informative == 0:
        return {
            "observed_diff": obs_diff,
            "null_expected_diff": null_expected_diff,
            "p_two_sided": None,
            "p_greater": None,
            "p_less": None,
            "perm_mean": None,
            "perm_sd": None,
            "informative_blocks": 0,
            "n_blocks": n_blocks,
            "n_total": n,
            "n_pos": n_pos,
            "n_neg": n_neg,
            "n_permutations": n_perm,
            "seed": seed_int,
        }

    fixed_pos_sum = math.fsum(fixed_pos_vals)
    scale = max(abs(v) for v in parsed_values)
    tie_eps = 1e-12 * scale
    obs_dev = abs(obs_diff - null_expected_diff)

    rng = random.Random(seed_int)
    perm_diffs: list[float] = []
    count_two_sided = 0
    count_greater = 0
    count_less = 0

    for _ in range(n_perm):
        pos_sum_parts: list[float] = [fixed_pos_sum] if fixed_pos_vals else []
        for b_vals, k_b in informative:
            pos_sum_parts.extend(rng.sample(b_vals, k_b))
        pos_sum = math.fsum(pos_sum_parts)
        neg_sum = total_sum - pos_sum
        diff = (pos_sum / n_pos) - (neg_sum / n_neg)
        perm_diffs.append(diff)

        if abs(diff - null_expected_diff) >= obs_dev - tie_eps:
            count_two_sided += 1
        if diff >= obs_diff - tie_eps:
            count_greater += 1
        if diff <= obs_diff + tie_eps:
            count_less += 1

    perm_mean = math.fsum(perm_diffs) / n_perm
    perm_var = math.fsum((d - perm_mean) ** 2 for d in perm_diffs) / n_perm
    perm_sd = math.sqrt(max(0.0, perm_var))

    return {
        "observed_diff": obs_diff,
        "null_expected_diff": null_expected_diff,
        "p_two_sided": (count_two_sided + 1) / (n_perm + 1),
        "p_greater": (count_greater + 1) / (n_perm + 1),
        "p_less": (count_less + 1) / (n_perm + 1),
        "perm_mean": perm_mean,
        "perm_sd": perm_sd,
        "informative_blocks": n_informative,
        "n_blocks": n_blocks,
        "n_total": n,
        "n_pos": n_pos,
        "n_neg": n_neg,
        "n_permutations": n_perm,
        "seed": seed_int,
    }


def _parse_length_pair(pair: Any, name: str) -> tuple[int, int]:
    _validate_sequence(pair, name)
    if len(pair) != 2:
        raise ValueError(f"{name} must be a 2-tuple of positive ints, got length {len(pair)}")
    a = _validate_int(pair[0], f"{name}[0]")
    b = _validate_int(pair[1], f"{name}[1]")
    if a <= 0 or b <= 0:
        raise ValueError(f"{name} entries must be > 0, got ({a}, {b})")
    return (a, b) if a <= b else (b, a)


def distance_matched_background_percentile(
    target_distance: float,
    target_length_pair: tuple[int, int],
    target_tree_distance: float,
    background_pairs: Sequence[tuple[float, tuple[int, int], float]],
    *,
    length_tol: int = 20,
    tree_rel_tol: float = 0.05,
) -> dict[str, Any]:
    """Compute empirical background fraction ``<= target_distance`` for matched pairs.

    A background entry ``(bg_dist, (L1, L2), bg_tree_dist)`` matches when its
    sorted length pair satisfies ``abs(L_min - T_min) <= length_tol`` and
    ``abs(L_max - T_max) <= length_tol`` and its tree distance satisfies
    ``abs(bg_tree_dist - target_tree_distance) <= tree_rel_tol * target_tree_distance``
    (with ``1e-12 * target_tree_distance`` tolerance for IEEE-754 boundary rounding).
    """
    t_dist = _validate_finite_float(target_distance, "target_distance")
    t_lo, t_hi = _parse_length_pair(target_length_pair, "target_length_pair")
    d0 = _validate_finite_float(target_tree_distance, "target_tree_distance")
    if d0 < 0.0:
        raise ValueError(f"target_tree_distance must be >= 0, got {d0}")

    l_tol = _validate_int(length_tol, "length_tol")
    if l_tol < 0:
        raise ValueError(f"length_tol must be >= 0, got {l_tol}")
    t_rel_tol = _validate_finite_float(tree_rel_tol, "tree_rel_tol")
    if t_rel_tol < 0.0:
        raise ValueError(f"tree_rel_tol must be >= 0, got {t_rel_tol}")

    _validate_sequence(background_pairs, "background_pairs")
    tree_bound = t_rel_tol * d0 + 1e-12 * d0

    matched: list[float] = []
    for idx, entry in enumerate(background_pairs):
        _validate_sequence(entry, f"background_pairs[{idx}]")
        if len(entry) != 3:
            raise ValueError(
                f"background_pairs[{idx}] must be a 3-tuple "
                f"(distance, (len1, len2), tree_distance), got length {len(entry)}"
            )
        bg_dist = _validate_finite_float(entry[0], f"background_pairs[{idx}][0]")
        l_lo, l_hi = _parse_length_pair(entry[1], f"background_pairs[{idx}][1]")
        bg_tree = _validate_finite_float(entry[2], f"background_pairs[{idx}][2]")
        if bg_tree < 0.0:
            raise ValueError(f"background_pairs[{idx}][2] tree distance must be >= 0, got {bg_tree}")

        if (
            abs(l_lo - t_lo) <= l_tol
            and abs(l_hi - t_hi) <= l_tol
            and abs(bg_tree - d0) <= tree_bound
        ):
            matched.append(bg_dist)

    n_matched = len(matched)
    if n_matched == 0:
        return {
            "n_background": len(background_pairs),
            "n_matched": 0,
            "n_le": 0,
            "fraction_le": None,
            "median": None,
            "q25": None,
            "q75": None,
            "iqr": None,
        }

    matched.sort()
    n_le = sum(1 for d in matched if d <= t_dist)
    q25 = _quantile_linear(matched, 0.25)
    median = _quantile_linear(matched, 0.50)
    q75 = _quantile_linear(matched, 0.75)

    return {
        "n_background": len(background_pairs),
        "n_matched": n_matched,
        "n_le": n_le,
        "fraction_le": n_le / n_matched,
        "median": median,
        "q25": q25,
        "q75": q75,
        "iqr": q75 - q25,
    }


def wilson_interval(
    successes: int,
    total: int,
    z: float = 1.959963984540054,
) -> tuple[float, float]:
    """Return exact Wilson score confidence interval ``(lower, upper)`` for ``successes / total``."""
    k = _validate_int(successes, "successes")
    n = _validate_int(total, "total")
    z_val = _validate_finite_float(z, "z")

    if n <= 0:
        raise ValueError(f"total must be > 0, got {n}")
    if k < 0 or k > n:
        raise ValueError(f"successes must satisfy 0 <= successes <= total ({n}), got {k}")
    if z_val < 0.0:
        raise ValueError(f"z must be >= 0, got {z_val}")

    z2 = z_val * z_val
    if k == 0:
        return 0.0, z2 / (n + z2)
    if k == n:
        return n / (n + z2), 1.0

    p = k / n
    denom = 1.0 + z2 / n
    center = (p + z2 / (2.0 * n)) / denom
    half = (z_val / denom) * math.sqrt((p * (1.0 - p) + z2 / (4.0 * n)) / n)
    lower = max(0.0, center - half)
    upper = min(1.0, center + half)
    return lower, upper
