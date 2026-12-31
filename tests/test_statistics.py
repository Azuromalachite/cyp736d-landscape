"""Offline stdlib unit and mathematical-oracle tests for cyp_landscape.statistics."""

from __future__ import annotations

import itertools
import math
import unittest

from cyp_landscape.statistics import (
    cluster_redundancy_weights,
    distance_matched_background_percentile,
    kish_effective_sample_size,
    lineage_blocked_permutation_test,
    weighted_entropy_and_mi,
    wilson_interval,
)


def _exact_within_block_null_oracle(
    values: list[float],
    labels: list[int],
    blocks: list[str],
) -> tuple[float, float, float, float]:
    """Enumerate every exact within-block label permutation for small inputs."""
    n_pos = sum(labels)
    n_neg = len(labels) - n_pos
    obs_diff = (
        sum(v for v, y in zip(values, labels) if y == 1) / n_pos
        - sum(v for v, y in zip(values, labels) if y == 0) / n_neg
    )

    by_block: dict[str, list[int]] = {}
    for idx, b in enumerate(blocks):
        by_block.setdefault(b, []).append(idx)

    per_block_choices: list[list[tuple[int, ...]]] = []
    for b in sorted(by_block):
        idxs = by_block[b]
        k_b = sum(labels[i] for i in idxs)
        per_block_choices.append(list(itertools.combinations(idxs, k_b)))

    all_diffs: list[float] = []
    total_sum = sum(values)
    for combo in itertools.product(*per_block_choices):
        pos_idxs = {i for grp in combo for i in grp}
        pos_sum = sum(values[i] for i in pos_idxs)
        neg_sum = total_sum - pos_sum
        all_diffs.append(pos_sum / n_pos - neg_sum / n_neg)

    null_mean = sum(all_diffs) / len(all_diffs)
    eps = 1e-12 * max(abs(v) for v in values)
    obs_dev = abs(obs_diff - null_mean)
    p_two = sum(1 for d in all_diffs if abs(d - null_mean) >= obs_dev - eps) / len(all_diffs)
    p_gt = sum(1 for d in all_diffs if d >= obs_diff - eps) / len(all_diffs)
    p_lt = sum(1 for d in all_diffs if d <= obs_diff + eps) / len(all_diffs)
    return null_mean, p_two, p_gt, p_lt


class KishEffectiveSampleSizeTests(unittest.TestCase):
    def test_identities_and_scale_invariance(self) -> None:
        for n in (1, 2, 5, 25):
            self.assertAlmostEqual(kish_effective_sample_size([1.0] * n), float(n), places=12)
            self.assertAlmostEqual(kish_effective_sample_size([3.5] * n), float(n), places=12)

        # Single spike collapses to 1.0 regardless of trailing zeros
        self.assertAlmostEqual(kish_effective_sample_size([7.0, 0.0, 0.0, 0.0]), 1.0, places=12)

        # Exact rational check: [1, 2, 3] -> (6^2) / (1 + 4 + 9) = 36 / 14
        base = [1.0, 2.0, 3.0]
        expected = 36.0 / 14.0
        self.assertAlmostEqual(kish_effective_sample_size(base), expected, places=12)

        # Scale invariance across extreme orders of magnitude
        for scale in (1e-150, 1e-6, 7.25, 1e6, 1e150):
            scaled = [w * scale for w in base]
            self.assertAlmostEqual(kish_effective_sample_size(scaled), expected, places=12)

    def test_rejects_invalid_inputs(self) -> None:
        bad_inputs = [
            [],
            [0.0, 0.0],
            [-0.1, 1.0],
            [True, 1.0],
            [False, 1.0],
            [float("nan"), 1.0],
            [float("inf"), 1.0],
            [float("-inf"), 1.0],
            ["1.0"],
            "123",
        ]
        for bad in bad_inputs:
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    kish_effective_sample_size(bad)  # type: ignore[arg-type]


class ClusterRedundancyWeightsTests(unittest.TestCase):
    def test_identity_matrix_and_cliques(self) -> None:
        # Identity matrix -> unit weights and N_eff == n
        n = 4
        eye = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
        weights, n_eff = cluster_redundancy_weights(eye, threshold=0.8)
        self.assertEqual(weights, [1.0, 1.0, 1.0, 1.0])
        self.assertAlmostEqual(n_eff, 4.0, places=12)

        # Two cliques: {0, 1, 2} at similarity >= 0.85, singleton {3} at 0.2
        mat = [
            [1.0, 0.9, 0.85, 0.2],
            [0.9, 1.0, 0.82, 0.2],
            [0.85, 0.82, 1.0, 0.2],
            [0.2, 0.2, 0.2, 1.0],
        ]
        w, kish = cluster_redundancy_weights(mat, threshold=0.8)
        want_w = [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0, 1.0]
        for got, want in zip(w, want_w):
            self.assertAlmostEqual(got, want, places=12)
        # Kish N_eff of [1/3, 1/3, 1/3, 1] = 2^2 / (3/9 + 1) = 4 / (4/3) = 3.0
        self.assertAlmostEqual(kish, 3.0, places=12)
        self.assertAlmostEqual(kish, kish_effective_sample_size(w), places=12)

        # Raising threshold to 0.88 splits node 2 from {0, 1}
        w_hi, kish_hi = cluster_redundancy_weights(mat, threshold=0.88)
        self.assertEqual(w_hi, [0.5, 0.5, 1.0, 1.0])
        self.assertAlmostEqual(kish_hi, kish_effective_sample_size(w_hi), places=12)

    def test_rejects_invalid_matrices_and_thresholds(self) -> None:
        eye2 = [[1.0, 0.0], [0.0, 1.0]]
        for bad_thresh in (0.0, -0.5, 1.01, float("nan"), float("inf"), True, False):
            with self.subTest(bad_thresh=bad_thresh):
                with self.assertRaises(ValueError):
                    cluster_redundancy_weights(eye2, threshold=bad_thresh)  # type: ignore[arg-type]

        bad_matrices = [
            [],  # empty
            [[1.0, 0.2]],  # non-square
            [[1.0, 0.2], [0.3, 1.0]],  # asymmetric
            [[0.9, 0.2], [0.2, 1.0]],  # non-unit diagonal
            [[1.0, 1.2], [1.2, 1.0]],  # > 1.0
            [[1.0, -0.1], [-0.1, 1.0]],  # < 0.0
            [[1.0, float("nan")], [float("nan"), 1.0]],  # NaN
            [[True, 0.0], [0.0, 1.0]],  # bool
        ]
        for bad_mat in bad_matrices:
            with self.subTest(bad_mat=bad_mat):
                with self.assertRaises(ValueError):
                    cluster_redundancy_weights(bad_mat)  # type: ignore[arg-type]


class WeightedEntropyAndMITests(unittest.TestCase):
    def test_independent_uniform_and_deterministic_bijection(self) -> None:
        # Exact independent 3x4 uniform product -> MI == 0, H(A)=log2(3), H(B)=log2(4)=2
        pairs = list(itertools.product(["A", "B", "C"], ["1", "2", "3", "4"]))
        sa = [p[0] for p in pairs]
        sb = [p[1] for p in pairs]
        res = weighted_entropy_and_mi(sa, sb)
        self.assertEqual(res["n_total"], 12)
        self.assertEqual(res["n_valid"], 12)
        self.assertEqual(res["n_skipped"], 0)
        self.assertAlmostEqual(res["kish_n_eff"], 12.0, places=12)
        self.assertAlmostEqual(res["h_a"], math.log2(3), places=12)
        self.assertAlmostEqual(res["h_b"], 2.0, places=12)
        self.assertAlmostEqual(res["h_joint"], math.log2(12), places=12)
        self.assertAlmostEqual(res["mi"], 0.0, places=12)
        self.assertAlmostEqual(res["nmi"], 0.0, places=12)

        # Exact deterministic bijection over k=5 states -> MI == H(A) == H(B) == log2(5), NMI == 1
        k = 5
        states_a = ["S", "T", "L", "I", "K"] * 3
        states_b = ["P", "S", "V", "F", "Q"] * 3
        bij = weighted_entropy_and_mi(states_a, states_b)
        self.assertAlmostEqual(bij["h_a"], math.log2(k), places=12)
        self.assertAlmostEqual(bij["h_b"], math.log2(k), places=12)
        self.assertAlmostEqual(bij["h_joint"], math.log2(k), places=12)
        self.assertAlmostEqual(bij["mi"], math.log2(k), places=12)
        self.assertAlmostEqual(bij["nmi"], 1.0, places=12)

    def test_gap_skipping_invariant_column_and_weight_scaling(self) -> None:
        # Gap tokens ('-', '.', 'X', '') excluded before entropy/MI/N_eff
        sa = ["S", "T", "-", ".", "X", "", "S", "T"]
        sb = ["P", "S", "P", "S", "P", "S", "X", "S"]
        w = [2.0, 1.0, 10.0, 10.0, 10.0, 10.0, 10.0, 1.0]
        # Valid indices: 0 (S, P, w=2), 1 (T, S, w=1), 7 (T, S, w=1)
        # Marginals: S(0.5), T(0.5); P(0.5), S(0.5); exact bijection -> H=1, MI=1, NMI=1
        res = weighted_entropy_and_mi(sa, sb, weights=w)
        self.assertEqual(res["n_total"], 8)
        self.assertEqual(res["n_valid"], 3)
        self.assertEqual(res["n_skipped"], 5)
        self.assertAlmostEqual(res["weight_sum"], 4.0, places=12)
        self.assertAlmostEqual(res["kish_n_eff"], (4.0**2) / (4.0 + 1.0 + 1.0), places=12)
        self.assertAlmostEqual(res["h_a"], 1.0, places=12)
        self.assertAlmostEqual(res["h_b"], 1.0, places=12)
        self.assertAlmostEqual(res["mi"], 1.0, places=12)
        self.assertAlmostEqual(res["nmi"], 1.0, places=12)

        # Scaling weights by a positive constant leaves entropies, MI, NMI, and Kish N_eff invariant
        res_scaled = weighted_entropy_and_mi(sa, sb, weights=[x * 13.7 for x in w])
        for key in ("kish_n_eff", "h_a", "h_b", "h_joint", "mi", "nmi"):
            self.assertAlmostEqual(res_scaled[key], res[key], places=12)

        # Invariant column -> H(A)=0, MI=0, NMI is None
        inv = weighted_entropy_and_mi(["S", "S", "S", "S"], ["P", "S", "P", "S"])
        self.assertEqual(inv["h_a"], 0.0)
        self.assertAlmostEqual(inv["h_b"], 1.0, places=12)
        self.assertEqual(inv["mi"], 0.0)
        self.assertIsNone(inv["nmi"])

        # All gaps and empty inputs -> n_valid=0 and None metrics
        all_gaps = weighted_entropy_and_mi(["-", "X"], ["A", "B"])
        self.assertEqual(all_gaps["n_valid"], 0)
        self.assertEqual(all_gaps["n_skipped"], 2)
        self.assertEqual(all_gaps["kish_n_eff"], 0.0)
        self.assertIsNone(all_gaps["mi"])
        self.assertIsNone(all_gaps["nmi"])

        empty_mi = weighted_entropy_and_mi([], [])
        self.assertEqual(empty_mi["n_total"], 0)
        self.assertEqual(empty_mi["n_valid"], 0)
        self.assertIsNone(empty_mi["mi"])
        self.assertIsNone(empty_mi["nmi"])

    def test_rejects_invalid_inputs(self) -> None:
        with self.assertRaises(ValueError):
            weighted_entropy_and_mi(["A"], ["A", "B"])
        with self.assertRaises(ValueError):
            weighted_entropy_and_mi(["A", "B"], ["A", "B"], weights=[1.0])
        with self.assertRaises(ValueError):
            weighted_entropy_and_mi(["A", "-"], ["A", "B"], weights=[1.0, -1.0])
        with self.assertRaises(ValueError):
            weighted_entropy_and_mi(["A", "B"], ["A", "B"], weights=[0.0, 0.0])
        with self.assertRaises(ValueError):
            weighted_entropy_and_mi([1, 2], ["A", "B"])  # type: ignore[list-item]


class LineageBlockedPermutationTests(unittest.TestCase):
    def test_confounded_negative_control(self) -> None:
        # Signal is 100% confounded across blocks (labels constant within each block)
        values = [10.0, 10.5, 11.0, 0.0, 0.5, 1.0]
        labels = [1, 1, 1, 0, 0, 0]
        blocks = ["clade_A", "clade_A", "clade_A", "clade_B", "clade_B", "clade_B"]

        res = lineage_blocked_permutation_test(values, labels, blocks, n_permutations=500, seed=42)
        self.assertAlmostEqual(res["observed_diff"], 10.0, places=12)
        self.assertAlmostEqual(res["null_expected_diff"], 10.0, places=12)
        self.assertEqual(res["informative_blocks"], 0)
        self.assertEqual(res["n_blocks"], 2)
        self.assertIsNone(res["p_two_sided"])
        self.assertIsNone(res["p_greater"])
        self.assertIsNone(res["p_less"])
        self.assertIsNone(res["perm_mean"])
        self.assertIsNone(res["perm_sd"])

    def test_planted_within_block_signal_and_determinism(self) -> None:
        # 3 clades with different baselines (0, 50, 100), each with planted +10 effect for label 1
        values = [
            10.0, 10.2, 9.8, 0.0, 0.2, -0.2,
            60.0, 60.3, 59.7, 50.0, 50.1, 49.9,
            110.0, 110.1, 109.9, 100.0, 100.2, 99.8,
        ]
        labels = [1, 1, 1, 0, 0, 0] * 3
        blocks = ["A"] * 6 + ["B"] * 6 + ["C"] * 6

        r1 = lineage_blocked_permutation_test(values, labels, blocks, n_permutations=1000, seed=7)
        r2 = lineage_blocked_permutation_test(values, labels, blocks, n_permutations=1000, seed=7)
        self.assertEqual(r1, r2)
        self.assertEqual(r1["informative_blocks"], 3)
        self.assertAlmostEqual(r1["observed_diff"], 10.0, places=12)
        self.assertAlmostEqual(r1["null_expected_diff"], 0.0, places=12)
        self.assertGreaterEqual(r1["p_two_sided"], 1.0 / (1000 + 1))
        self.assertAlmostEqual(
            r1["p_two_sided"] * 1001, round(r1["p_two_sided"] * 1001), places=12
        )
        self.assertLess(r1["p_two_sided"], 0.01)
        self.assertGreaterEqual(r1["p_greater"], 1.0 / (1000 + 1))
        self.assertLess(r1["p_greater"], 0.01)
        self.assertGreater(r1["p_less"], 0.99)
        self.assertGreater(r1["perm_sd"], 0.0)

    def test_matches_exact_enumeration_oracle_with_unbalanced_blocks(self) -> None:
        # Small unbalanced 2-block problem where exact null mean is non-zero
        values = [100.0, 102.0, 101.0, 99.0, 0.0, 1.0, 2.0, 3.0]
        labels = [1, 1, 1, 0, 1, 0, 0, 0]  # block A has 3/4 ones; block B has 1/4 ones
        blocks = ["A", "A", "A", "A", "B", "B", "B", "B"]

        oracle_null_mean, oracle_two, oracle_gt, oracle_lt = _exact_within_block_null_oracle(
            values, labels, blocks
        )
        res = lineage_blocked_permutation_test(values, labels, blocks, n_permutations=4000, seed=123)
        self.assertAlmostEqual(res["null_expected_diff"], oracle_null_mean, places=12)
        self.assertNotAlmostEqual(oracle_null_mean, 0.0, places=3)
        # Monte Carlo with 4000 draws matches exact combinatorial oracle closely
        self.assertAlmostEqual(res["perm_mean"], oracle_null_mean, delta=0.5)
        self.assertAlmostEqual(res["p_two_sided"], oracle_two, delta=0.04)
        self.assertAlmostEqual(res["p_greater"], oracle_gt, delta=0.04)
        self.assertAlmostEqual(res["p_less"], oracle_lt, delta=0.04)

        # Mix of informative block + all-1 block + all-0 block
        values_mix = [50.0, 52.0, 10.0, 12.0, 14.0, 16.0, -20.0, -18.0]
        labels_mix = [1, 1, 1, 1, 0, 0, 0, 0]
        blocks_mix = ["all_pos", "all_pos", "mixed", "mixed", "mixed", "mixed", "all_neg", "all_neg"]
        o_mean, o_two, o_gt, o_lt = _exact_within_block_null_oracle(
            values_mix, labels_mix, blocks_mix
        )
        res_mix = lineage_blocked_permutation_test(
            values_mix, labels_mix, blocks_mix, n_permutations=2000, seed=99
        )
        self.assertEqual(res_mix["informative_blocks"], 1)
        self.assertEqual(res_mix["n_blocks"], 3)
        self.assertAlmostEqual(res_mix["null_expected_diff"], o_mean, places=12)
        self.assertAlmostEqual(res_mix["p_two_sided"], o_two, delta=0.05)
        self.assertAlmostEqual(res_mix["p_greater"], o_gt, delta=0.05)
        self.assertAlmostEqual(res_mix["p_less"], o_lt, delta=0.05)

    def test_rejects_invalid_inputs(self) -> None:
        with self.assertRaises(ValueError):
            lineage_blocked_permutation_test([], [], [])
        with self.assertRaises(ValueError):
            lineage_blocked_permutation_test([1.0, 2.0], [1], ["A", "A"])
        with self.assertRaises(ValueError):
            lineage_blocked_permutation_test([1.0, 2.0], [1, 1], ["A", "A"])
        with self.assertRaises(ValueError):
            lineage_blocked_permutation_test([1.0, 2.0], [0, 0], ["A", "A"])
        with self.assertRaises(ValueError):
            lineage_blocked_permutation_test([1.0, 2.0], [True, False], ["A", "A"])  # type: ignore[list-item]
        with self.assertRaises(ValueError):
            lineage_blocked_permutation_test([1.0, float("nan")], [1, 0], ["A", "A"])
        with self.assertRaises(ValueError):
            lineage_blocked_permutation_test([1.0, 2.0], [1, 0], ["A", ""])
        with self.assertRaises(ValueError):
            lineage_blocked_permutation_test([1.0, 2.0], [1, 0], ["A", "A"], n_permutations=0)
        with self.assertRaises(ValueError):
            lineage_blocked_permutation_test([1.0, 2.0], [1, 0], ["A", "A"], seed=True)  # type: ignore[arg-type]


class DistanceMatchedBackgroundPercentileTests(unittest.TestCase):
    def test_matching_tolerances_and_order_invariance(self) -> None:
        bg = [
            (1.0, (490, 510), 1.00),  # match (<= 2.0)
            (2.0, (515, 485), 1.05),  # match at exact upper tree boundary & swapped order (<= 2.0)
            (3.0, (480, 520), 0.95),  # match at exact lower tree boundary & length boundary (> 2.0)
            (4.0, (500, 500), 1.02),  # match (> 2.0)
            (0.5, (479, 500), 1.00),  # excluded: L_min diff 21 > 20
            (0.5, (500, 521), 1.00),  # excluded: L_max diff 21 > 20
            (0.5, (500, 500), 1.06),  # excluded: tree diff 0.06 > 0.05
            (0.5, (500, 500), 0.94),  # excluded: tree diff 0.06 > 0.05
        ]
        res = distance_matched_background_percentile(
            target_distance=2.0,
            target_length_pair=(500, 500),
            target_tree_distance=1.0,
            background_pairs=bg,
            length_tol=20,
            tree_rel_tol=0.05,
        )
        self.assertEqual(res["n_background"], 8)
        self.assertEqual(res["n_matched"], 4)
        self.assertEqual(res["n_le"], 2)
        self.assertAlmostEqual(res["fraction_le"], 0.5, places=12)
        # Matched distances = [1.0, 2.0, 3.0, 4.0] -> median=2.5, q25=1.75, q75=3.25, iqr=1.5
        self.assertAlmostEqual(res["median"], 2.5, places=12)
        self.assertAlmostEqual(res["q25"], 1.75, places=12)
        self.assertAlmostEqual(res["q75"], 3.25, places=12)
        self.assertAlmostEqual(res["iqr"], 1.5, places=12)

        # Length-pair order invariance on both target and background
        res_swapped_a = distance_matched_background_percentile(
            target_distance=1.5,
            target_length_pair=(480, 520),
            target_tree_distance=1.0,
            background_pairs=[(1.2, (520, 480), 1.0), (2.5, (480, 520), 1.0)],
            length_tol=0,
            tree_rel_tol=0.0,
        )
        res_swapped_b = distance_matched_background_percentile(
            target_distance=1.5,
            target_length_pair=(520, 480),
            target_tree_distance=1.0,
            background_pairs=[(1.2, (480, 520), 1.0), (2.5, (520, 480), 1.0)],
            length_tol=0,
            tree_rel_tol=0.0,
        )
        self.assertEqual(res_swapped_a, res_swapped_b)
        self.assertEqual(res_swapped_a["n_matched"], 2)
        self.assertAlmostEqual(res_swapped_a["fraction_le"], 0.5, places=12)

    def test_empty_match_and_singleton_match(self) -> None:
        empty = distance_matched_background_percentile(
            target_distance=1.0,
            target_length_pair=(500, 500),
            target_tree_distance=1.0,
            background_pairs=[(1.0, (200, 200), 1.0)],
            length_tol=10,
            tree_rel_tol=0.05,
        )
        self.assertEqual(empty["n_matched"], 0)
        self.assertEqual(empty["n_le"], 0)
        self.assertIsNone(empty["fraction_le"])
        self.assertIsNone(empty["median"])
        self.assertIsNone(empty["iqr"])

        single = distance_matched_background_percentile(
            target_distance=2.0,
            target_length_pair=(500, 500),
            target_tree_distance=0.0,
            background_pairs=[(1.5, (500, 500), 0.0)],
            length_tol=0,
            tree_rel_tol=0.05,
        )
        self.assertEqual(single["n_matched"], 1)
        self.assertEqual(single["fraction_le"], 1.0)
        self.assertEqual(single["median"], 1.5)
        self.assertEqual(single["iqr"], 0.0)

    def test_rejects_invalid_inputs(self) -> None:
        with self.assertRaises(ValueError):
            distance_matched_background_percentile(1.0, (500, 500), -0.1, [])
        with self.assertRaises(ValueError):
            distance_matched_background_percentile(1.0, (0, 500), 1.0, [])
        with self.assertRaises(ValueError):
            distance_matched_background_percentile(1.0, (500, 500), 1.0, [], length_tol=-1)
        with self.assertRaises(ValueError):
            distance_matched_background_percentile(1.0, (500, 500), 1.0, [], tree_rel_tol=-0.01)
        with self.assertRaises(ValueError):
            distance_matched_background_percentile(
                1.0, (500, 500), 1.0, [(float("nan"), (500, 500), 1.0)]
            )


class WilsonIntervalTests(unittest.TestCase):
    def test_boundaries_and_symmetry(self) -> None:
        z = 1.959963984540054
        z2 = z * z

        # 0 / 10 -> lower == 0, upper == z^2 / (n + z^2)
        lo0, hi0 = wilson_interval(0, 10)
        self.assertEqual(lo0, 0.0)
        self.assertAlmostEqual(hi0, z2 / (10.0 + z2), places=12)

        # 10 / 10 -> upper == 1, lower == 1 - hi0
        lo10, hi10 = wilson_interval(10, 10)
        self.assertEqual(hi10, 1.0)
        self.assertAlmostEqual(lo10, 1.0 - hi0, places=12)

        # 5 / 10 -> exact symmetry around 0.5 with strictly ordered bounds
        lo5, hi5 = wilson_interval(5, 10)
        self.assertLess(lo5, 0.5)
        self.assertGreater(hi5, 0.5)
        self.assertAlmostEqual(lo5 + hi5, 1.0, places=12)
        self.assertAlmostEqual(0.5 - lo5, hi5 - 0.5, places=12)
        self.assertGreater(lo5, 0.0)
        self.assertLess(hi5, 1.0)

        # z == 0 collapses to point estimate k / n
        self.assertEqual(wilson_interval(3, 10, z=0.0), (0.3, 0.3))

    def test_rejects_invalid_inputs(self) -> None:
        bad_calls = [
            (True, 10, 1.96),
            (False, 10, 1.96),
            (1, True, 1.96),
            (-1, 10, 1.96),
            (11, 10, 1.96),
            (0, 0, 1.96),
            (0, -5, 1.96),
            (5, 10, -1.0),
            (5, 10, float("nan")),
            (5, 10, True),
        ]
        for k, n, z in bad_calls:
            with self.subTest(k=k, n=n, z=z):
                with self.assertRaises(ValueError):
                    wilson_interval(k, n, z=z)  # type: ignore[arg-type]


if __name__ == "__main__":
    unittest.main()
