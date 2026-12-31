"""Self-contained stdlib unit and oracle tests for cyp_landscape.provenance.

Uses only temporary fixtures with zero repository-data dependencies so it runs
cleanly inside isolated mutation sandboxes (`tools/check_mutants.py`).
"""

from __future__ import annotations

import hashlib
import itertools
import math
import tempfile
import unittest
from pathlib import Path

from cyp_landscape.provenance import (
    exact_rarefaction,
    label_diversity,
    sha256_bytes,
    sha256_file,
    verify_file_digests,
    write_json_lf,
)


def _brute_force_rarefaction(counts: list[int], n: int) -> tuple[float, float]:
    """Exact combinatorial oracle over all C(N, n) uniform samples without replacement."""
    population: list[int] = []
    for cat_id, count in enumerate(counts):
        population.extend([cat_id] * count)
    distinct_counts = [len(set(sample)) for sample in itertools.combinations(population, n)]
    m = len(distinct_counts)
    mean = sum(distinct_counts) / m
    var = sum((x - mean) ** 2 for x in distinct_counts) / m
    return mean, var


class ProvenanceHashingAndJsonTests(unittest.TestCase):
    def test_sha256_bytes_and_file(self) -> None:
        self.assertEqual(
            sha256_bytes(b"abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
        )
        with self.assertRaises(TypeError):
            sha256_bytes("abc")  # type: ignore[arg-type]

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            sample = root / "sample.bin"
            payload = b"alpha\nbeta\n"
            sample.write_bytes(payload)
            self.assertEqual(sha256_file(sample), sha256_bytes(payload))
            with self.assertRaises(ValueError):
                sha256_file(root / "missing.bin")

    def test_write_json_lf_canonical_and_fail_closed(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            p1 = root / "sub" / "first.json"
            p2 = root / "sub" / "second.json"
            d1 = write_json_lf(p1, {"z": 1, "a": "caf\u00e9", "m": [True, None, 2.5]})
            d2 = write_json_lf(p2, {"a": "caf\u00e9", "m": [True, None, 2.5], "z": 1})

            raw1 = p1.read_bytes()
            raw2 = p2.read_bytes()
            self.assertEqual(raw1, raw2)
            self.assertEqual(d1, d2)
            self.assertNotIn(b"\r", raw1)
            self.assertTrue(raw1.endswith(b"\n"))
            self.assertEqual(d1, hashlib.sha256(raw1).hexdigest())
            self.assertEqual(d1, sha256_file(p1))

            decoded = raw1.decode("utf-8")
            self.assertLess(decoded.index('"a"'), decoded.index('"m"'))
            self.assertLess(decoded.index('"m"'), decoded.index('"z"'))
            self.assertIn("caf\u00e9", decoded)

            with self.assertRaises(ValueError):
                write_json_lf(root / "nan.json", {"bad": float("nan")})
            with self.assertRaises(ValueError):
                write_json_lf(root / "inf.json", {"bad": float("inf")})

    def test_verify_file_digests_fail_closed(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            f1 = root / "a.txt"
            f2 = root / "nested" / "b.txt"
            f2.parent.mkdir(parents=True, exist_ok=True)
            f1.write_bytes(b"hello\n")
            f2.write_bytes(b"world\n")

            digests = {
                "a.txt": sha256_file(f1),
                "nested/b.txt": sha256_file(f2).upper(),
            }
            verify_file_digests(root, digests)

            with self.assertRaises(ValueError):
                verify_file_digests(root, {**digests, "ghost.txt": "0" * 64})

            f1.write_bytes(b"hello!\n")
            with self.assertRaises(ValueError):
                verify_file_digests(root, digests)

            with self.assertRaises(ValueError):
                verify_file_digests(root, {"nested/b.txt": "not-a-hex-digest"})
            with self.assertRaises(ValueError):
                verify_file_digests(root, {"": "0" * 64})
            with self.assertRaises(ValueError):
                verify_file_digests(root, ["a.txt"])  # type: ignore[arg-type]


class RarefactionAndDiversityTests(unittest.TestCase):
    def test_exact_rarefaction_matches_combinatorial_oracle(self) -> None:
        populations = [
            [1],
            [4],
            [1, 1, 1, 1, 1],
            [3, 2, 1, 1],
            [4, 2, 2, 1, 1],
            [5, 3, 2, 2],
        ]
        for counts in populations:
            total = sum(counts)
            for n in range(0, total + 1):
                with self.subTest(counts=counts, n=n):
                    got_mean, got_var = exact_rarefaction(counts, n)
                    want_mean, want_var = _brute_force_rarefaction(counts, n)
                    self.assertAlmostEqual(got_mean, want_mean, places=12)
                    self.assertAlmostEqual(got_var, want_var, places=12)
                    self.assertGreaterEqual(got_var, 0.0)

        self.assertEqual(exact_rarefaction([], 0), (0.0, 0.0))

    def test_exact_rarefaction_rejects_invalid_inputs(self) -> None:
        bad_calls = [
            ([True, 2], 1),
            ([False, 2], 1),
            ([2, 3], True),
            ([2, 3], False),
            ([0, 3], 1),
            ([-1, 3], 1),
            ([2.5, 3], 1),
            ([2, 3], -1),
            ([2, 3], 6),
            ([2, 3], 1.5),
            ([], 1),
        ]
        for counts, n in bad_calls:
            with self.subTest(counts=counts, n=n):
                with self.assertRaises(ValueError):
                    exact_rarefaction(counts, n)  # type: ignore[arg-type]

    def test_label_diversity_and_tie_breaking(self) -> None:
        self.assertIsNone(label_diversity([]))

        single = label_diversity(["A", "A", "A"], draw_sizes=(1, 2, 3, 10))
        assert single is not None
        self.assertEqual(single["n"], 3)
        self.assertEqual(single["distinct"], 1)
        self.assertAlmostEqual(single["hhi"], 1.0, places=12)
        self.assertAlmostEqual(single["inverse_simpson"], 1.0, places=12)
        self.assertEqual(sorted(single["rarefaction"].keys()), ["1", "2", "3"])
        self.assertEqual(single["tied_at_sixth"], [])

        labels = (
            ["Zeta"] * 6
            + ["Eta"] * 5
            + ["Delta"] * 4
            + ["Gamma"] * 4
            + ["Beta"] * 3
            + ["Prunus"] * 2
            + ["Momordica"] * 2
            + ["Aloe"] * 2
        )
        div = label_diversity(labels, draw_sizes=(5, 10, 50))
        assert div is not None
        self.assertEqual(div["n"], len(labels))
        self.assertEqual(div["distinct"], 8)
        expected_hhi = sum((c / 28.0) ** 2 for c in (6, 5, 4, 4, 3, 2, 2, 2))
        self.assertAlmostEqual(div["hhi"], expected_hhi, places=12)
        self.assertAlmostEqual(div["inverse_simpson"], 1.0 / expected_hhi, places=12)
        self.assertEqual(
            [row["label"] for row in div["largest_six"]],
            ["Zeta", "Eta", "Delta", "Gamma", "Beta", "Aloe"],
        )
        self.assertEqual(div["tied_at_sixth"], ["Aloe", "Momordica", "Prunus"])
        self.assertEqual(set(div["rarefaction"].keys()), {"5", "10"})
        for entry in div["rarefaction"].values():
            self.assertAlmostEqual(entry["sd"], math.sqrt(entry["variance"]), places=12)

        with self.assertRaises(ValueError):
            label_diversity([""])
        with self.assertRaises(ValueError):
            label_diversity(["A"], draw_sizes=(-1,))
        with self.assertRaises(ValueError):
            label_diversity(["A"], draw_sizes=(True,))  # type: ignore[arg-type]


if __name__ == "__main__":
    unittest.main()
