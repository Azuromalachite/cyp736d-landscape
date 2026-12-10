"""Independent small oracles for the migrated sequence contracts."""
import tempfile
import unittest
from pathlib import Path

from cyp_landscape.sequence import (
    MIN_R02_COLUMNS, MIN_R02_RESIDUES, AlignmentPolicy, align_global,
    aligned_metrics, file_sha, map_aligned_position, nw_blosum62, read_fasta,
    sequence_sha256, write_fasta,
)
from cyp_landscape.registry import dedup


class SequenceTests(unittest.TestCase):
    def test_fasta_policy_and_aliases(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "input.faa"
            p.write_bytes(b">first full header\naaa*\n>second distinct locus\nAAA\n>third\nCCC\n")
            rows = read_fasta(p)
            self.assertEqual(rows, [("first", "AAA"), ("second", "AAA"), ("third", "CCC")])
            reps, aliases = dedup(rows)
            self.assertEqual(reps, [("first", "AAA"), ("third", "CCC")])
            self.assertEqual(aliases, {"first": ["first", "second"], "third": ["third"]})
            out = Path(td) / "out.faa"
            write_fasta(out, reps)
            self.assertEqual(out.read_bytes(), b">first\nAAA\n>third\nCCC\n")
            self.assertEqual(read_fasta(out), reps)

    def test_sha_exact(self):
        self.assertEqual(sequence_sha256("AAA"),
                         "cb1ad2119d8fafb69566510ee712661f9f14b83385006ef92aec47f523a38358")
        self.assertNotEqual(sequence_sha256("aaa"), sequence_sha256("AAA"))
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "raw"
            p.write_bytes(b"AAA")
            self.assertEqual(file_sha(p), sequence_sha256("AAA"))
            p.write_bytes(b"AAA\n")
            self.assertNotEqual(file_sha(p), sequence_sha256("AAA"))

    def test_planted_invalid_fasta(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "bad.faa"
            for data in (b"AAA\n>a\nCCC\n", b">a\nAA-A\n",
                         b">a\nAAA\n>a\nCCC\n", b">a\n", b""):
                with self.subTest(data=data):
                    p.write_bytes(data)
                    with self.assertRaises(ValueError):
                        read_fasta(p)

    def test_gap_denominators_and_coverage(self):
        # A matches A, C is deleted, D mismatches E, F matches F.
        m = aligned_metrics("ACDF", "A-EF")
        self.assertEqual((m["matches"], m["ungapped_pairs"], m["alignment_columns"]), (2, 3, 4))
        self.assertAlmostEqual(m["identity_residues"], 2 / 3)
        self.assertEqual(m["identity_columns"], 0.5)
        self.assertEqual((m["coverage1"], m["coverage2"]), (0.75, 1.0))
        self.assertIsNone(aligned_metrics("", "")["identity_columns"])
        with self.assertRaises(ValueError):
            aligned_metrics("A-", "A-")
        with self.assertRaises(ValueError):
            aligned_metrics("AA", "A")

    def test_legacy_gotoh_independent_oracle(self):
        # BLOSUM62 W-W=11, C-C=9, gap open=-11, extension=-1.
        # WAAAC vs WC: three-residue internal gap => score 7.
        x = nw_blosum62("WAAAC", "WC")
        self.assertEqual((x["score"], x["aln1"], x["aln2"]), (7, "WAAAC", "W---C"))
        self.assertEqual((x["aligned_cols"], x["alignment_len"], x["matches"]), (2, 5, 2))
        self.assertEqual((x["col_identity_pct"], x["global_identity_pct"]), (100.0, 40.0))
        self.assertEqual(nw_blosum62("W", "AW")["score"], 0)
        self.assertEqual(nw_blosum62("X", "X")["score"], -1)
        self.assertEqual(align_global("WAAAC", "WC", policy=MIN_R02_RESIDUES)["identity"], 1)
        self.assertEqual(align_global("WAAAC", "WC", policy=MIN_R02_COLUMNS)["identity"], 0.4)

    def test_unsupported_policy_and_deleted_landmark(self):
        other = AlignmentPolicy("biopython", "BLOSUM62", -10, -0.5, "penalized", "ungapped_pairs")
        with self.assertRaises(ValueError):
            align_global("WC", "WC", policy=other)
        # Upstream ELKR must not replace a deleted mapped K-helix EXXR.
        self.assertIsNone(map_aligned_position("ELKRAETLR", "ELKRA----", 6))
        self.assertEqual(map_aligned_position("AC-DF", "A-TDF", 3), (3, "D"))
        with self.assertRaises(ValueError):
            map_aligned_position("AC", "AC", 3)


if __name__ == "__main__":
    unittest.main()
