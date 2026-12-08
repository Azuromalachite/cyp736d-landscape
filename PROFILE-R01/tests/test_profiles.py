import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location(name, HERE / (name + ".py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


r = load("run_profiles")
b = load("audit_baseline")


class ProfileTests(unittest.TestCase):
    def test_baseline(self):
        self.assertEqual(
            b.summarize(b.ROOT / "MIN-R02/bcifs_mmseqs2.md"),
            json.loads((HERE / "baseline_observed.json").read_text(encoding="utf-8")),
        )

    def test_controls(self):
        anchor = r.read_fasta(r.ANCHOR)[0]
        d, n, aliases = r.prepare_seeds([anchor], r.default_controls(), anchor)
        self.assertEqual(len(d), 1)
        self.assertEqual(len(n), 4)
        self.assertEqual(sum(len(x) for x in aliases.values()), 5)

    def test_leakage(self):
        with self.assertRaises(ValueError):
            r.prepare_seeds([("a", "AAA")], [("b", "AAA"), ("c", "CCC")], ("a", "AAA"))

    def test_too_few_controls(self):
        with self.assertRaises(ValueError):
            r.prepare_seeds([("a", "AAA")], [("b", "BBB")], ("a", "AAA"))

    def test_alias(self):
        rows, aliases = r.dedup([("a", "AAA"), ("b", "AAA"), ("c", "CCC")])
        self.assertEqual(rows, [("a", "AAA"), ("c", "CCC")])
        self.assertEqual(aliases["a"], ["a", "b"])

    def test_missing_score_and_rounding(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            (p / "d").write_text("a - q - 1e-10 50.3 0 1e-10 50 0 1 1 1 1 1 1 1 1 desc\n", encoding="utf-8", newline="\n")
            (p / "n").write_text("# no hits\n", encoding="utf-8", newline="\n")
            (p / "f").write_text("# no hits\n", encoding="utf-8", newline="\n")
            r.compare_scores(p / "out", [("a", "AAA")], {"D": p / "d", "nonD": p / "n", "family": p / "f"})
            self.assertEqual((p / "out").read_text(encoding="utf-8").splitlines()[1].split("\t")[-1], "")

    def test_parse_tbl_malformed_and_unexpected_target(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            (p / "bad").write_text("too short row\n", encoding="utf-8", newline="\n")
            with self.assertRaises(ValueError):
                r.parse_tbl(p / "bad")
            (p / "d").write_text("ghost - q - 1e-10 50 0 1e-10 50 0 1 1 1 1 1 1 1 1 desc\n", encoding="utf-8", newline="\n")
            (p / "n").write_text("# no hits\n", encoding="utf-8", newline="\n")
            (p / "f").write_text("# no hits\n", encoding="utf-8", newline="\n")
            with self.assertRaises(ValueError):
                r.compare_scores(p / "out", [("a", "AAA")], {"D": p / "d", "nonD": p / "n", "family": p / "f"})

    def test_duplicate_ids(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "x"
            p.write_text(">a\nAAA\n>a\nCCC\n", encoding="utf-8", newline="\n")
            with self.assertRaises(ValueError):
                r.read_fasta(p)


if __name__ == "__main__":
    unittest.main()
