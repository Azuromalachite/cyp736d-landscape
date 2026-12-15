import importlib.util
import io
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "docs" / "readme_claim_audit_checks.py"

_spec = importlib.util.spec_from_file_location("readme_claim_audit_checks", SCRIPT)
mod = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mod)


class TestReadmeClaimAuditChecks(unittest.TestCase):
    def test_agrees_integers_and_signed(self):
        self.assertTrue(mod.agrees("136", 136))
        self.assertTrue(mod.agrees("-5", -5))
        self.assertTrue(mod.agrees("+11", 11))
        self.assertFalse(mod.agrees("136.0", 136))
        self.assertFalse(mod.agrees("1", True))
        self.assertFalse(mod.agrees("0", False))

    def test_agrees_floats_and_precision_floor(self):
        self.assertTrue(mod.agrees("1.26", 1.256))
        self.assertFalse(mod.agrees("1.27", 1.256))
        self.assertTrue(mod.agrees("-0.008", -0.0081))
        self.assertTrue(mod.agrees("17", 17.0))
        # Dropping all decimal places on non-integer floats must fail.
        self.assertFalse(mod.agrees("2", 2.342))
        self.assertFalse(mod.agrees("1", 0.975))
        self.assertFalse(mod.agrees("0", -0.008))

    def test_readme_text_normalization_and_line_numbers(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "README.md"
            p.write_text(
                "1. **Title** with `code` and [a wrapped\n"
                "link](https://example.org/foo).\n"
                "Value is −2.33° and 1,234.\n",
                encoding="utf-8",
            )
            text, line_of = mod.readme_text(p)
            self.assertIn("Title with code and [a wrapped link].", text)
            self.assertNotIn("https://example.org", text)
            idx = text.index("1,234")
            self.assertEqual(line_of[idx], 3)

    def test_each_placeholder_expansion(self):
        rows = mod.each("a # and b # and c #", "L1", None, "L3")
        self.assertEqual(
            rows,
            [("L1", "a {} and b # and c #"), ("L3", "a # and b # and c {}")],
        )
        with self.assertRaises(AssertionError):
            mod.each("a # and b #", "L1")

    def test_readme_claims_pass_fail_ascii_minus_and_ambiguity(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "README.md"
            p.write_text(
                "Median shift is -0.008 Å across 11 enzymes.\n"
                "Repeated box: 5 items. Repeated box: 5 items.\n"
                "Top hit -11.16% global outliers.\n",
                encoding="utf-8",
            )
            derived = {
                "shift": -0.008,
                "n": 11,
                "rep": 5,
                "outliers": 11.16,
            }
            claims = [
                ("shift", "Median shift is {} Å across # enzymes."),
                ("n", "Median shift is # Å across {} enzymes."),
                ("rep", "Repeated box: {} items."),
                ("outliers", "{}% global outliers."),
                ("missing_key", "Does not matter {}"),
                ("n", "Sentence that does not exist {}"),
            ]
            failed = []
            buf = io.StringIO()
            with redirect_stdout(buf):
                mod.readme_claims(p, derived=derived, claims=claims, failed=failed)
            out = buf.getvalue()
            # ASCII minus parses properly and matches -0.008.
            self.assertIn("ok   README line 1 states -0.008: shift", out)
            self.assertIn("ok   README line 1 states 11: n", out)
            # Duplicate excerpt fails instead of silently matching twice.
            self.assertIn("README ambiguous: rep", failed)
            # Leading ASCII minus (-11.16) is captured and fails against +11.16.
            self.assertIn("README: outliers", failed)
            self.assertIn("README mapping: missing_key", failed)
            self.assertIn("README: n", failed)

    def test_cli_parse_args_and_missing_file(self):
        args = mod.parse_args(["--readme=custom.md"])
        self.assertEqual(args.readme, Path("custom.md"))
        res = subprocess.run(
            [sys.executable, str(SCRIPT), "--readme", str(ROOT / "DOES_NOT_EXIST.md")],
            capture_output=True,
            text=True,
            encoding="utf-8",
        )
        self.assertEqual(res.returncode, 1)
        self.assertIn("README file not found", res.stdout)


if __name__ == "__main__":
    unittest.main()
