"""CPU challenges for protocol identity and drift rejection."""
import json
import unittest
from pathlib import Path
from unittest.mock import patch

import benchmark as b
import protocol_freeze as pf
import test_benchmark as fixtures


class FreezeTests(unittest.TestCase):
    def setUp(self):
        self.fixture = fixtures.Audit()
        self.fixture.setUp()
        self.record = self.fixture.checked
        self.data = self.fixture.data
        self.pin = b.check_preflight(self.record, self.data)

    def test_pins_and_schedule(self):
        protocol = self.record["protocol"]
        self.assertEqual(len(protocol["slots"]), 64)
        self.assertEqual([row[2] for row in protocol["slots"][:8]],
                         [b.ARMS[i] for i in (0,1,1,0,1,0,0,1)])
        self.assertEqual(len(protocol["implementation_sha256"]), len(pf.FILES))
        self.assertEqual(len(protocol["revision"]), 40)
        self.assertEqual(b.check_preflight(json.loads(json.dumps(self.record)), self.data), self.pin)

    def test_mutations(self):
        for module, key, value in (
                (b, "SEEDS", (201,202,203,204)), (b, "ARMS", b.ARMS[::-1]),
                (b, "SHIFT_MA", 500), (pf, "SYSTEMATIC_MA", 200),
                (pf, "MAX_FE", 12.0), (pf, "HEM_HEAVY_ATOMS", 40),
                (pf, "MIN_PROTEIN_RESIDUES", 100),
                (pf, "CLASH_A", 1.5), (pf, "CIP_MIN", 0.5),
                (pf, "RMS_A", 2), (pf, "PEAK_A", 4), (b.pc, "SWAP", {})):
            with self.subTest(key=key), patch.object(module, key, value):
                changed = dict(self.record, protocol=b.protocol(self.data))
                self.assertNotEqual(b.check_preflight(changed, self.data), self.pin)
                with self.assertRaisesRegex(ValueError, "protocol drift"):
                    self.fixture.score()

    def test_revision(self):
        revised = dict(pf.source(), revision="0"*40)
        with patch.object(pf, "source", return_value=revised):
            with self.assertRaisesRegex(ValueError, "protocol drift"):
                self.fixture.score()

    def test_uncommitted_implementation(self):
        # Model a one-file edit in memory, leaving the checkout untouched.
        read = Path.read_bytes
        def altered(path):
            return read(path) + (b"# drift" if path.name == "benchmark.py" else b"")
        with patch.object(Path, "read_bytes", altered):
            with self.assertRaisesRegex(ValueError, "differs from HEAD"):
                pf.source()

    def test_score_revision_veto(self):
        for row in self.fixture.rows:
            if row["arm"] == "candidate" and row["seed"] == 101:
                row["metrics"]["fe_sg_A"] += 0.25
        self.assertTrue(self.fixture.score()["review_required"])
        with patch.object(b, "SHIFT_MA", 500):
            with self.assertRaisesRegex(ValueError, "protocol drift"):
                self.fixture.score()
