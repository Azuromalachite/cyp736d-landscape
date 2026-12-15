"""Schema-driven unit tests for contracts/studies.json, schemas/*.json, and tools/mutants.tsv."""

from __future__ import annotations

import csv
import json
import re
import unittest
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]


def _matches_type(val: Any, expected: str) -> bool:
    if expected == "null":
        return val is None
    if expected == "boolean":
        return isinstance(val, bool)
    if expected == "integer":
        return isinstance(val, int) and not isinstance(val, bool)
    if expected == "number":
        return isinstance(val, (int, float)) and not isinstance(val, bool)
    if expected == "string":
        return isinstance(val, str)
    if expected == "array":
        return isinstance(val, list)
    if expected == "object":
        return isinstance(val, dict)
    raise ValueError(f"unsupported JSON Schema type: {expected!r}")


def validate_against_schema(instance: Any, schema: dict[str, Any], path: str = "$") -> list[str]:
    """Recursive stdlib validator for the Draft 2020-12 JSON Schema subset used in schemas/."""
    errs: list[str] = []

    if "type" in schema:
        t = schema["type"]
        allowed = t if isinstance(t, list) else [t]
        if not any(_matches_type(instance, name) for name in allowed):
            errs.append(f"{path}: expected type {allowed}, got {type(instance).__name__}")
            return errs

    if "const" in schema:
        c = schema["const"]
        if type(instance) is not type(c) or instance != c:
            errs.append(f"{path}: expected const {c!r}, got {instance!r}")

    if "enum" in schema:
        if not any(type(instance) is type(e) and instance == e for e in schema["enum"]):
            errs.append(f"{path}: {instance!r} not in enum {schema['enum']!r}")

    if isinstance(instance, str):
        if "minLength" in schema and len(instance) < schema["minLength"]:
            errs.append(f"{path}: length {len(instance)} < minLength {schema['minLength']}")
        if "pattern" in schema and re.search(schema["pattern"], instance) is None:
            errs.append(f"{path}: {instance!r} does not match pattern {schema['pattern']!r}")

    if isinstance(instance, (int, float)) and not isinstance(instance, bool):
        if "minimum" in schema and instance < schema["minimum"]:
            errs.append(f"{path}: {instance} < minimum {schema['minimum']}")
        if "maximum" in schema and instance > schema["maximum"]:
            errs.append(f"{path}: {instance} > maximum {schema['maximum']}")

    if isinstance(instance, list):
        if "minItems" in schema and len(instance) < schema["minItems"]:
            errs.append(f"{path}: len {len(instance)} < minItems {schema['minItems']}")
        if "items" in schema and isinstance(schema["items"], dict):
            for idx, item in enumerate(instance):
                errs.extend(validate_against_schema(item, schema["items"], f"{path}[{idx}]"))

    if isinstance(instance, dict):
        if "minProperties" in schema and len(instance) < schema["minProperties"]:
            errs.append(f"{path}: len {len(instance)} < minProperties {schema['minProperties']}")
        for req in schema.get("required", []):
            if req not in instance:
                errs.append(f"{path}: missing required key {req!r}")
        props = schema.get("properties", {})
        addl = schema.get("additionalProperties", True)
        for k, v in instance.items():
            if k in props:
                errs.extend(validate_against_schema(v, props[k], f"{path}.{k}"))
            elif addl is False:
                errs.append(f"{path}: unexpected additional property {k!r}")
            elif isinstance(addl, dict):
                errs.extend(validate_against_schema(v, addl, f"{path}.{k}"))

    if "if" in schema and "then" in schema:
        if not validate_against_schema(instance, schema["if"], path):
            errs.extend(validate_against_schema(instance, schema["then"], path))

    return errs


class ContractsAndSchemasTests(unittest.TestCase):
    def test_studies_registry_valid(self) -> None:
        doc = json.loads((REPO / "contracts" / "studies.json").read_text(encoding="utf-8"))
        self.assertEqual(type(doc["schema_version"]), int)
        self.assertEqual(doc["schema_version"], 1)
        self.assertEqual(len(doc["studies"]), 18)
        ids = [s["id"] for s in doc["studies"]]
        self.assertEqual(len(ids), len(set(ids)))

    def test_receipt_schema_accepts_valid_and_rejects_defects(self) -> None:
        schema = json.loads((REPO / "schemas" / "receipt.schema.json").read_text(encoding="utf-8"))
        valid = {
            "schema_version": 1,
            "run_id": "min-r02-replay-20261215",
            "study_id": "MIN-R02",
            "operation": "sequence_alignment",
            "evidence_tier": "H",
            "secondary_evidence_tiers": ["E2"],
            "status": "completed",
            "started_utc": "2026-12-15T12:00:00Z",
            "command": "python3 MIN-R02/analyze_cyp736_boundary.py",
            "seed": 42,
            "config_sha256": "d" * 64,
            "software": {
                "repo_commit": "a" * 40,
                "repo_dirty": False,
                "python": "3.11.9rc1",
                "external_tools": {"hmmsearch": "3.4"},
            },
            "policy": {"matrix": "BLOSUM62", "gap_open": -11, "gap_extend": -1, "denominator": "ungapped_pairs"},
            "inputs": [{"name": "MIN-R01/min_r01_curated_seeds.fasta", "sha256": "b" * 64}],
            "outputs": [{"path": "MIN-R02/cyp736_boundary_audit.json", "sha256": "c" * 64, "row_count": 4}],
            "counts": {"attempted": 4, "completed": 4, "failed": 0, "excluded": 0},
        }
        self.assertEqual(validate_against_schema(valid, schema), [])

        bad_cases = [
            dict(valid, schema_version=True),
            dict(valid, evidence_tier="BOGUS"),
            dict(valid, policy={}),
            dict(valid, inputs=[]),
            dict(valid, inputs=[{"name": "x", "sha256": "short"}]),
            dict(valid, outputs=[{"path": "x", "sha256": "c" * 64, "row_count": -1}]),
            dict(valid, counts={"attempted": True}),
            dict(valid, software=dict(valid["software"], python="3.11 banana")),
            dict(valid, non_claim=""),
        ]
        for case in bad_cases:
            self.assertTrue(validate_against_schema(case, schema), f"expected failure for {case}")

    def test_source_manifest_schema_handles_null_http_and_defects(self) -> None:
        schema = json.loads((REPO / "schemas" / "source_manifest.schema.json").read_text(encoding="utf-8"))
        valid_ok = {
            "schema_version": 1,
            "source_id": "iris-tsa-ggpc01-20261210",
            "provider": "NCBI",
            "endpoint": "https://sra-download.ncbi.nlm.nih.gov/traces/wgs03/wgs_aux/GG/PC/GGPC01/GGPC01.1.fsa_nt.gz",
            "query_scope": "txid26378[ORGN]",
            "retrieved_utc": "2026-12-10T19:54:55Z",
            "http_status": 200,
            "outcome": "ok",
            "hitlist_cap": 500,
            "returned_records": 42,
            "payload_sha256": "e" * 64,
        }
        self.assertEqual(validate_against_schema(valid_ok, schema), [])

        # Network timeouts / unavailable endpoints may legitimately have null http_status
        valid_timeout = dict(valid_ok, outcome="timed_out", http_status=None)
        self.assertEqual(validate_against_schema(valid_timeout, schema), [])

        # Successful / empty / capped outcomes MUST record an integer HTTP status
        bad_ok_null = dict(valid_ok, outcome="ok", http_status=None)
        self.assertTrue(validate_against_schema(bad_ok_null, schema))

        bad_cases = [
            dict(valid_ok, schema_version=True),
            dict(valid_ok, http_status=999),
            dict(valid_ok, outcome="unknown"),
            dict(valid_ok, source_id="bad id with spaces"),
            dict(valid_ok, hitlist_cap=0),
            dict(valid_ok, payload_sha256="not-a-sha"),
        ]
        for case in bad_cases:
            self.assertTrue(validate_against_schema(case, schema), f"expected failure for {case}")

    def test_mutants_tsv_well_formed(self) -> None:
        with (REPO / "tools" / "mutants.tsv").open(encoding="utf-8", newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertGreaterEqual(len(rows), 15)
        for r in rows:
            self.assertTrue((REPO / r["file"]).is_file(), f"missing target {r['file']}")
            self.assertTrue((REPO / r["test_file"]).is_file(), f"missing test {r['test_file']}")


if __name__ == "__main__":
    unittest.main()
