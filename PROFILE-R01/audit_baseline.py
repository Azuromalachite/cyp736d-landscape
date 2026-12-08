#!/usr/bin/env python3
"""Summarize only the committed MMseqs2 top-300 table."""
import argparse
import json
import statistics
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
def summarize(path):
    rows = []
    for line in path.read_text().splitlines():
        if line.startswith("| UniRef100_"):
            acc, cov, ev, identity, length = [s.strip() for s in line.split("|")[1:-1]]
            rows.append((acc, float(cov.rstrip("%")), float(ev), float(identity.rstrip("%")), int(length)))
    if not rows:
        raise ValueError("no hit rows")
    ids = [r[3] for r in rows]
    coverage = [r[1] for r in rows]
    return {"scope": "committed excerpt only; not full 6947-hit output",
            "n": len(rows), "unique_target_ids": len({r[0] for r in rows}),
            "identity_min_pct": min(ids), "identity_median_pct": statistics.median(ids),
            "identity_max_pct": max(ids), "coverage_min_pct": min(coverage),
            "coverage_ge90": sum(x >= 90 for x in coverage),
            "identity_ge45": sum(x >= 45 for x in ids),
            "identity_ge47": sum(x >= 47 for x in ids)}
if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    result = summarize(ROOT / "MIN-R02/bcifs_mmseqs2.md")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))
