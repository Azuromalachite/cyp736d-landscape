#!/usr/bin/env python3
"""Summarize only the committed MMseqs2 top-300 table (dynamic header parsing)."""

import argparse
import json
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def summarize(path: Path) -> dict:
    rows = []
    col_idx = None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("| Target ID"):
            headers = [h.strip().lower() for h in line.strip().strip("|").split("|")]
            col_idx = {
                "target": next(i for i, h in enumerate(headers) if "target" in h),
                "cov": next(i for i, h in enumerate(headers) if "cov" in h),
                "ev": next(i for i, h in enumerate(headers) if "e-value" in h or "evalue" in h),
                "ident": next(i for i, h in enumerate(headers) if "identity" in h),
                "alen": next(i for i, h in enumerate(headers) if "len" in h),
            }
            continue
        if line.startswith("| UniRef100_"):
            cells = [s.strip() for s in line.strip().strip("|").split("|")]
            if col_idx is not None:
                acc = cells[col_idx["target"]]
                cov = float(cells[col_idx["cov"]].rstrip("%"))
                ev = float(cells[col_idx["ev"]])
                identity = float(cells[col_idx["ident"]].rstrip("%"))
                length = int(cells[col_idx["alen"]])
            else:
                acc, cov_s, ev_s, id_s, len_s = cells[:5]
                cov, ev, identity, length = float(cov_s.rstrip("%")), float(ev_s), float(id_s.rstrip("%")), int(len_s)
            rows.append((acc, cov, ev, identity, length))
    if not rows:
        raise ValueError("no hit rows")
    ids = [r[3] for r in rows]
    coverage = [r[1] for r in rows]
    return {
        "scope": "committed excerpt only; not full 6947-hit output",
        "n": len(rows),
        "unique_target_ids": len({r[0] for r in rows}),
        "identity_min_pct": min(ids),
        "identity_median_pct": statistics.median(ids),
        "identity_max_pct": max(ids),
        "coverage_min_pct": min(coverage),
        "coverage_ge90": sum(x >= 90 for x in coverage),
        "identity_ge45": sum(x >= 45 for x in ids),
        "identity_ge47": sum(x >= 47 for x in ids),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--input", type=Path, default=ROOT / "MIN-R02/bcifs_mmseqs2.md")
    a = p.parse_args()
    result = summarize(a.input)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(result, indent=2))
