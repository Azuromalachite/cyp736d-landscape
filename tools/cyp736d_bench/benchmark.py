"""Offline, paired Boltz-2 benchmark for the CYP736D ternary panel."""
import argparse
import hashlib
import json
import math
import re
from pathlib import Path
from statistics import median

SOURCE = Path(__file__).resolve().parents[2] / "COFOLD/boltz21_8panel_summary.json"
DIGEST = "9948b0d495d80fbc1ced5561a8a59be69905849e452a33e8c4e3a3a8ec136183"
ARMS = ("reference", "candidate")
SEEDS = (101, 102, 103, 104)


def panel():
    data = json.loads(SOURCE.read_text(encoding="utf-8"))
    if hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest() != DIGEST:
        raise ValueError("panel changed: review and version the benchmark")
    return {x["key"]: x for x in data}


def baseline(data):
    return {"evidence_tier": "M2", "local_comparison": "pending", "cases": {
        k: [x["expected_cip"], x["pose"]["cip_3D"], x["pose"]["closest_atom_to_Fe"],
            x["pose"]["C3_to_Fe_A"], x["pose"]["C2_to_Fe_A"], x["fe_sg_A"],
            x["pose"]["clashes_lt2A"]] for k, x in data.items()}}


def plan(data):
    for k in data:
        for i, seed in enumerate(SEEDS):
            for arm in (ARMS if i in (0, 3) else ARMS[::-1]):
                yield dict(case=k, seed=seed, arm=arm, input_sha256=None,
                           build_sha256=None, status=None, elapsed_s=None, metrics=None)


def positive(v):
    return type(v) in (float, int) and math.isfinite(v) and v > 0


def decision(m, case):
    if not all(positive(m[f]) for f in ("C3_to_Fe_A", "C2_to_Fe_A", "fe_sg_A")):
        raise ValueError("bad distance")
    if type(m["clashes_lt2A"]) is not int or m["clashes_lt2A"] < 0:
        raise ValueError("bad clash count")
    atom = m["closest_atom_to_Fe"]
    if not isinstance(atom, str) or not re.fullmatch("[CO][0-9]+[p']?", atom):
        raise ValueError("bad atom label")
    if m["cip_3D"] not in ("S", "R", "unassigned"):
        raise ValueError("bad CIP")
    if (m["cip_3D"] != case["expected_cip"] or m["clashes_lt2A"]
            or m["axial_cys"] != case["axial_cys"]):
        return "qc_hold"
    gap = m["C3_to_Fe_A"] - m["C2_to_Fe_A"]
    if (atom == "C3" and gap > 0) or (atom == "C2" and gap < 0):
        raise ValueError("inconsistent nearest atom")
    if atom in ("C2", "C3"):
        return "C2/C3"
    return atom


def score(rows, data):
    schedule = list(plan(data))
    if len(rows) != len(schedule):
        raise ValueError("retain all attempts, including failures")
    builds, inputs, pairs = {}, {}, {}
    for expected, row in zip(schedule, rows):
        k, s, a = (row[f] for f in ("case", "seed", "arm"))
        if (k, s, a) != tuple(expected[f] for f in ("case", "seed", "arm")):
            raise ValueError("schedule mismatch")
        for field, index, registry in (("input_sha256", k, inputs),
                                       ("build_sha256", a, builds)):
            h = row[field]
            if not isinstance(h, str) or not re.fullmatch("[0-9a-f]{64}", h) or registry.setdefault(index, h) != h:
                raise ValueError(field)
        if not positive(row["elapsed_s"]):
            raise ValueError("elapsed_s")
        if row["status"] == "completed":
            label = decision(row["metrics"], data[k])
        elif row["status"] in ("failed", "timed_out", "oom") and row["metrics"] is None:
            label = "failure"
        else:
            raise ValueError("bad attempt")
        pairs.setdefault((k, s), {})[a] = (row, label)
    if len(set(builds.values())) != 2 or len(set(inputs.values())) != len(data):
        raise ValueError("expected distinct builds and case manifests")
    result = {}
    for k in data:
        ratios, exact, broad, changes, holds = [], [], [], [], []
        for s in SEEDS:
            (r, x), (c, y) = (pairs[k, s][a] for a in ARMS)
            if "failure" in (x, y):
                holds.append([s, r["status"], c["status"]])
                continue
            ratios.append(r["elapsed_s"] / c["elapsed_s"])
            if "qc_hold" in (x, y):
                holds.append([s, x, y])
                continue
            m, n = r["metrics"], c["metrics"]
            exact.append(m["closest_atom_to_Fe"] == n["closest_atom_to_Fe"])
            broad.append(x == y)
            changes.append([s, x, y, *[round(n[f] - m[f], 5) for f in
                                       ("C3_to_Fe_A", "C2_to_Fe_A", "fe_sg_A")]])
        result[k] = dict(completed_pairs=len(ratios),
                         median_speedup=median(ratios) if ratios else None,
                         eligible=len(broad), exact=sum(exact), broad=sum(broad),
                         holds=holds, paired_changes=changes)
    speeds = [v["median_speedup"] for v in result.values()]
    complete = all(v["completed_pairs"] == len(SEEDS) for v in result.values())
    return dict(evidence_tier="M2", cases=result,
                median_case_speedup=median(speeds) if complete else None,
                all_pairs_same_class=all(v["broad"] == len(SEEDS) for v in result.values()),
                failures={a: sum(r["status"] != "completed" for r in rows if r["arm"] == a)
                          for a in ARMS})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--plan", action="store_true")
    options.add_argument("--score", type=Path)
    args = parser.parse_args()
    data = panel()
    if args.score:
        output = score(json.loads(args.score.read_text(encoding="utf-8")), data)
    elif args.plan:
        output = list(plan(data))
    else:
        output = baseline(data)
    print(json.dumps(output, indent=2, allow_nan=False))
