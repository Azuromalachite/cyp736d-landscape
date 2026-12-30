"""Offline, paired Boltz-2 benchmark for the CYP736D ternary panel."""
import argparse
import pose_checks as pc
import hashlib
import protocol_freeze as pf
import json
import math
import re
from pathlib import Path
from statistics import median

SOURCE = Path(__file__).resolve().parents[2] / "COFOLD/boltz21_8panel_summary.json"
DIGEST = "9948b0d495d80fbc1ced5561a8a59be69905849e452a33e8c4e3a3a8ec136183"
ARMS = ("reference", "candidate")
SEEDS = (101, 102, 103, 104)


WT = "bcifs_wt_hem_2s_nar"
SA = "sacyp736a107_hem_2s_nar"
ATOMS = ({f"C{i}" for i in range(2, 11)} | {f"C{i}p" for i in range(1, 7)}
         | {"O1", "O4", "O5", "O7", "O4p"})
DISTANCES = ("C3_to_Fe_A", "C2_to_Fe_A", "fe_sg_A")
# Pilot review triggers only. Compare integer milliangstroms at panel precision.
SHIFT_MA = 200


def read_json(path):
    def unique(pairs):
        out = dict(pairs)
        if len(out) != len(pairs):
            raise ValueError("duplicate JSON key")
        return out
    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique)


def nearest(distances):
    if (not isinstance(distances, dict) or set(distances) != ATOMS
            or not all(positive(v) for v in distances.values())):
        raise ValueError("expected 20 mapped ligand heavy atoms")
    first, second = sorted(distances, key=lambda k: (distances[k], k))[:2]
    return first, distances[second] - distances[first]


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
                           build_sha256=None, adapter_sha256=None, returncode=None,
                           status=None, elapsed_s=None, metrics=None)


def positive(v):
    return type(v) in (float, int) and math.isfinite(v) and v > 0


def decision(m, case):
    if not all(positive(m[f]) for f in ("C3_to_Fe_A", "C2_to_Fe_A", "fe_sg_A")):
        raise ValueError("bad distance")
    if type(m["clashes_lt2A"]) is not int or m["clashes_lt2A"] < 0:
        raise ValueError("bad clash count")
    atom = m["closest_atom_to_Fe"]
    distances = m["atom_to_Fe_A"]
    winner, gap = nearest(distances)
    if (atom not in ATOMS or distances[atom] != min(distances.values())
            or any(distances[a] != m[a + "_to_Fe_A"] for a in ("C2", "C3"))):
        raise ValueError("inconsistent nearest atom or distance")
    if m["cip_3D"] not in ("S", "R", "unassigned"):
        raise ValueError("bad CIP")
    if (m["cip_3D"] != case["expected_cip"] or m["clashes_lt2A"]
            or m["axial_cys"] != case["axial_cys"]):
        return "qc_hold"
    first = distances[winner]
    if gap <= pf.AMBIGUOUS_A:
        return "ambiguous"
    if not pf.SG_RANGE[0] <= m["fe_sg_A"] <= pf.SG_RANGE[1] or first < pf.MIN_FE:
        return "geometry_hold"
    return "C2/C3" if winner in ("C2", "C3") else winner


def validate_exit(row):
    rc = row["returncode"]
    if "launch_error" in row:
        raise ValueError("incomplete run after launch failure")
    invalid = row.get("invalid_metrics", False)
    if type(invalid) is not bool or (rc is not None and type(rc) is not int):
        raise ValueError("invalid exit metadata")
    if invalid and rc != 0:
        raise ValueError("invalid_metrics requires successful process exit")
    status = {None: "timed_out", 42: "oom", 0: "failed" if invalid else "completed"}
    if row["status"] != status.get(rc, "failed"):
        raise ValueError("status contradicts adapter exit")


def speed(logs):
    return math.exp(median(logs)) if logs else None


def sensitivity(logs):
    # Descriptive spread only. Four seeds do not support precise uncertainty limits.
    if len(logs) < 2:
        return None
    loo = [speed(logs[:i] + logs[i+1:]) for i in range(len(logs))]
    return dict(range=[math.exp(min(logs)), math.exp(max(logs))],
                leave_one_out=[min(loo), max(loo)])


def fingerprint(value):
    encoded = json.dumps(value, sort_keys=True, allow_nan=False, separators=(",", ":"))
    return hashlib.sha256(encoded.encode()).hexdigest()


def digest_ok(value):
    return isinstance(value, str) and bool(re.fullmatch("[0-9a-f]{64}", value))


def protocol(data):
    slots = [[r["case"], r["seed"], r["arm"]] for r in plan(data)]
    return dict(**pf.source(), panel=DIGEST, cases_sha256=fingerprint(data),
                seeds=list(SEEDS), arms=list(ARMS), slots=slots, wt=WT, control=SA,
                atoms=sorted(ATOMS), swap=dict(pc.SWAP), distances=list(DISTANCES),
                shift_mA=SHIFT_MA, settings=pf.settings())


def verify_protocol(record, data):
    if fingerprint(record.get("protocol")) != fingerprint(protocol(data)):
        raise ValueError("benchmark protocol drift")


def check_preflight(record, data):
    verify_protocol(record, data)
    cases = record["cases"]
    if (record["panel"] != DIGEST or set(cases) != set(data)
            or not digest_ok(record["adapter_sha256"])
            or len({c["model_sha256"] for c in cases.values()}) != len(data)):
        raise ValueError("incomplete archive check")
    if (set(record["live"]) != set(data) or set(record["builds"]) != set(ARMS)
            or not positive(record["timeout_s"])):
        raise ValueError("incomplete run inputs")
    for entry in [*cases.values(), *record["live"].values()]:
        identity = entry["identity"]
        if not all(isinstance(identity.get(k), str) and identity[k].strip()
                   and identity[k] not in (".", "?") for k in
                   ("protein_chain", "heme_chain", "ligand_chain", "ligand_comp")):
            raise ValueError("invalid copy identity")
    if len({v["coordinate_sha256"] for v in cases.values()}) != len(data):
        raise ValueError("duplicate archive coordinates")
    for case in cases.values():
        if not all(digest_ok(case[k+"_sha256"]) for k in ("model", "mapping", "metrics", "coordinate")):
            raise ValueError("incomplete archive hashes")
    return fingerprint(record)


def check_output(row):
    m = row["metrics"]
    for k in ("case", "seed", "arm", "input_sha256", "build_sha256", "adapter_sha256",
              "model_sha256", "mapping_sha256"):
        if type(m[k]) is not type(row[k]) or m[k] != row[k]:
            raise ValueError("output provenance mismatch: " + k)
    if not all(digest_ok(row[k]) for k in ("model_sha256", "mapping_sha256")):
        raise ValueError("invalid output digest")


def register_coordinates(seen, digest, case, seed):
    key = (case, seed)
    if not digest_ok(digest) or seen.setdefault(digest, key) != key:
        raise ValueError("coordinate reuse across archives, cases or seeds")


def align_label(row, label, swap):
    if not swap:
        return row, label
    m = row["metrics"]
    atom = m["closest_atom_to_Fe"]
    swapped = {pc.SWAP.get(f, f): v for f, v in m["atom_to_Fe_A"].items()}
    return (dict(row, metrics=dict(m, atom_to_Fe_A=swapped,
                                   closest_atom_to_Fe=pc.SWAP.get(atom, atom))),
            pc.SWAP.get(label, label))


def score(rows, data, preflight, geometry=None):
    seen_coords = {c["coordinate_sha256"]: None for c in preflight["cases"].values()}
    pin = check_preflight(preflight, data)
    previous_end = 0
    outputs = {}
    archived = {v["model_sha256"] for v in preflight["cases"].values()}
    schedule = list(plan(data))
    if len(rows) != len(schedule):
        raise ValueError("retain all attempts, including failures")
    builds, inputs, adapters, pairs = {}, {}, {}, {}
    for expected, row in zip(schedule, rows):
        k, s, a = (row[f] for f in ("case", "seed", "arm"))
        if type(s) is not int or (k, s, a) != tuple(expected[f] for f in ("case", "seed", "arm")):
            raise ValueError("schedule mismatch")
        for field, index, registry in (("input_sha256", k, inputs),
                                       ("build_sha256", a, builds),
                                       ("adapter_sha256", "common", adapters)):
            h = row[field]
            if not isinstance(h, str) or not re.fullmatch("[0-9a-f]{64}", h) or registry.setdefault(index, h) != h:
                raise ValueError(field)
        validate_exit(row)
        start, end, limit = row["start_ns"], row["end_ns"], row["timeout_s"]
        if (row["preflight_sha256"] != pin or row["adapter_sha256"] != preflight["adapter_sha256"]
                or row["input_sha256"] != preflight["live"][k]["input_sha256"]
                or row["build_sha256"] != preflight["builds"][a]
                or not positive(limit) or limit != preflight["timeout_s"]
                or type(start) is not int or type(end) is not int or start < previous_end
                or end <= start or row["elapsed_s"] != (end-start)/1e9
                or row["status"] == "timed_out" or row["elapsed_s"] > limit):
            raise ValueError("invalid chronology, deadline or preflight")
        previous_end = end
        if not positive(row["elapsed_s"]):
            raise ValueError("elapsed_s")
        if row["status"] == "completed":
            check_output(row)
            if geometry is not None:
                digest = geometry[k, s, a]["digest"]
                register_coordinates(seen_coords, digest, k, s)
            model = row["model_sha256"]
            if model in archived or (model in outputs and outputs[model][:2] != (k, s)):
                raise ValueError("model reused across inputs, seeds or archives")
            outputs.setdefault(model, (k, s, a))
            label = decision(row["metrics"], data[k])
        elif row["status"] in ("failed", "timed_out", "oom") and row["metrics"] is None:
            label = "failure"
        else:
            raise ValueError("bad attempt")
        pairs.setdefault((k, s), {})[a] = (row, label)
    if len(set(builds.values())) != 2 or len(set(inputs.values())) != len(data):
        raise ValueError("expected distinct builds and case manifests")
    controls = {}
    for arm in ARMS:
        controls[arm] = {}
        for seed in SEEDS:
            labels = [pairs[k, seed][arm][1] for k in (WT, SA)]
            controls[arm][str(seed)] = dict(wt=labels[0], sa=labels[1],
                                            preserved=labels == ["C2/C3", "C6"])
    preserved = all(v["preserved"] for arm in controls.values() for v in arm.values())
    result, case_logs = {}, []
    for k in data:
        logs, exact, broad, changes, holds, shifts = [], [], [], [], [], []
        eligible_logs, margins, near_ties = [], [], []
        drifts, identical, poses = [], [], []
        anchor = None
        order = {a: [] for a in ARMS}
        for s in SEEDS:
            pair = pairs[k, s]
            (r, x), (c, y) = (pair[a] for a in ARMS)
            if "failure" in (x, y):
                holds.append([s, r["status"], c["status"]])
                continue
            log_ratio = math.log(r["elapsed_s"]) - math.log(c["elapsed_s"])
            logs.append(log_ratio)
            order[next(iter(pair))].append(log_ratio)
            if geometry is not None:
                ref, cand = (geometry[k, s, arm] for arm in ARMS)
                if anchor is None:
                    anchor = ref
                flip = pc.compare(anchor, ref)["swap"]
                pose = pc.dual_frame(ref, cand)
                pose["reference_swap"] = flip
                poses.append(dict(seed=s, **pose, identical_coordinates=ref["digest"] == cand["digest"],
                                  clashes=[ref["clashes"], cand["clashes"]]))
                r, x = align_label(r, x, flip)
                c, y = align_label(c, y, flip ^ pose["swap"])
            if r["model_sha256"] == c["model_sha256"]:
                identical.append(s)
            for arm, aligned in zip(ARMS, (r, c)):
                atom, gap = nearest(aligned["metrics"]["atom_to_Fe_A"])
                margins.append([s, arm, atom, round(gap, 6)])
                if gap <= pf.NEAR_A:
                    near_ties.append([s, arm])
            if {x, y} & {"qc_hold", "ambiguous", "geometry_hold"}:
                holds.append([s, x, y])
                continue
            eligible_logs.append(log_ratio)
            m, n = r["metrics"], c["metrics"]
            exact.append(m["closest_atom_to_Fe"] == n["closest_atom_to_Fe"])
            broad.append(x == y)
            changes.append([s, x, y, *[round(n[f] - m[f], 5) for f in DISTANCES]])
            def distances(metrics):
                return {**{a+"_to_Fe_A": v for a, v in metrics["atom_to_Fe_A"].items()},
                        "fe_sg_A": metrics["fe_sg_A"]}
            left, right = distances(m), distances(n)
            delta = {f: round(right[f]*1000) - round(left[f]*1000) for f in sorted(left)}
            drifts.append(delta)
            fields = [f for f, v in delta.items() if abs(v) >= SHIFT_MA]
            if fields:
                shifts.append([s, fields])
        if len(logs) == len(SEEDS):
            case_logs.append(median(logs))
        systematic = {}
        if len(drifts) == len(SEEDS):
            for field in drifts[0]:
                values = [d[field] for d in drifts]
                if min(values) >= pf.SYSTEMATIC_MA or max(values) <= -pf.SYSTEMATIC_MA:
                    systematic[field] = median(values)/1000
        result[k] = dict(poses=poses, systematic_A=systematic, paired_identity_seeds=identical,
                         signed_deltas_mA=drifts, completed_pairs=len(logs), median_speedup=speed(logs),
                         speedup_by_first_arm={a: speed(v) for a, v in order.items()},
                         timing_sensitivity=sensitivity(logs),
                         qc_eligible_speedup=speed(eligible_logs),
                         nearest_margins_A=margins, near_ties=near_ties,
                         eligible=len(broad), exact=sum(exact), broad=sum(broad),
                         holds=holds, paired_changes=changes, geometry_alerts=shifts)
    complete = len(case_logs) == len(data)
    same = all(v["broad"] == len(SEEDS) for v in result.values())
    clean = same and preserved and all(v["exact"] == len(SEEDS) and not v["geometry_alerts"]
                                       and not v["systematic_A"] and not any(p["alert"] for p in v["poses"])
                                       for v in result.values())
    return dict(evidence_tier="M2", coordinates_checked=geometry is not None, cases=result, controls=controls,
                controls_preserved=preserved, all_pairs_same_class=same,
                review_required=not clean,
                case_sensitivity=sensitivity(case_logs) if complete else None,
                timing_only_speedup=speed(case_logs) if complete else None,
                median_case_speedup=speed(case_logs) if clean else None,
                failures={a: sum(r["status"] != "completed" for r in rows if r["arm"] == a)
                          for a in ARMS})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--plan", action="store_true")
    options.add_argument("--score", type=Path)
    parser.add_argument("--expected-pin")
    args = parser.parse_args()
    if args.score and not args.expected_pin:
        parser.error("--score requires the independently reviewed --expected-pin")
    data = panel()
    if args.score:
        from run_pairs import replay
        output = replay(args.score, data, args.expected_pin)
    elif args.plan:
        output = list(plan(data))
    else:
        output = baseline(data)
    print(json.dumps(output, indent=2, allow_nan=False))
