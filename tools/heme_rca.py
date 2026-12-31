"""Offline HEME-RCA. Distances in angstroms. Never infer hosted settings from poses."""
import argparse
import ast
import csv
import hashlib
import importlib.util
import io
import json
import math
from pathlib import Path
import statistics as st

ROOT = Path(__file__).resolve().parents[1]
SOURCE = "b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc"
PINS = {
    "data/const.py": "d4cfbcf19e8791f298e8c90db6a723ddbf4ffa85fdc445e5ba1dea33fbbc74d5",
    "model/potentials/potentials.py": "1e4a79f1454e5a71ca5a3eb82fca5451a7dc2bed8a45df9f0a814f62a6219f38",
    "main.py": "b5ded4dac1552af2e079c335d56e64ea580b4d5ca0202a9542385ce3e318c3b3",
}
PARAMS = dict(fe=2.05, sulfur=1.8, buffer=0.225, connection_upper=2.0)
FILES = (
    "COFOLD/boltz21_8panel_summary.json", "NEXT-E/results/boltz21_rice_fu04_summary.json",
    "COFOLD/bcifs_wt_geometry_qc.json", "STR-R02/str_r02_heme_atlas.csv",
    "STR-R03/af3_heme_panel_metrics.csv", "STR-R03/template_manifest.tsv",
    "ACT-BENCH/bench_r01_audit.json", "PHASE-V/density.tsv",
    "COFOLD/boltz21_8panel_report.md", "NEXT-E/README.md",
)


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def unique(items):
    check(len(dict(items)) == len(items), "duplicate field")
    return dict(items)


def parse(data):
    return json.loads(data, object_pairs_hook=unique)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def source_check(root):
    """RCA01. Check exact LF sources and extract constants without importing Boltz."""
    sources = {}
    for name, pin in PINS.items():
        raw = (root / "src/boltz" / name).read_bytes().replace(b"\r\n", b"\n")
        check(sha(raw) == pin, "source drift " + name)
        sources[name] = ast.parse(raw.decode("utf-8"))
    radii, = [ast.literal_eval(n.value) for n in sources["data/const.py"].body
              if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "vdw_radii"]
    calls = ast.walk(sources["model/potentials/potentials.py"])
    buffers = {}
    for call in calls:
        if isinstance(call, ast.Call) and getattr(call.func, "id", "") in (
                "VDWOverlapPotential", "ConnectionsPotential"):
            params, = [kw.value for kw in call.keywords if kw.arg == "parameters"]
            value, = [ast.literal_eval(v) for k, v in zip(params.keys, params.values)
                      if ast.literal_eval(k) == "buffer"]
            buffers[call.func.id] = value
    check(dict(fe=radii[25], sulfur=radii[15], buffer=buffers["VDWOverlapPotential"],
               connection_upper=buffers["ConnectionsPotential"]) == PARAMS, "parameter drift")


def eligible(fk, guidance, left, right, same=False, connected=False, padded=False):
    """RCA02. Membership only, independent of scheduled weight at a given step."""
    return (fk or guidance) and min(left, right) > 1 and not (same or connected or padded)


def distance(value):
    check(type(value) in (str, float, int), "distance type")
    x = float(value)
    check(math.isfinite(x) and x > 0, "invalid distance")
    return x


def summary(values):
    v = [distance(x) for x in values]
    return dict(n=len(v), minimum=min(v), median=round(st.median(v), 6), maximum=max(v))


def models(first, second):
    """Join by prediction ID. The later table reuses four predictions."""
    out = {}
    for i, row in enumerate(first + second["ternary_panel"] + [second["bcifs_hem_only_fu04"]]):
        pid = row["prediction_id"]
        check(isinstance(pid, str) and pid, "prediction ID")
        vals = dict(cys=row["axial_cys"], fe_sg_A=distance(row["fe_sg_A"]))
        if "C2_to_Fe_A" in row.get("pose", row):
            pose = row.get("pose", row)
            vals.update(c2=distance(pose["C2_to_Fe_A"]), c3=distance(pose["C3_to_Fe_A"]))
        if pid in out:
            check(8 <= i < 14 and out[pid][1] == vals, "conflicting overlap")
        else:
            out[pid] = (row.get("key", row.get("enzyme")), vals)
    check(len(first) == 8 and len(second["ternary_panel"]) == 6 and len(out) == 11
          and len({r["prediction_id"] for r in second["ternary_panel"]}) == 6
          and len({name for name, _ in out.values()}) == 11
          and sum("c2" in v for _, v in out.values()) == 10, "panel coverage")
    return out


def metadata(row):
    """RCA03. Only describe evidence present in the exported summaries."""
    return {k: row.get(k, "unknown") for k in
            ("use_potentials", "fk_steering", "physical_guidance_update", "bonds", "postprocessing")}


def measure(atoms, expected):
    """RCA04. Single-model, single-HEM archived predictions with unambiguous sites."""
    check(len({a.get("pdbx_PDB_model_num", "1") for a in atoms}) == 1, "multiple models")
    def point(a):
        check(a.get("label_alt_id", ".") in (".", "?") and
              float(a["occupancy"]) == 1, "ambiguous occupancy")
        xyz = tuple(float(a["Cartn_" + axis]) for axis in "xyz")
        check(all(map(math.isfinite, xyz)), "coordinate")
        return xyz

    def site(a):
        return a["label_comp_id"], a["label_atom_id"], a["type_symbol"].upper()

    fe, = [point(a) for a in atoms if site(a) == ("HEM", "FE", "FE")]
    pairs = sorted((math.dist(fe, point(a)), "CYS" + a["label_seq_id"])
                   for a in atoms if site(a) == ("CYS", "SG", "S") and a["label_asym_id"] == "A")
    check(pairs and pairs[0][1] == expected and sum(c == expected for _, c in pairs) == 1
          and (len(pairs) == 1 or pairs[0][0] < pairs[1][0]), "axial identity")
    return distance(pairs[0][0])


def archives(path, predictions):
    spec = importlib.util.spec_from_file_location("atlas_parser", ROOT / "STR-R01/audit_str_r01.py")
    parser = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(parser)
    seen = set()
    results = {}
    for pid, (name, vals) in predictions.items():
        check(pid.isascii() and pid.replace("_", "").isalnum(), "invalid file identity")
        file = path / (pid + ".cif")
        digest = sha(file.read_bytes())
        check(digest not in seen, "duplicate archive")
        seen.add(digest)
        _, atoms, _ = parser.parse_mmcif(file)
        lines = file.read_text(encoding="utf-8").splitlines()
        check(sum(s.strip().startswith(("ATOM ", "HETATM ")) for s in lines) == len(atoms),
              "incomplete atom loop")
        measured = measure(atoms, vals["cys"])
        check(abs(measured - vals["fe_sg_A"]) <= 0.001, "distance mismatch " + name)
        results[name] = dict(cif_sha256=digest, measured_A=round(measured, 6))
    return results


def references(pdb, af, templates):
    """RCA05. Only direct Euclidean distances share a frame here."""
    check(len(pdb) == len({(r["pdb_id"], r["chain"]) for r in pdb}) == 511, "PDB panel")
    best = {}
    for r in sorted(pdb, key=lambda r: (distance(r["res_A"]), r["pdb_id"], r["chain"])):
        if r["pdb_id"] != "8E83" and r["cyp_uniprot"]:
            best.setdefault(r["cyp_uniprot"], r["fe_sg_A"])
    check(len(best) == 159, "PDB background")
    jobs = {r["job"] for r in af}
    check(len(jobs) == len(templates) == 11 and {t["job"] for t in templates} == jobs, "AF3 panel")
    for t in templates:
        group = [r for r in af if r["job"] == t["job"]]
        check(len(group) == 5 and {r["model"] for r in group} == set("01234")
              and len({r["seed"] for r in group}) == 1, "AF3 job")
        check({"5YLW", "6VBY", "6B82"} <= set(t.values()) and "8E83" not in t.values(), "templates")
    return dict(E1_all_chains=summary(r["fe_sg_A"] for r in pdb),
                E1_best_per_uniprot_excluding_8E83=summary(best.values()),
                M2_AF3_template_guided=summary(r["fe_s_A"] for r in af))


def sensitivity(c2, c3, delta):
    """RCA06. Reverse triangle inequality, fixed ligand, rounded inputs."""
    check(math.isfinite(delta) and delta >= 0, "invalid displacement")
    gap = distance(c2) - distance(c3)
    return abs(gap) > 2 * delta + 0.001


def controls(audit, density):
    """RCA07. Density status supersedes the earlier primary-chain labels."""
    lookup = {(r["pdb"], r["chain"]): r for r in density}
    check(len(lookup) == len(density), "duplicate density chain")
    out = {}
    for item in audit:
        for chain in item["chains"]:
            key = item["pdb_id"], chain["chain"]
            d = lookup[key]
            check(key[0] + "/" + key[1] not in out and
                  distance(d["fe_sg_A"]) == chain["fe_sg_A"], "control chain mismatch")
            out["/".join(key)] = dict(role=d["role_proposed"], rscc=d["RSCC"],
                                      fe_sg_A=chain["fe_sg_A"])
    check(len(out) == 8 and {k for k, v in out.items() if v["role"] == "holdout_candidate"}
          == {"6A15/A", "2VE3/B", "3G5H/A"}, "control eligibility drift")
    return out


def receipts(path, predictions):
    """Check external sidecars against raw request and response bytes, without publishing them."""
    rows = {}
    for pid, (name, _) in predictions.items():
        check(pid.isascii() and pid.replace("_", "").isalnum(), "invalid file identity")
        record = parse((path / (pid + ".metadata.json")).read_bytes())
        check(record["prediction_id"] == pid and record["model"] == "boltz-2.1", "job identity")
        for kind in ("request", "response"):
            raw = (path / (pid + "." + kind + ".json")).read_bytes()
            check(sha(raw) == record[kind + "_sha256"] and isinstance(parse(raw), dict),
                  "receipt mismatch")
        for field in ("fk_steering", "physical_guidance_update", "use_potentials"):
            value = record.get(field, "unknown")
            check(type(value) is bool or value == "unknown", "ambiguous switch")
        rows[name] = {k: record.get(k, "unknown") for k in (
            "request_sha256", "response_sha256", "fk_steering", "physical_guidance_update",
            "use_potentials")}
    return rows


def axial_scenario(qc, shift):
    """WT-only illustration. Translate Fe along the distal N4 normal, ligand held fixed."""
    atoms = qc["naringenin_analysis"]["reactive_atom_distances"]
    def radius(label):
        atom = atoms[label]
        r = distance(atom["dist_to_Fe_A"])
        z = atom["height_above_heme_distal_A"] - qc["heme_qc"]["fe_oop_distal_signed"]
        check(abs(z) <= r, "incompatible projection")
        return math.sqrt(r*r - 2*z*shift + shift*shift)
    return round(radius("C2 (chiral)") - radius("C3 (CH2, H-abstraction site)"), 4)


def report(root=ROOT, archive_dir=None, receipt_dir=None):
    blobs = {name: (root / name).read_bytes().replace(b"\r\n", b"\n") for name in FILES}

    def table(i, delimiter=","):
        return list(csv.DictReader(io.StringIO(blobs[FILES[i]].decode("utf-8")), delimiter=delimiter))

    first, second, qc = [parse(blobs[p]) for p in FILES[:3]]
    predictions = models(first, second)
    params = PARAMS
    boundary = round((params["fe"] + params["sulfur"]) * (1 - params["buffer"]), 6)
    refs = references(table(3), table(4), table(5, "\t"))
    target = refs["E1_best_per_uniprot_excluding_8E83"]["median"]
    by_name = {name: vals for name, vals in predictions.values()}
    distances = [v["fe_sg_A"] for v in by_name.values()]
    wt = by_name["bcifs_wt_hem_2s_nar"]
    check(qc["heme_qc"]["axial_cys"] == wt["cys"] and
          qc["heme_qc"]["fe_sg_dist"] == wt["fe_sg_A"], "WT replay")
    rows = first + second["ternary_panel"] + [second["bcifs_hem_only_fu04"]]
    unknown = {k: sum(all(metadata(r)[k] == "unknown" for r in rows if r["prediction_id"] == pid)
                      for pid in predictions) for k in metadata({})}
    pairs = {}
    for name, v in by_name.items():
        if "c2" in v:
            pairs[name] = dict(c2_minus_c3_A=round(v["c2"] - v["c3"], 3),
                               guaranteed_order={str(d): sensitivity(v["c2"], v["c3"], d)
                                                 for d in (0.1, 0.2, 0.4)})
    return {
        "input_sha256_lf": {p: sha(b) for p, b in blobs.items()},
        "RCA01": dict(public_revision=SOURCE, source_sha256_lf=PINS, parameters=params,
                      conditional_lower_A=boundary, default_cli_physical_guidance=False),
        "RCA02": {label: eligible(*args) for label, args in {
            "off": (False, False, 43, 100), "guidance": (False, True, 43, 100),
            "resampling": (True, False, 43, 100), "one_atom": (True, True, 1, 100),
            "same_chain": (True, True, 43, 100, True),
            "connected": (True, True, 43, 100, False, True),
            "padded": (True, True, 43, 100, False, False, True)}.items()},
        "RCA03": dict(unknown_in_summary_by_field=unknown, hosted_configuration="unverified",
                      records=len(rows), unique_predictions=len(predictions),
                      external_sidecars=receipts(receipt_dir, predictions) if receipt_dir else "unavailable"),
        "RCA04": dict(M2_summary_A={name: v["fe_sg_A"] for name, v in by_name.items()},
                      archived_remeasurement=archives(archive_dir, predictions) if archive_dir else "unavailable",
                      heme_only_minus_wt_A=round(by_name["BcIFS_WT_HEM_only"]["fe_sg_A"]-wt["fe_sg_A"], 3)),
        "RCA05": dict(**refs, M2_Boltz=summary(distances),
                      median_minus_E1_NR_A=round(st.median(distances)-target, 6),
                      above_boundary=sum(x > boundary for x in distances),
                      E1_chains_above=sum(distance(r["fe_sg_A"]) > boundary for r in table(3)),
                      excess_A=summary([round(x-boundary, 6) for x in distances])
                      if min(distances) > boundary else None),
        "RCA06": dict(fixed_ligand=pairs, wt_axial_c2_minus_c3_A={
            str(s): axial_scenario(qc, s) for s in (-0.4, -0.2, 0, 0.2, 0.4)}),
        "RCA07": controls(parse(blobs[FILES[6]]), table(7, "\t")),
        "RCA08": dict(causal_status="unresolved", gate="HOLD", protocol="docs/heme_rca.md",
                      missing=["verified hosted settings", "matched stage traces", "independent raw replay"]
                      if archive_dir is None else ["verified hosted settings", "matched stage traces"]),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--boltz-root", type=Path, help="optional pinned source checkout, no imports")
    cli.add_argument("--archives", type=Path, help="external directory of prediction-ID CIF files")
    cli.add_argument("--receipts", type=Path, help="external request/response and metadata directory")
    args = cli.parse_args()
    if args.boltz_root:
        source_check(args.boltz_root)
    print(json.dumps(report(archive_dir=args.archives, receipt_dir=args.receipts), indent=2, sort_keys=True, allow_nan=False))
