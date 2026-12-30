"""Time a preflighted local adapter and retain one directory per attempt."""
import argparse
import os
import pose_checks as pc
import hashlib
import protocol_freeze as pf
import json
import subprocess
import time
from pathlib import Path

import benchmark as b
import archive_check


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1048576), b""):
            sha.update(chunk)
    return sha.hexdigest()


def persist(out, rows):
    partial = out / "partial.json"
    partial.write_text(json.dumps(rows, indent=2, allow_nan=False), encoding="utf-8")
    partial.replace(out / "attempts.json")


def validate_model(folder, case, row, identity):
    model = folder / "model.cif"
    mapping = b.read_json(folder / "mapping.json")
    if mapping["identity"] != identity:
        raise ValueError("unexpected live chain mapping")
    if (digest(model) != row["model_sha256"]
            or digest(folder / "mapping.json") != row["mapping_sha256"]):
        raise ValueError("artifact changed")
    atoms = archive_check.atom_rows(model)
    m = row["metrics"]
    # Validate the observed geometry against the export. decision() separately
    # compares the observation with the intended stereochemistry and residue.
    observed = dict(case, expected_cip=m["cip_3D"], axial_cys=m["axial_cys"])
    if not isinstance(m["axial_cys"], str) or not m["axial_cys"].startswith("CYS") or not m["axial_cys"][3:].isdigit():
        raise ValueError("invalid observed Cys")
    distances, sg = archive_check.coordinate_metrics(atoms, mapping, observed)
    if (round(sg*1000) != round(m["fe_sg_A"]*1000)
            or any(round(distances[k]*1000) != round(m["atom_to_Fe_A"][k]*1000)
                   for k in b.ATOMS)):
        raise ValueError("model and metrics differ")
    return pc.inspect_model(atoms, mapping, m)


def replay(path, data, expected_pin):
    rows = b.read_json(path)
    checked = b.read_json(path.parent / "preflight.json")
    pin = b.check_preflight(checked, data)
    receipt = pf.receipt(checked, pin, b.fingerprint)
    if pin != expected_pin or b.read_json(path.parent / "freeze.json") != receipt:
        raise ValueError("freeze receipt or reviewed pin mismatch")
    b.score(rows, data, checked)
    geometry = {}
    for i, row in enumerate(rows):
        if row["status"] == "completed":
            folder = path.parent / str(i)
            if b.fingerprint(b.read_json(folder / "metrics.json")) != b.fingerprint(row["metrics"]):
                raise ValueError("metrics changed")
            key = (row["case"], row["seed"], row["arm"])
            geometry[key] = validate_model(folder, data[row["case"]], row,
                                           checked["live"][row["case"]]["identity"])
    report = b.score(rows, data, checked, geometry)
    report.update(preflight_sha256=pin, protocol_sha256=receipt["protocol_sha256"])
    return report


ASSETS = pf.ASSETS


def freeze(paths, data):
    assets = {}
    shared = {}
    for case, path in paths.items():
        manifest = b.read_json(path)
        if manifest["case"] != case or manifest["expected_cip"] != data[case]["expected_cip"]:
            raise ValueError("wrong manifest identity")
        for name in ASSETS:
            item = manifest["assets"][name]
            file = (path.parent / item["path"]).resolve()
            pin = item["sha256"]
            if (not b.digest_ok(pin) or not file.is_file() or not file.stat().st_size
                    or assets.setdefault(file, pin) != pin):
                raise ValueError("missing or inconsistent asset")
            if name in ("weights", "settings", "heme") and shared.setdefault(name, pin) != pin:
                raise ValueError("mismatched common settings")
    verify_assets(assets)
    return assets


def verify_assets(assets):
    for path, pin in assets.items():
        if digest(path) != pin:
            raise ValueError("asset digest mismatch")


def run(root, adapter, out, timeout, archives, *, preflight_only=False, expected_pin=None):
    data = b.panel()
    protocol = b.protocol(data)
    rows = list(b.plan(data))
    if not b.positive(timeout):
        raise ValueError("timeout")
    paths = {k: root / (k + ".json") for k in data}
    binaries = {a: root / a for a in b.ARMS}
    hashes = {p: digest(p) for p in [*paths.values(), *binaries.values(), adapter]}
    if len(set(hashes.values())) != len(hashes):
        raise ValueError("duplicate files")
    checked = archive_check.verify(archives, adapter)
    if checked["adapter_sha256"] != hashes[adapter]:
        raise ValueError("adapter changed during validation")
    assets = freeze(paths, data)
    checked.update(protocol=protocol, timeout_s=timeout, builds={a: hashes[p] for a, p in binaries.items()},
                   live={k: dict(input_sha256=hashes[p], identity=b.read_json(p)["identity"])
                         for k, p in paths.items()})
    pin = b.check_preflight(checked, data)
    if expected_pin is not None and expected_pin != pin:
        raise ValueError("preflight changed since review")
    receipt = pf.receipt(checked, pin, b.fingerprint)
    if not preflight_only and expected_pin is None:
        raise ValueError("missing reviewed pin")
    if preflight_only:
        if not all(os.access(p, os.X_OK) for p in (adapter, *binaries.values())):
            raise ValueError("adapter and both builds must be executable")
        return dict(**receipt, cases=len(paths), unique_assets=len(assets),
                    slots=len(rows), launched=0)
    out.mkdir(parents=True, exist_ok=False)
    (out / "preflight.json").write_text(json.dumps(checked, indent=2), encoding="utf-8")
    (out / "freeze.json").write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    persist(out, rows)
    seen = {v["coordinate_sha256"]: None for v in checked["cases"].values()}
    for i, row in enumerate(rows):
        b.verify_protocol(checked, data)
        case, arm, seed = row["case"], row["arm"], row["seed"]
        src, exe = paths[case], binaries[arm]
        if any(digest(p) != hashes[p] for p in (src, exe, adapter)):
            raise ValueError("input drift")
        folder = out / str(i)
        folder.mkdir()
        cmd = [str(adapter), str(exe), str(src), str(seed), str(folder)]
        row.update(input_sha256=hashes[src], build_sha256=hashes[exe],
                   adapter_sha256=hashes[adapter], status="running", timeout_s=timeout,
                   preflight_sha256=pin)
        persist(out, rows)
        with (folder / "run.log").open("wb") as log:
            start = row["start_ns"] = time.monotonic_ns()
            try:
                rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT,
                                    timeout=timeout, check=False).returncode
            except KeyboardInterrupt:
                row["end_ns"] = time.monotonic_ns()
                row.update(status="interrupted", elapsed_s=(row["end_ns"]-start)/1e9)
                persist(out, rows)
                raise
            except subprocess.TimeoutExpired:
                rc = None
            except OSError as exc:
                rc = None
                row["launch_error"] = type(exc).__name__
            row["end_ns"] = time.monotonic_ns()
            row["elapsed_s"] = (row["end_ns"]-start)/1e9
        row["returncode"] = rc
        row["status"] = {None: "timed_out", 42: "oom"}.get(rc, "failed")
        if "launch_error" in row:
            row["status"] = "launch_failed"
        if rc == 0:
            try:
                m = b.read_json(folder / "metrics.json")
                json.dumps(m, allow_nan=False)
                b.decision(m, data[case])
                row.update(metrics=m, model_sha256=digest(folder / "model.cif"),
                           mapping_sha256=digest(folder / "mapping.json"))
                b.check_output(row)
                info = validate_model(folder, data[case], row, checked["live"][case]["identity"])
            except (OSError, TypeError, KeyError, ValueError):
                row.update(invalid_metrics=True, metrics=None)
            else:
                try:
                    b.register_coordinates(seen, info["digest"], case, seed)
                except ValueError:
                    row["status"] = "coordinate_reuse"
                    persist(out, rows)
                    raise
                row.update(metrics=m, status="completed")
        persist(out, rows)
        b.verify_protocol(checked, data)
        if any(digest(p) != hashes[p] for p in (src, exe, adapter)):
            raise ValueError("input drift during launch")
        if "launch_error" in row:
            raise RuntimeError("adapter launch failed: inspect partial receipt")
        if rc is not None and row["elapsed_s"] > timeout:
            raise RuntimeError("wall clock deadline exceeded")
        if rc is None:
            raise RuntimeError("timeout: check for surviving workers before a fresh run")
    verify_assets(assets)
    return replay(out / "attempts.json", data, pin)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "adapter", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--timeout", required=True, type=float)
    parser.add_argument("--archives", type=Path, required=True)
    parser.add_argument("--preflight-only", action="store_true")
    parser.add_argument("--expected-pin")
    args = parser.parse_args()
    if not args.preflight_only and not args.expected_pin:
        parser.error("supply --expected-pin from the reviewed --preflight-only output")
    print(json.dumps(run(args.root.resolve(), args.adapter.resolve(), args.out.resolve(),
                         args.timeout, args.archives.resolve(), preflight_only=args.preflight_only, expected_pin=args.expected_pin), indent=2))
