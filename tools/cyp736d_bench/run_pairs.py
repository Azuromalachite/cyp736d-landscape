"""Time a preflighted local adapter and retain one directory per attempt."""
import argparse
import hashlib
import json
import subprocess
import time
from pathlib import Path

import benchmark as b
import archive_check


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def persist(out, rows):
    partial = out / "partial.json"
    partial.write_text(json.dumps(rows, indent=2, allow_nan=False), encoding="utf-8")
    partial.replace(out / "attempts.json")


def run(root, adapter, out, timeout, archives):
    data = b.panel()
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
    out.mkdir(parents=True, exist_ok=False)
    (out / "preflight.json").write_text(json.dumps(checked, indent=2), encoding="utf-8")
    persist(out, rows)
    for i, row in enumerate(rows):
        case, arm, seed = row["case"], row["arm"], row["seed"]
        src, exe = paths[case], binaries[arm]
        if any(digest(p) != hashes[p] for p in (src, exe, adapter)):
            raise ValueError("input drift")
        folder = out / str(i)
        folder.mkdir()
        cmd = [str(adapter), str(exe), str(src), str(seed), str(folder)]
        row.update(input_sha256=hashes[src], build_sha256=hashes[exe],
                   adapter_sha256=hashes[adapter], status="running", timeout_s=timeout)
        persist(out, rows)
        with (folder / "run.log").open("wb") as log:
            start = time.perf_counter()
            try:
                rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT,
                                    timeout=timeout, check=False).returncode
            except KeyboardInterrupt:
                row.update(status="interrupted", elapsed_s=time.perf_counter()-start)
                persist(out, rows)
                raise
            except subprocess.TimeoutExpired:
                rc = None
            except OSError as exc:
                rc = None
                row["launch_error"] = type(exc).__name__
            row["elapsed_s"] = time.perf_counter() - start
        row["returncode"] = rc
        row["status"] = {None: "timed_out", 42: "oom"}.get(rc, "failed")
        if "launch_error" in row:
            row["status"] = "launch_failed"
        if rc == 0:
            try:
                m = b.read_json(folder / "metrics.json")
                json.dumps(m, allow_nan=False)
                b.decision(m, data[case])
            except (OSError, TypeError, KeyError, ValueError):
                row["invalid_metrics"] = True
            else:
                row.update(metrics=m, status="completed")
        persist(out, rows)
        if "launch_error" in row:
            raise RuntimeError("adapter launch failed: inspect partial receipt")
        if rc is None:
            raise RuntimeError("timeout: check for surviving workers before a fresh run")
    return b.score(rows, data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "adapter", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--timeout", required=True, type=float)
    parser.add_argument("--archives", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(run(args.root.resolve(), args.adapter.resolve(), args.out.resolve(),
                         args.timeout, args.archives.resolve()), indent=2))
