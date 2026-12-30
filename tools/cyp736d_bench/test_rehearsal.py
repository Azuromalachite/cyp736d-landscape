"""Exercise the actual file validators and runner with a synthetic panel only."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import archive_check as ac
import benchmark as b
import run_pairs as rp
from test_benchmark import manifest, synthetic_model


def write(path, obj):
    path.write_text(json.dumps(obj), encoding="utf-8")


def fixture(folder, case, shift, cip):
    folder.mkdir()
    lines, mapping, _, _ = synthetic_model()
    for i, line in enumerate(lines):
        parts = line.split()
        if not parts[0].isdigit():
            continue
        parts[-3] = str(float(parts[-3])+shift)
        if parts[4:6] == ["C", "C2"] and cip == "R":
            parts[-1] = "0.4"
        lines[i] = " ".join(parts)
    model = folder/"model.cif"
    model.write_text("\n".join(lines), encoding="utf-8")
    mapping.update(prediction_id=case, model_sha256=rp.digest(model))
    write(folder/"mapping.json", mapping)
    expected = dict(expected_cip=cip, axial_cys="CYS464", prediction_id=case)
    d, sg = ac.coordinate_metrics(ac.atom_rows(model), mapping, expected)
    pose = dict(cip_3D=cip, closest_atom_to_Fe=min(d,key=d.get), closest_dist_A=min(d.values()),
                clashes_lt2A=0, **{k+"_to_Fe_A": d[k] for k in ("C2","C3","C1p","O4p","O7")})
    write(folder/"metrics.json", dict(pose, axial_cys="CYS464", fe_sg_A=sg,
                                      atom_to_Fe_A=d, model_sha256=rp.digest(model)))
    return dict(expected, pose=pose, fe_sg_A=sg)


ADAPTER = """#!/usr/bin/env python3
from pathlib import Path
import hashlib, json, shutil, subprocess, sys
exe, src, seed, out = map(Path, sys.argv[1:])
subprocess.run([str(exe)], check=True)
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
fixture = src.parent / (src.stem + "-" + seed.name)
for name in ("model.cif", "mapping.json"):
    shutil.copyfile(fixture/name, out/name)
m = json.loads((fixture/"metrics.json").read_text(encoding="utf-8"))
m.update(case=src.stem, seed=int(seed.name), arm=exe.name, input_sha256=digest(src),
         adapter_sha256=digest(Path(sys.argv[0])), build_sha256=digest(exe),
         mapping_sha256=digest(out/"mapping.json"))
if exe.name=="candidate" and seed.name=="102" and src.stem=="bcifs_wt_hem_2s_nar":
    m["cip_3D"]="R"
(out/"metrics.json").write_text(json.dumps(m), encoding="utf-8")
"""


@unittest.skipUnless(Path("/bin/sh").exists(), "POSIX synthetic executables")
class Rehearsal(unittest.TestCase):
    def test_all_slots(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            archives = root/"archives"
            archives.mkdir()
            adapter = root/"adapter"
            adapter.write_text(ADAPTER, encoding="utf-8")
            adapter.chmod(0o700)
            for arm in b.ARMS:
                exe = root/arm
                exe.write_text("#!/bin/sh\n# "+arm+"\nexit 0\n", encoding="utf-8")
                exe.chmod(0o700)
            panel = {}
            for i, case in enumerate(b.panel()):
                folder = archives/case
                panel[case] = fixture(folder, case, i, "S")
                metrics = b.read_json(folder/"metrics.json")
                metrics["adapter_sha256"] = rp.digest(adapter)
                write(folder/"metrics.json", metrics)
                write(root/(case+".json"), manifest(root,case,panel))
                for seed in b.SEEDS:
                    cip = "R" if seed == 101 and case == b.WT else "S"
                    fixture(root/(case+"-"+str(seed)), case, i*10+seed, cip)
            out = root/"out"
            with patch("benchmark.panel", return_value=panel):
                args = (root, adapter, out, 10, archives)
                pre = rp.run(*args, preflight_only=True)
                self.assertEqual((pre["slots"],pre["launched"]), (64,0))
                self.assertFalse(out.exists())
                asset = root/"fixture"
                asset.write_bytes(b"changed")
                with self.assertRaisesRegex(ValueError, "asset digest"):
                    rp.run(*args, preflight_only=True)
                asset.write_bytes(b"synthetic")
                with self.assertRaisesRegex(ValueError, "preflight changed"):
                    rp.run(*args, expected_pin="0"*64)
                pin = pre["preflight_sha256"]
                with patch.object(b, "SEEDS", (201,202,203,204)):
                    with self.assertRaisesRegex(ValueError, "preflight changed"):
                        rp.run(*args, expected_pin=pin)
                self.assertFalse(out.exists())
                def drift(*args, **kwargs):
                    b.SHIFT_MA = 500
                    return rp.subprocess.CompletedProcess([], 1)
                interrupted = root/"drift"
                with patch.object(b, "SHIFT_MA", 200), patch("run_pairs.subprocess.run", side_effect=drift):
                    with self.assertRaisesRegex(ValueError, "protocol drift"):
                        rp.run(root, adapter, interrupted, 10, archives, expected_pin=pin)
                partial = b.read_json(interrupted/"attempts.json")
                self.assertEqual(partial[0]["status"], "failed")
                self.assertIsNone(partial[1]["status"])
                report = rp.run(*args, expected_pin=pin)
                rows = b.read_json(out/"attempts.json")
                self.assertEqual(len(rows), 64)
                self.assertEqual(rows[0]["preflight_sha256"], pre["preflight_sha256"])
                self.assertEqual(rows[0]["status"], "completed")
                self.assertEqual(report["cases"][b.WT]["holds"][0], [101,"qc_hold","qc_hold"])
                self.assertTrue(rows[2]["invalid_metrics"])
                self.assertEqual(report["failures"], {"reference":0,"candidate":1})
                self.assertEqual(report, rp.replay(out/"attempts.json", panel, pre["preflight_sha256"]))

                receipt = b.read_json(out/"freeze.json")
                self.assertEqual(receipt, {k: pre[k] for k in receipt})
                with patch.object(b, "SHIFT_MA", 500):
                    with self.assertRaisesRegex(ValueError, "protocol drift"):
                        rp.replay(out/"attempts.json", panel, pin)
                with self.assertRaisesRegex(ValueError, "reviewed pin"):
                    rp.replay(out/"attempts.json", panel, "0"*64)
                receipt["protocol"]["seeds"].reverse()
                write(out/"freeze.json", receipt)
                with self.assertRaisesRegex(ValueError, "freeze receipt"):
                    rp.replay(out/"attempts.json", panel, pin)
