"""Portable protocol identity. No host paths, time stamps or raw records."""
import hashlib
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FILES = ("benchmark.py", "run_pairs.py", "pose_checks.py", "archive_check.py",
         "protocol_freeze.py")
SYSTEMATIC_MA = 100
AMBIGUOUS_A = 0.0010000001
NEAR_A = 0.1000000001
SG_RANGE = (1.8, 3.5)
MIN_FE = 2.0
MAX_FE = 8.0
HEM_HEAVY_ATOMS = 43
MIN_PROTEIN_RESIDUES = 400
CLASH_A = 2.0
RMS_A = 0.5
PEAK_A = 1.0
CIP_MIN = 0.1
BOND_RANGE = (1.0, 1.9)
COORD_SCALE = 100000
ASSETS = ("sequence", "msa", "weights", "heme", "ligand", "templates", "settings")


def git(*args, request=b""):
    with subprocess.Popen(["git", "--no-replace-objects", *args], cwd=ROOT,
                          stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE) as process:
        output, _ = process.communicate(request)
        if process.returncode:
            raise ValueError("need a committed benchmark checkout")
        return output


def source():
    revision = git("rev-parse", "--verify", "HEAD^{commit}").decode("ascii").strip()
    paths = ["tools/cyp736d_bench/" + f for f in FILES]
    request = "".join(f"{revision}:{p}\n" for p in paths).encode()
    blobs = git("cat-file", "--batch", request=request)
    hashes = {}
    for path in paths:
        header, _, blobs = blobs.partition(b"\n")
        parts = header.split()
        if len(parts) != 3 or parts[1] != b"blob":
            raise ValueError("missing committed implementation: " + path)
        size = int(parts[2])
        committed, blobs = blobs[:size], blobs[size+1:]
        current = (ROOT / path).read_bytes()
        if current.replace(b"\r\n", b"\n") != committed.replace(b"\r\n", b"\n"):
            raise ValueError("implementation differs from HEAD: " + path)
        hashes[path] = hashlib.sha256(committed).hexdigest()
    return dict(revision=revision, implementation_sha256=hashes)


def settings():
    return dict(systematic_mA=SYSTEMATIC_MA, ambiguous_A=AMBIGUOUS_A,
                near_A=NEAR_A, axial_range_A=list(SG_RANGE), min_Fe_A=MIN_FE,
                max_Fe_A=MAX_FE, distal_required=True,
                hem_heavy_atoms=HEM_HEAVY_ATOMS,
                min_protein_residues=MIN_PROTEIN_RESIDUES,
                clash_A=CLASH_A, rms_A=RMS_A, peak_A=PEAK_A, cip_min=CIP_MIN,
                bond_range_A=list(BOND_RANGE), coordinate_scale=COORD_SCALE,
                assets=list(ASSETS), timing="median-of-case-log-medians",
                frames=["Fe-SG-CA", "Fe-NA-NC-NB-ND"])


def receipt(checked, pin, fingerprint):
    protocol = checked["protocol"]
    return dict(schema="cyp736d-freeze-v1", preflight_sha256=pin,
                protocol_sha256=fingerprint(protocol), protocol=protocol,
                timeout_s=checked["timeout_s"], adapter_sha256=checked["adapter_sha256"],
                builds=checked["builds"], inputs_sha256=fingerprint(checked["live"]),
                archives_sha256=fingerprint(checked["cases"]))
