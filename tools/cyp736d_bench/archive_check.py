"""CPU replay against mapped single-model mmCIFs. Never fetch coordinates."""
import argparse
import pose_checks as pc
import hashlib
import protocol_freeze as pf
import json
import math
from pathlib import Path
import shlex

import benchmark as b


def atom_rows(path):
    """Strict subset: one atom_site loop, one complete row per line."""
    lines = path.read_text(encoding="utf-8").splitlines()
    starts = [i for i, line in enumerate(lines) if line.strip().lower() == "loop_"
              and i+1 < len(lines) and lines[i+1].strip().startswith("_atom_site.")]
    if len(starts) != 1:
        raise ValueError("need one atom_site loop")
    i = starts[0] + 1
    names = []
    while i < len(lines) and lines[i].strip().startswith("_atom_site."):
        names.append(lines[i].strip().split(".", 1)[1])
        i += 1
    if len(set(names)) != len(names):
        raise ValueError("duplicate column")
    found = {}
    for line in lines[i:]:
        line = line.strip()
        if not line:
            continue
        if line.startswith(("#", "_", "loop_", "data_")):
            break
        lexer = shlex.shlex(line, posix=True)
        lexer.whitespace_split = True
        lexer.quotes = '"'
        lexer.commenters = ""
        fields = [v.strip("'") for v in lexer]
        row = dict(zip(names, fields, strict=True))
        idx = row["id"]
        if (idx in found or row.get("pdbx_PDB_model_num", "1") != "1"
                or row.get("label_alt_id", ".") not in (".", "?")):
            raise ValueError("duplicate id, multiple models or alternate locations")
        xyz = tuple(float(row["Cartn_"+d]) for d in "xyz")
        if not all(math.isfinite(v) for v in xyz):
            raise ValueError("nonfinite coordinate")
        group = tuple(row[k] for k in ("label_asym_id", "label_comp_id", "label_seq_id"))
        found[idx] = (group, row["type_symbol"].upper(), row["label_atom_id"], xyz)
    return found


def c2_configuration(atoms, ids):
    # Naringenin-specific priorities: O1 > aromatic C1p > C3 > implicit H.
    center = atoms[ids["C2"]][3]
    def unit(name):
        point = atoms[ids[name]][3]
        length = math.dist(point, center)
        if length == 0:
            raise ValueError("coincident C2 substituent")
        return tuple((x-y)/length for x, y in zip(point, center))
    (a, b1, c), (d, e, f), (g, h, i) = map(unit, ("O1", "C1p", "C3"))
    volume = a*(e*i-f*h) - b1*(d*i-f*g) + c*(d*h-e*g)
    if not math.isfinite(volume) or abs(volume) < pf.CIP_MIN:
        return "unassigned"
    return "S" if volume > 0 else "R"


def coordinate_metrics(atoms, mapping, case):
    """Independent coordinate replay using reviewed atom_site.id crosswalk."""
    ids = mapping["ligand"]
    if set(ids) != b.ATOMS or len(set(ids.values())) != len(b.ATOMS):
        raise ValueError("incomplete or duplicated ligand mapping")
    fe, sg = (atoms[mapping[k]] for k in ("fe", "sg"))
    if fe[0][1] != "HEM" or fe[1] != "FE" or sg[0][1] != "CYS" or sg[1:3] != ("S", "SG"):
        raise ValueError("HEM Fe or Cys SG identity")
    group = atoms[ids["C2"]][0]
    # label_seq_id must use the full-length numbering of this panel.
    chains = mapping["identity"]
    for key in ("protein_chain", "heme_chain", "ligand_chain", "ligand_comp"):
        value = chains[key]
        if not isinstance(value, str) or not value.strip() or value in (".", "?"):
            raise ValueError("missing chain or component identity")
    if (sg[0] != (chains["protein_chain"], "CYS", case["axial_cys"][3:])
            or fe[0][0] != chains["heme_chain"]
            or group[:2] != (chains["ligand_chain"], chains["ligand_comp"])
            or len({sg[0][0], fe[0][0], group[0]}) != 3):
        raise ValueError("chain, component or axial residue mismatch")
    if c2_configuration(atoms, ids) != case["expected_cip"]:
        raise ValueError("wrong C2 configuration")
    heavy = {i for i, a in atoms.items() if a[0] == group and a[1] not in ("H", "D")}
    if heavy != set(ids.values()):
        raise ValueError("must map one complete ligand copy")
    for name, idx in ids.items():
        if atoms[idx][1] != name[0]:
            raise ValueError("element mismatch")
    # Validate the mapped heavy-atom adjacency independently of source atom names.
    paths = ("O1 C2 C3 C4 C10 C9 O1", "C10 C5 C6 C7 C8 C9",
             "C2 C1p C2p C3p C4p C5p C6p C1p", "C4 O4", "C5 O5", "C7 O7", "C4p O4p")
    expected = {frozenset((ids[u], ids[v])) for path in paths
                for u, v in zip(path.split(), path.split()[1:])}
    bonds = mapping["bonds"]
    if (any(len(edge) != 2 for edge in bonds) or len(bonds) != len(expected)
            or {frozenset(edge) for edge in bonds} != expected):
        raise ValueError("ligand connectivity mismatch")
    for u, v in bonds:
        if not pf.BOND_RANGE[0] <= math.dist(atoms[u][3], atoms[v][3]) <= pf.BOND_RANGE[1]:
            raise ValueError("check mapped bond length")
    distances = {name: math.dist(atoms[idx][3], fe[3]) for name, idx in ids.items()}
    return distances, math.dist(fe[3], sg[3])


def verify_case(case, metrics, distances, sg):
    pose = case["pose"]
    if (b.decision(metrics, case) in ("qc_hold", "geometry_hold", "ambiguous")
            or metrics["closest_atom_to_Fe"] != pose["closest_atom_to_Fe"]
            or metrics["cip_3D"] != pose["cip_3D"]
            or metrics["clashes_lt2A"] != pose["clashes_lt2A"]):
        raise ValueError("archived category mismatch")
    def check(u, v):
        if round(u*1000) != round(v*1000):
            raise ValueError("archived distance mismatch")
    check(sg, case["fe_sg_A"])
    check(sg, metrics["fe_sg_A"])
    for atom in b.ATOMS:
        check(distances[atom], metrics["atom_to_Fe_A"][atom])
    check(min(distances.values()), pose["closest_dist_A"])
    if b.nearest(distances)[0] != pose["closest_atom_to_Fe"]:
        raise ValueError("coordinate nearest atom mismatch")
    for atom in ("C2", "C3", "C1p", "O4p", "O7"):
        check(distances[atom], pose[atom+"_to_Fe_A"])


def verify(root, adapter):
    digest = hashlib.sha256(adapter.read_bytes()).hexdigest()
    receipts = {}
    seen = set()
    for key, case in b.panel().items():
        folder = root / key
        source = folder / "model.cif"
        sha = hashlib.sha256(source.read_bytes()).hexdigest()
        mapping = b.read_json(folder / "mapping.json")
        metrics = b.read_json(folder / "metrics.json")
        if (sha in seen or mapping["prediction_id"] != case["prediction_id"]
                or mapping["model_sha256"] != sha or metrics["model_sha256"] != sha
                or metrics["adapter_sha256"] != digest):
            raise ValueError("duplicate archive or mismatched provenance: " + key)
        seen.add(sha)
        atoms = atom_rows(source)
        distances, sg = coordinate_metrics(atoms, mapping, case)
        coord = pc.inspect_model(atoms, mapping, metrics)["digest"]
        if coord in seen:
            raise ValueError("duplicate archived coordinates")
        seen.add(coord)
        verify_case(case, metrics, distances, sg)
        receipts[key] = dict(coordinate_sha256=coord, identity=mapping["identity"], model_sha256=sha, **{name+"_sha256": hashlib.sha256(
            (folder / (name+".json")).read_bytes()).hexdigest() for name in ("mapping", "metrics")})
    return dict(adapter_sha256=digest, panel=b.DIGEST, cases=receipts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("adapter", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.root, args.adapter), indent=2))
