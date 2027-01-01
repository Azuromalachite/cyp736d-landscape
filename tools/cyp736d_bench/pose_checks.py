"""Coordinate evidence for ternary replay. All coordinates are in angstroms."""
import hashlib
import protocol_freeze as pf
import math

SWAP = {"C2p": "C6p", "C6p": "C2p", "C3p": "C5p", "C5p": "C3p"}
AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
AA_HEAVY = {
    "ALA": 5, "ARG": 11, "ASN": 8, "ASP": 8, "CYS": 6,
    "GLN": 9, "GLU": 9, "GLY": 4, "HIS": 10, "ILE": 8,
    "LEU": 8, "LYS": 9, "MET": 8, "PHE": 11, "PRO": 7,
    "SER": 6, "THR": 7, "TRP": 14, "TYR": 12, "VAL": 7,
}
BACKBONE_ATOMS = frozenset(("N", "CA", "C", "O"))
HEM_FORMULA = {"C": 34, "FE": 1, "N": 4, "O": 4}


def coordinate_id(atoms):
    # Preserve positions and multiplicity while ignoring headers, IDs and row order.
    points = sorted((element, *(round(x*pf.COORD_SCALE) for x in xyz))
                    for _, element, _, xyz in atoms.values() if element not in ("H", "D"))
    return hashlib.sha256(repr(points).encode("ascii")).hexdigest()


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def unit(v):
    length = math.hypot(*v)
    if length < 1e-6:
        raise ValueError("degenerate pose frame")
    return tuple(c/length for c in v)


def cross(a, b):
    return tuple(a[i-2]*b[i-1] - a[i-1]*b[i-2] for i in range(3))


def extract_protein_sequence(atoms, protein_chain):
    """Verify full-length standard-AA heavy-atom completeness and return 1-letter sequence."""
    residues = {}
    for group, element, atom_name, _ in atoms.values():
        if group[0] != protein_chain or element in ("H", "D"):
            continue
        comp, seq_id = group[1], group[2]
        if comp not in AA3_TO_1 or not seq_id.isdigit():
            raise ValueError("invalid protein residue or sequence id")
        pos = int(seq_id)
        if pos < 1:
            raise ValueError("non-positive protein residue id")
        entry = residues.get(pos)
        if entry is None:
            residues[pos] = (comp, {atom_name})
        else:
            if entry[0] != comp or atom_name in entry[1]:
                raise ValueError("mixed residue type or duplicate heavy atom")
            entry[1].add(atom_name)
    count = len(residues)
    if count < pf.MIN_PROTEIN_RESIDUES or set(residues) != set(range(1, count + 1)):
        raise ValueError("incomplete or non-contiguous protein chain")
    seq = []
    for pos in range(1, count + 1):
        comp, names = residues[pos]
        expected = AA_HEAVY[comp]
        if not BACKBONE_ATOMS <= names:
            raise ValueError("missing protein backbone heavy atoms")
        if len(names) == expected:
            pass
        elif pos == count and "OXT" in names and len(names) == expected + 1:
            pass
        else:
            raise ValueError("incomplete protein residue heavy atoms")
        seq.append(AA3_TO_1[comp])
    return "".join(seq)


def validate_heme(atoms, fe_group):
    """Verify one complete 43-heavy-atom HEM (C34 Fe N4 O4) on the heme chain."""
    counts = {}
    total = 0
    for group, element, _, _ in atoms.values():
        if group[0] != fe_group[0] or element in ("H", "D"):
            continue
        if group != fe_group:
            raise ValueError("extra or fragmented component on heme chain")
        counts[element] = counts.get(element, 0) + 1
        total += 1
    if total != pf.HEM_HEAVY_ATOMS or counts != HEM_FORMULA:
        raise ValueError("incomplete or invalid 43-atom HEM")


def protein_heme_clashes(atoms, protein_chain, heme_chain, fe_id, sg_id, covalent_links=()):
    """Count protein-heme heavy-atom pairs < CLASH_A excluding Fe-SG and explicit covalent links."""
    if not isinstance(covalent_links, (list, tuple)):
        raise ValueError("covalent_links must be a list")
    excluded = {frozenset((fe_id, sg_id))}
    for pair in covalent_links:
        if (not isinstance(pair, (list, tuple)) or len(pair) != 2
                or not all(isinstance(x, str) and x in atoms for x in pair)):
            raise ValueError("invalid covalent_links entry")
        chains = {atoms[pair[0]][0][0], atoms[pair[1]][0][0]}
        if chains != {protein_chain, heme_chain}:
            raise ValueError("covalent_links must connect protein and heme chains")
        excluded.add(frozenset(pair))
    heme_atoms = [(idx, xyz) for idx, (group, element, _, xyz) in atoms.items()
                  if group[0] == heme_chain and element not in ("H", "D")]
    if not heme_atoms:
        raise ValueError("missing heme heavy atoms")
    pad = pf.CLASH_A
    bounds = [(min(p[d] for _, p in heme_atoms) - pad, max(p[d] for _, p in heme_atoms) + pad)
              for d in range(3)]
    protein_atoms = [(idx, xyz) for idx, (group, element, _, xyz) in atoms.items()
                     if group[0] == protein_chain and element not in ("H", "D")
                     and all(lo <= xyz[d] <= hi for d, (lo, hi) in enumerate(bounds))]
    clashes = 0
    for p_id, p_xyz in protein_atoms:
        for h_id, h_xyz in heme_atoms:
            if frozenset((p_id, h_id)) in excluded:
                continue
            if math.dist(p_xyz, h_xyz) < pf.CLASH_A:
                clashes += 1
    return clashes


def is_distal(local):
    """True when ligand centroid and nearest heavy atom lie in the distal hemisphere (z < 0)."""
    if not isinstance(local, dict) or not local:
        raise ValueError("missing local ligand coordinates")
    centroid_z = math.fsum(p[2] for p in local.values()) / len(local)
    nearest_atom = min(local, key=lambda k: (math.hypot(*local[k]), k))
    nearest_z = local[nearest_atom][2]
    return centroid_z < 0 and nearest_z < 0, centroid_z, nearest_z


def inspect_model(atoms, mapping, metrics):
    if not isinstance(mapping, dict) or not isinstance(metrics, dict):
        raise ValueError("mapping and metrics must be JSON objects")
    fe_id, sg_id = mapping["fe"], mapping["sg"]
    if not isinstance(fe_id, str) or not isinstance(sg_id, str):
        raise ValueError("invalid fe or sg mapping")
    ligand_map = mapping["ligand"]
    if (not isinstance(ligand_map, dict) or not ligand_map
            or not all(isinstance(k, str) and isinstance(v, str) for k, v in ligand_map.items())):
        raise ValueError("invalid ligand mapping")
    fe = atoms[fe_id]
    sg = atoms[sg_id]
    ca = [xyz for group, element, name, xyz in atoms.values()
          if group == sg[0] and element == "C" and name == "CA"]
    if len(ca) != 1:
        raise ValueError("expected one axial Cys CA")
    protein_seq = extract_protein_sequence(atoms, sg[0][0])
    validate_heme(atoms, fe[0])
    if protein_heme_clashes(atoms, sg[0][0], fe[0][0], fe_id, sg_id,
                            mapping.get("covalent_links", ())):
        raise ValueError("protein-heme heavy-atom clash")
    origin = fe[3]
    z = unit(sub(sg[3], origin))
    y = unit(cross(z, sub(ca[0], origin)))
    axes = (cross(y, z), y, z)
    ligand = {name: atoms[idx][3] for name, idx in ligand_map.items()}
    local = {name: tuple(sum(a*b for a, b in zip(sub(point, origin), axis))
                         for axis in axes) for name, point in ligand.items()}
    distal, centroid_z, nearest_z = is_distal(local)
    # Independent porphyrin axes. Atom identity comes from CCD labels or
    # an explicit, reviewed crosswalk for exporters that rename atoms.
    labels = ("NA", "NB", "NC", "ND")
    ids = mapping.get("heme_n")
    if ids is None:
        ids = {}
        for key in labels:
            matches = [i for i, a in atoms.items() if a[:3] == (fe[0], "N", key)]
            if len(matches) != 1:
                raise ValueError("need a unique CCD nitrogen crosswalk")
            ids[key] = matches[0]
    if (not isinstance(ids, dict) or set(ids) != set(labels)
            or not all(isinstance(i, str) for i in ids.values())
            or len(set(ids.values())) != 4
            or any(atoms[i][:2] != (fe[0], "N") for i in ids.values())):
        raise ValueError("invalid heme nitrogen mapping")
    na, nb, nc, nd = (atoms[ids[key]][3] for key in labels)
    hx = unit(sub(na, nc))
    hz = unit(cross(hx, unit(sub(nb, nd))))
    heme_axes = (hx, cross(hz, hx), hz)
    heme = {name: tuple(sum(a*b for a, b in zip(sub(point, origin), axis))
                        for axis in heme_axes) for name, point in ligand.items()}
    lig_pts = list(ligand.values())
    pad = pf.CLASH_A
    lig_bounds = [(min(p[d] for p in lig_pts) - pad, max(p[d] for p in lig_pts) + pad)
                  for d in range(3)]
    counts = {}
    for role, chain in (("protein", sg[0][0]), ("heme", fe[0][0])):
        targets = [p for group, element, _, p in atoms.values()
                   if group[0] == chain and element not in ("H", "D")
                   and all(lo <= p[d] <= hi for d, (lo, hi) in enumerate(lig_bounds))]
        counts[role] = sum(math.dist(p, q) < pf.CLASH_A for p in lig_pts for q in targets)
    if sum(counts.values()) != metrics["clashes_lt2A"]:
        raise ValueError("coordinate clash count disagrees with export")
    return dict(digest=coordinate_id(atoms), local=local, heme=heme, clashes=counts,
                distal=distal, centroid_z_A=round(centroid_z, 6),
                nearest_z_A=round(nearest_z, 6),
                sequence_sha256=hashlib.sha256(protein_seq.encode("ascii")).hexdigest())


def compare(reference, candidate, swap=None):
    """Choose one whole-ring assignment. Do not independently fit the ligand."""
    left, right = reference["local"], candidate["local"]
    def errors(permutation):
        return {k: math.dist(left[k], right[permutation.get(k, k)]) for k in sorted(left)}
    direct, flipped = errors({}), errors(SWAP)
    def mse(d):
        return math.fsum(x*x for x in d.values()) / len(d)
    flip = mse(flipped) < mse(direct) if swap is None else swap
    chosen = flipped if flip else direct
    rms, peak = math.sqrt(mse(chosen)), max(chosen.values())
    return dict(swap=flip, rms_A=round(rms, 6), max_A=round(peak, 6),
                worst_atom=max(chosen, key=chosen.get), alert=rms >= pf.RMS_A or peak >= pf.PEAK_A)

def dual_frame(reference, candidate):
    primary = compare(reference, candidate)
    secondary = compare({"local": reference["heme"]}, {"local": candidate["heme"]},
                        swap=primary["swap"])
    return dict(primary, heme=secondary, cys_alert=primary["alert"],
                frame_disagreement=primary["alert"] != secondary["alert"],
                alert=primary["alert"] or secondary["alert"])
