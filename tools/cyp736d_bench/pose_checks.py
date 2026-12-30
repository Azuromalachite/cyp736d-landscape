"""Coordinate evidence for ternary replay. All coordinates are in angstroms."""
import hashlib
import protocol_freeze as pf
import math

SWAP = {"C2p": "C6p", "C6p": "C2p", "C3p": "C5p", "C5p": "C3p"}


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


def inspect_model(atoms, mapping, metrics):
    fe = atoms[mapping["fe"]]
    sg = atoms[mapping["sg"]]
    ca = [xyz for group, element, name, xyz in atoms.values()
          if group == sg[0] and element == "C" and name == "CA"]
    if len(ca) != 1:
        raise ValueError("expected one axial Cys CA")
    origin = fe[3]
    z = unit(sub(sg[3], origin))
    y = unit(cross(z, sub(ca[0], origin)))
    axes = (cross(y, z), y, z)
    ligand = {name: atoms[idx][3] for name, idx in mapping["ligand"].items()}
    local = {name: tuple(sum(a*b for a, b in zip(sub(point, origin), axis))
                         for axis in axes) for name, point in ligand.items()}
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
    if set(ids) != set(labels) or len(set(ids.values())) != 4 or any(
            atoms[i][:2] != (fe[0], "N") for i in ids.values()):
        raise ValueError("invalid heme nitrogen mapping")
    na, nb, nc, nd = (atoms[ids[key]][3] for key in labels)
    hx = unit(sub(na, nc))
    hz = unit(cross(hx, unit(sub(nb, nd))))
    heme_axes = (hx, cross(hz, hx), hz)
    heme = {name: tuple(sum(a*b for a, b in zip(sub(point, origin), axis))
                        for axis in heme_axes) for name, point in ligand.items()}
    counts = {}
    for role, chain in (("protein", sg[0][0]), ("heme", fe[0][0])):
        targets = [p for group, element, _, p in atoms.values()
                   if group[0] == chain and element not in ("H", "D")]
        if len(targets) < 2:
            raise ValueError("missing heavy-atom context")
        counts[role] = sum(math.dist(p, q) < pf.CLASH_A for p in ligand.values() for q in targets)
    if sum(counts.values()) != metrics["clashes_lt2A"]:
        raise ValueError("coordinate clash count disagrees with export")
    return dict(digest=coordinate_id(atoms), local=local, heme=heme, clashes=counts)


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
