# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biopython",
#     "numpy",
#     "pyfamsa",
# ]
# ///
"""PR #22 (NEXT-E/G) bounded existing-data pilot: functional-group convergence & 4-landmark combinatorics.

Executes strictly on existing coordinates and committed sequence tables (zero new inference/docking/MD):
1. Multi-frame hydroxyl audit (24-atom heme macrocycle with chirality & symmetry-invariant propionate
   metrics; 16-aa STR-R01..R03 proximal Cys-loop+L-helix C-alpha core onto 5YLW_A; and rigid I+K+L
   helical-core frame onto 5YLW_A excluding the deformed 8E83 proximal loop) + 12 A Fe-radius
   nearest-hydroxyl control (NA rank when d_Fe > 12 A) + altloc audit + 8E83 SER308 backbone/water
   check for Wang et al. (2022).
2. Topology-verified A/B-ring aromatic (PHE/TYR/TRP 5+6 sub-rings/HIS) and basic (ARG/LYS) pocket
   geometry across all 8 Boltz-2.1 ternary complexes (M2, n=1 each, Fe-S elongation flagged),
   separating equatorial 4'-OH H-bonding from axial pi-face geometry, plus dual-frame Bc_F129/F117
   vs Mt_Y212 comparisons across 8E83 A/B, 5-sample AF3 ensembles, and Boltz-2.1.
3. pyfamsa MSA-verified (EXXR + C464) 4-landmark (T330/L391/I395/S456) state counts and 6-pair
   MI, NMI (MI/min(H1,H2) & MI/sqrt(H1*H2)), Miller-Madow bias correction, and 1,000-shuffle
   within-column permutation null on committed MIN-R01 CYP736 (90%-identity cluster-weighted,
   per-pair renormalized) + explicit committed CYP93/ORTH-3WAY reference crosswalk.
"""

import argparse
import csv
import hashlib
import json
import math
import random
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pyfamsa
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import MMCIFParser

MACROCYCLE_24 = [
    "CHA", "CHB", "CHC", "CHD",
    "C1A", "C2A", "C3A", "C4A", "NA",
    "C1B", "C2B", "C3B", "C4B", "NB",
    "C1C", "C2C", "C3C", "C4C", "NC",
    "C1D", "C2D", "C3D", "C4D", "ND",
]
PROP_OXY = ["O1A", "O2A", "O1D", "O2D"]
OH_ATOMS = {"SER": ("OG", "CB"), "THR": ("OG1", "CB"), "TYR": ("OH", "CZ")}
AROM_SUBRINGS = {
    "PHE": [("ring6", ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"])],
    "TYR": [("ring6", ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"])],
    "HIS": [("ring5", ["CG", "ND1", "CD2", "CE1", "NE2"])],
    "TRP": [
        ("indole5", ["CG", "CD1", "CD2", "NE1", "CE2"]),
        ("indole6", ["CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"]),
    ],
}
BASIC_ATOMS = {
    "ARG": ["NE", "CZ", "NH1", "NH2"],
    "LYS": ["NZ"],
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_rcsb_cif(pdb_id: str, cache_dir: Path, local_dirs: list[Path] | None = None) -> tuple[Path, str]:
    """Local-first lookup, then RCSB HTTPS fetch with UTC timestamp and HTTP status."""
    pdb_l = pdb_id.lower()
    for ld in (local_dirs or []):
        for cand in (ld / f"{pdb_l}.cif", ld / f"pdb_0000{pdb_l}.cif"):
            if cand.is_file() and cand.stat().st_size > 1000:
                return cand, f"local_cache ({cand.name})"
    cache_dir.mkdir(parents=True, exist_ok=True)
    p = cache_dir / f"{pdb_l}.cif"
    if p.is_file() and p.stat().st_size > 1000:
        return p, f"local_cache ({p.name})"
    utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.cif"
    req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        st = r.status
        p.write_bytes(r.read())
    return p, f"RCSB_HTTPS HTTP {st} ({utc})"


def kabsch(P: np.ndarray, Q: np.ndarray):
    """Map P onto Q (N x 3) -> R, t, rmsd (det-safe)."""
    cP, cQ = P.mean(axis=0), Q.mean(axis=0)
    Pc, Qc = P - cP, Q - cQ
    H = Pc.T @ Qc
    U, _, Vt = np.linalg.svd(H)
    det = float(np.linalg.det(Vt.T @ U.T))
    d = -1.0 if det < 0.0 else 1.0
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    t = cQ - cP @ R.T
    aligned = P @ R.T + t
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - Q) ** 2, axis=1))))
    return R, t, rmsd


def get_heme_frame(fe: np.ndarray, macro: np.ndarray, sg: np.ndarray, na: np.ndarray, nb: np.ndarray):
    """Orthonormal 24-atom heme macrocycle frame: origin=Fe, +z=distal, +x toward NA, +y = z x x."""
    assert len(macro) == 24, f"Expected 24 macrocycle atoms, got {len(macro)}"
    mc = macro - macro.mean(axis=0)
    _, _, Vt = np.linalg.svd(mc)
    z = Vt[-1]
    if np.dot(z, fe - sg) < 0:
        z = -z
    z = z / np.linalg.norm(z)
    x_raw = (na - fe) - np.dot(na - fe, z) * z
    x = x_raw / np.linalg.norm(x_raw)
    y = np.cross(z, x)
    y = y / np.linalg.norm(y)
    # Verify pyrrole handedness: sign of dot(NB - Fe, y)
    handedness = "+NB_on_+y" if float(np.dot(nb - fe, y)) >= 0 else "+NB_on_-y_flipped"
    return fe, np.vstack([x, y, z]), handedness


def to_heme_coords(pt: np.ndarray, origin: np.ndarray, basis: np.ndarray) -> np.ndarray:
    return basis @ (pt - origin)


def key_sites_for_label(label: str) -> set[int]:
    if label.startswith("8E83") or label.startswith("MtCYP93C20"):
        return {308, 438}
    if label.startswith("GeCYP93C2"):
        return {310}  # Note: Ge pos 439 is GLN439 (non-hydroxyl), logged separately
    if label.startswith("BcIFS"):
        return {330, 456}
    return set()


def three_to_one(resname: str) -> str:
    mp = {
        "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
        "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
        "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
        "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    }
    return mp.get(resname.strip(), "X")


def extract_chain_seq_and_ca(prot):
    res_list = [r for r in prot.get_residues() if r.id[0] == " " and "CA" in r]
    seq = "".join(three_to_one(r.get_resname()) for r in res_list)
    cas = {i + 1: r["CA"].get_coord().astype(float) for i, r in enumerate(res_list)}
    resnums = {i + 1: r.id[1] for i, r in enumerate(res_list)}
    return seq, cas, resnums


def rigid_core_ca_pairs(ref_seq: str, ref_cas: dict, ref_resnums: dict, mob_seq: str, mob_cas: dict,
                        ref_i_center: int, ref_k_center: int, ref_l_start: int):
    """Map rigid I-helix (center-8..+8), K-helix EXXR (center-4..+8), and L-helix (Cys+2..Cys+14) CA atoms onto 5YLW_A."""
    # Exclude the mobile proximal Cys-loop (Cys-10..Cys+1) so 8E83 loop remodeling does not lever-arm distort the fold!
    target_ref_resnums = (
        set(range(ref_i_center - 8, ref_i_center + 9))
        | set(range(ref_k_center - 4, ref_k_center + 9))
        | set(range(ref_l_start, ref_l_start + 13))
    )
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    al = aligner.align(ref_seq, mob_seq)[0]
    p1, p2 = 0, 0
    P_mob, Q_ref = [], []
    for c1, c2 in zip(al[0], al[1]):
        if c1 != "-":
            p1 += 1
        if c2 != "-":
            p2 += 1
        if c1 != "-" and c2 != "-" and ref_resnums[p1] in target_ref_resnums:
            P_mob.append(mob_cas[p2])
            Q_ref.append(ref_cas[p1])
    return np.array(P_mob), np.array(Q_ref)


def parse_structure_metrics(cif_path: Path, chain_id: str, label: str, evidence_tier: str, heme_state: str):
    parser = MMCIFParser(QUIET=True)
    struct = parser.get_structure(label, str(cif_path))
    model = next(struct.get_models())
    prot = model[chain_id]

    cys_list = [r for r in prot.get_residues() if r.id[0] == " " and r.get_resname().strip() == "CYS" and "SG" in r]
    best_hem, best_cys, best_d = None, None, 1e9
    for ch in model.get_chains():
        for res in ch.get_residues():
            if res.get_resname().strip() in ("HEM", "HEC") and "FE" in res:
                fe_c = res["FE"].get_coord().astype(float)
                for cr in cys_list:
                    d = float(np.linalg.norm(fe_c - cr["SG"].get_coord().astype(float)))
                    if d < best_d:
                        best_d, best_hem, best_cys = d, res, cr
    if best_hem is None or best_cys is None or best_d > 4.0:
        raise RuntimeError(f"No HEM-CYS pair found for {label} chain {chain_id} (min_d={best_d:.3f})")

    axial_cys_num = best_cys.id[1]
    sg = best_cys["SG"].get_coord().astype(float)
    fe = best_hem["FE"].get_coord().astype(float)
    macro = np.array([best_hem[a].get_coord().astype(float) for a in MACROCYCLE_24 if a in best_hem])
    na = best_hem["NA"].get_coord().astype(float)
    nb = best_hem["NB"].get_coord().astype(float)
    origin, basis, handedness = get_heme_frame(fe, macro, sg, na, nb)
    prop_coords = {a: best_hem[a].get_coord().astype(float) for a in PROP_OXY if a in best_hem}
    cga = best_hem["CGA"].get_coord().astype(float) if "CGA" in best_hem else None
    cgd = best_hem["CGD"].get_coord().astype(float) if "CGD" in best_hem else None
    hem_altloc = int(any(a.is_disordered() for a in best_hem.get_atoms()))

    # 16-aa STR-R01..R03 proximal core (Cys-2..Cys+13)
    core_ca = np.array([prot[(" ", axial_cys_num + off, " ")]["CA"].get_coord().astype(float) for off in range(-2, 14)])
    seq_str, seq_cas, seq_rnums = extract_chain_seq_and_ca(prot)

    # Check 8E83 SER308 heavy-atom & water distances to propionates (resolving Wang et al. 2022 ~3.6 A)
    wang_check = None
    if label.startswith("8E83") and (" ", 308, " ") in prot:
        s308 = prot[(" ", 308, " ")]
        all_d = []
        for a in s308.get_atoms():
            if a.element == "H":
                continue
            for pa, pc in prop_coords.items():
                all_d.append((float(np.linalg.norm(a.get_coord().astype(float) - pc)), a.get_name(), pa))
        all_d.sort()
        # Check waters bridging SER308.OG and propionates
        og_c = s308["OG"].get_coord().astype(float)
        waters = []
        for ch in model.get_chains():
            for wr in ch.get_residues():
                if wr.get_resname().strip() == "HOH" and "O" in wr:
                    wc = wr["O"].get_coord().astype(float)
                    d_og = float(np.linalg.norm(wc - og_c))
                    d_pr = min(float(np.linalg.norm(wc - pc)) for pc in prop_coords.values())
                    if d_og <= 4.0 and d_pr <= 4.0:
                        waters.append(f"HOH{wr.id[1]}({ch.id}):OG={d_og:.2f}A,prop={d_pr:.2f}A")
        wang_check = {"min_atom_to_prop": all_d[:3], "bridging_waters": waters}

    # Check GeCYP93C2 pos 439 residue identity explicitly
    ge439_note = ""
    if label.startswith("GeCYP93C2") and (" ", 439, " ") in prot:
        ge439_note = prot[(" ", 439, " ")].get_resname().strip()

    key_pos = key_sites_for_label(label)
    oh_rows = []
    for res in prot.get_residues():
        if res.id[0] != " ":
            continue
        rn = res.get_resname().strip()
        if rn not in OH_ATOMS:
            continue
        oa, base_a = OH_ATOMS[rn]
        if oa not in res or base_a not in res:
            continue
        oc = res[oa].get_coord().astype(float)
        bc = res[base_a].get_coord().astype(float)
        d_fe = float(np.linalg.norm(oc - fe))
        if d_fe > 12.0 and res.id[1] not in key_pos:
            continue
        hc = to_heme_coords(oc, origin, basis)
        vec = oc - bc
        vec = vec / (np.linalg.norm(vec) + 1e-12)
        z_angle = float(math.degrees(math.acos(np.clip(np.dot(vec, basis[2]), -1.0, 1.0))))
        prop_dists = {pa: float(np.linalg.norm(oc - pc)) for pa, pc in prop_coords.items()}
        min_propA = min(prop_dists.get("O1A", 1e9), prop_dists.get("O2A", 1e9))
        min_propD = min(prop_dists.get("O1D", 1e9), prop_dists.get("O2D", 1e9))
        min_prop_atom = min(prop_dists, key=prop_dists.get)
        oh_rows.append({
            "model": label,
            "evidence_tier": evidence_tier,
            "heme_state": heme_state,
            "heme_handedness": handedness,
            "chain": chain_id,
            "resname": rn,
            "resnum": res.id[1],
            "oh_atom": oa,
            "altloc_disordered": int(res[oa].is_disordered() or hem_altloc),
            "within_12A_Fe": int(d_fe <= 12.0),
            "d_fe_A": round(d_fe, 3),
            "heme_x_A": round(float(hc[0]), 3),
            "heme_y_A": round(float(hc[1]), 3),
            "heme_z_distal_A": round(float(hc[2]), 3),
            "in_plane_r_A": round(float(math.hypot(hc[0], hc[1])), 3),
            "vec_to_distal_deg": round(z_angle, 1),
            "min_propA_A": round(min_propA, 3),
            "min_propD_A": round(min_propD, 3),
            "d_CGA_A": round(float(np.linalg.norm(oc - cga)), 3) if cga is not None else "NA",
            "d_CGD_A": round(float(np.linalg.norm(oc - cgd)), 3) if cgd is not None else "NA",
            "min_prop_atom": min_prop_atom,
            "min_prop_dist_A": round(prop_dists[min_prop_atom], 3),
            "d_O1A_A": round(prop_dists.get("O1A", float("nan")), 3),
            "d_O2A_A": round(prop_dists.get("O2A", float("nan")), 3),
            "d_O1D_A": round(prop_dists.get("O1D", float("nan")), 3),
            "d_O2D_A": round(prop_dists.get("O2D", float("nan")), 3),
            "bfactor_or_plddt": round(float(res[oa].get_bfactor()), 2),
            "oc_xyz": oc,
        })
    oh_rows.sort(key=lambda x: x["d_fe_A"])
    rk = 0
    for r in oh_rows:
        if r["within_12A_Fe"]:
            rk += 1
            r["fe_radius_rank"] = str(rk)
        else:
            r["fe_radius_rank"] = "NA"
    return {
        "label": label,
        "evidence_tier": evidence_tier,
        "heme_state": heme_state,
        "heme_handedness": handedness,
        "chain": chain_id,
        "axial_cys": axial_cys_num,
        "fe_sg_A": round(float(np.linalg.norm(fe - sg)), 3),
        "core_ca": core_ca,
        "seq_str": seq_str,
        "seq_cas": seq_cas,
        "seq_rnums": seq_rnums,
        "origin": origin,
        "basis": basis,
        "oh_rows": oh_rows,
        "prot_obj": prot,
        "wang_check": wang_check,
        "ge439_note": ge439_note,
    }


def ring_plane(coords: np.ndarray):
    c = coords.mean(axis=0)
    _, _, Vt = np.linalg.svd(coords - c)
    n = Vt[-1]
    n = n / np.linalg.norm(n)
    return c, n


def classify_flavanone_topology(lig):
    """Identify A-ring, B-ring, and canonical oxygens (O1, O4, O5, O7, O4') purely by bicyclic chromanone graph topology.
    Works identically for both naringenin (5-OH present) and liquiritigenin (5-OH absent).
    """
    atoms = {a.get_name(): a.get_coord().astype(float) for a in lig.get_atoms() if a.element != "H"}
    elem = {a.get_name(): a.element for a in lig.get_atoms() if a.element != "H"}
    names = list(atoms.keys())
    adj = {n: [] for n in names}
    for i, a in enumerate(names):
        for b in names[i + 1 :]:
            if np.linalg.norm(atoms[a] - atoms[b]) < 1.65:
                adj[a].append(b)
                adj[b].append(a)

    # Find all 6-cycles (heavy atoms)
    cycles6 = set()
    for start in names:
        stack = [(start, [start])]
        while stack:
            cur, path = stack.pop()
            if len(path) == 6:
                if start in adj[cur]:
                    cycles6.add(frozenset(path))
                continue
            for nxt in adj[cur]:
                if nxt not in path:
                    stack.append((nxt, path + [nxt]))

    c_only_6 = [rg for rg in cycles6 if all(elem[x] == "C" for x in rg)]
    o_ring_6 = [rg for rg in cycles6 if any(elem[x] == "O" for x in rg)]
    assert len(c_only_6) == 2 and len(o_ring_6) == 1, f"Unexpected flavanone ring counts: C6={len(c_only_6)}, O6={len(o_ring_6)}"
    c_ring = o_ring_6[0]
    a_ring = next(rg for rg in c_only_6 if len(rg & c_ring) == 2)
    b_ring = next(rg for rg in c_only_6 if len(rg & c_ring) == 0)

    # Map canonical oxygen names:
    # O1 = ring oxygen in C-ring; O4 = exocyclic O on C-ring carbon; O4' = O attached to B-ring;
    # O5/O7 = O attached to A-ring (O5 is adjacent to the C-ring C4=O junction carbon; O7 is para to it)
    oxy_map = {}
    o1 = next(x for x in c_ring if elem[x] == "O")
    oxy_map[o1] = "O1"
    c4_candidates = [c for c in c_ring if elem[c] == "C" and any(elem[nb] == "O" and nb not in c_ring for nb in adj[c])]
    c4 = c4_candidates[0]
    o4 = next(nb for nb in adj[c4] if elem[nb] == "O" and nb not in c_ring)
    oxy_map[o4] = "O4"
    for c in b_ring:
        for nb in adj[c]:
            if elem[nb] == "O":
                oxy_map[nb] = "O4'"
    # A-ring junction carbon bonded to C4 is C4a
    c4a = next(c for c in (a_ring & c_ring) if c4 in adj[c])
    for c in a_ring:
        for nb in adj[c]:
            if elem[nb] == "O" and nb != o1:
                if c4a in adj[c]:
                    oxy_map[nb] = "O5"
                else:
                    oxy_map[nb] = "O7"
    return atoms, {"A_ring": sorted(a_ring), "B_ring": sorted(b_ring)}, oxy_map


def audit_boltz_aromatics_one(cif_path: Path, model_label: str, prot_chain: str = "A"):
    """Enumerate PHE/TYR/TRP(5+6)/HIS <=7A and ARG/LYS <=6A with axial vs equatorial geometry."""
    parser = MMCIFParser(QUIET=True)
    struct = parser.get_structure(model_label, str(cif_path))
    model = next(struct.get_models())
    prot = model[prot_chain]

    cys_list = [r for r in prot.get_residues() if r.id[0] == " " and r.get_resname().strip() == "CYS" and "SG" in r]
    fe_sg = 1e9
    for ch in model.get_chains():
        for r in ch.get_residues():
            if r.get_resname().strip() in ("HEM", "HEC") and "FE" in r:
                fe_c = r["FE"].get_coord().astype(float)
                fe_sg = min(fe_sg, min(float(np.linalg.norm(fe_c - c["SG"].get_coord().astype(float))) for c in cys_list))

    lig = None
    for ch in model.get_chains():
        for r in ch.get_residues():
            rn = r.get_resname().strip()
            if r.id[0] != " " and rn not in ("HEM", "HEC", "HOH", "SO4") and len(list(r.get_atoms())) >= 15:
                lig = r
                break
        if lig is not None:
            break
    if lig is None:
        raise RuntimeError(f"No non-HEM ligand found in {cif_path}")

    atoms, ring_map, oxy_map = classify_flavanone_topology(lig)
    lig_oxy = {oxy_map.get(a, a): atoms[a] for a in oxy_map}

    arom_rows = []
    basic_rows = []
    for ring_name, r_atoms in sorted(ring_map.items()):
        rcoords = np.array([atoms[a] for a in r_atoms])
        rc, rn = ring_plane(rcoords)
        for res in prot.get_residues():
            if res.id[0] != " ":
                continue
            resname = res.get_resname().strip()
            if resname in AROM_SUBRINGS:
                for sub_label, sub_atoms in AROM_SUBRINGS[resname]:
                    p_atoms = [res[a].get_coord().astype(float) for a in sub_atoms if a in res]
                    if len(p_atoms) < len(sub_atoms):
                        continue
                    pcoords = np.array(p_atoms)
                    min_d = float(min(np.linalg.norm(pa - la) for pa in pcoords for la in rcoords))
                    if min_d > 7.0:
                        continue
                    pc, pn = ring_plane(pcoords)
                    c_dist = float(np.linalg.norm(pc - rc))
                    acute = float(math.degrees(math.acos(min(1.0, abs(float(np.dot(pn, rn)))))))
                    v = pc - rc
                    p_sep_lig = abs(float(np.dot(v, rn)))
                    lat_off_lig = float(math.sqrt(max(0.0, c_dist ** 2 - p_sep_lig ** 2)))
                    p_sep_prot = abs(float(np.dot(-v, pn)))
                    lat_off_prot = float(math.sqrt(max(0.0, c_dist ** 2 - p_sep_prot ** 2)))
                    polar_note = ""
                    if resname == "TYR" and "OH" in res and lig_oxy:
                        ohc = res["OH"].get_coord().astype(float)
                        bo, bd = min(((on, float(np.linalg.norm(ohc - oc))) for on, oc in lig_oxy.items()), key=lambda x: x[1])
                        polar_note = f"TYR_OH->{bo}:{bd:.3f}A"
                    elif resname == "HIS" and lig_oxy:
                        h_pol = []
                        for hn in ("ND1", "NE2"):
                            if hn in res:
                                hc = res[hn].get_coord().astype(float)
                                bo, bd = min(((on, float(np.linalg.norm(hc - oc))) for on, oc in lig_oxy.items()), key=lambda x: x[1])
                                h_pol.append(f"{hn}->{bo}:{bd:.3f}A")
                        polar_note = ";".join(h_pol) + " (His microstate HID/HIE/HIP unmodeled)"
                    arom_rows.append({
                        "model": model_label,
                        "evidence_tier": "M2",
                        "fe_sg_A": round(fe_sg, 3),
                        "ligand_ring": ring_name,
                        "resname": resname,
                        "resnum": res.id[1],
                        "subring": sub_label,
                        "within_5A": int(min_d <= 5.0),
                        "within_6A": int(min_d <= 6.0),
                        "within_7A": int(min_d <= 7.0),
                        "min_ring_atom_dist_A": round(min_d, 3),
                        "centroid_dist_A": round(c_dist, 3),
                        "acute_interplane_deg": round(acute, 1),
                        "plane_sep_lig_frame_A": round(p_sep_lig, 3),
                        "lat_off_lig_frame_A": round(lat_off_lig, 3),
                        "plane_sep_prot_frame_A": round(p_sep_prot, 3),
                        "lat_off_prot_frame_A": round(lat_off_prot, 3),
                        "polar_atom_note": polar_note,
                    })
            elif resname in BASIC_ATOMS:
                b_atoms = [(a, res[a].get_coord().astype(float)) for a in BASIC_ATOMS[resname] if a in res]
                if not b_atoms:
                    continue
                best_a, best_c = min(b_atoms, key=lambda x: float(np.linalg.norm(x[1] - rc)))
                best_d = float(np.linalg.norm(best_c - rc))
                if best_d <= 6.0:
                    v = best_c - rc
                    ax_z = abs(float(np.dot(v, rn)))
                    lat_r = float(math.sqrt(max(0.0, best_d ** 2 - ax_z ** 2)))
                    elev_deg = float(math.degrees(math.atan2(ax_z, lat_r + 1e-12)))
                    # Check closest ligand oxygen (e.g., equatorial 4'-OH H-bond!)
                    bo, bd = min(((on, float(np.linalg.norm(best_c - oc))) for on, oc in lig_oxy.items()), key=lambda x: x[1])
                    geom_class = "axial_pi_face_candidate" if (elev_deg >= 45.0 and lat_r <= 2.5) else "equatorial_or_offset_polar"
                    basic_rows.append({
                        "model": model_label,
                        "evidence_tier": "M2",
                        "fe_sg_A": round(fe_sg, 3),
                        "ligand_ring": ring_name,
                        "resname": resname,
                        "resnum": res.id[1],
                        "basic_atom": best_a,
                        "dist_to_ring_centroid_A": round(best_d, 3),
                        "axial_elev_A": round(ax_z, 3),
                        "lateral_offset_A": round(lat_r, 3),
                        "elevation_deg": round(elev_deg, 1),
                        "nearest_lig_O": f"{bo}:{bd:.3f}A",
                        "geometry_class": geom_class,
                    })
    arom_rows.sort(key=lambda x: (x["ligand_ring"], x["min_ring_atom_dist_A"]))
    return arom_rows, basic_rows


def mutual_info_stats(pairs: list[tuple[str, str]], weights: list[float], n_perm: int = 1000, seed: int = 42):
    """Compute raw & weighted H1, H2, MI, NMI_min, NMI_geom, Miller-Madow bias-corrected MI, and within-column permutation null."""
    def _calc(pts, wts):
        tot = sum(wts)
        if tot <= 0:
            return 0.0, 0.0, 0.0, 0, 0, 0
        cx, cy, cxy = Counter(), Counter(), Counter()
        for (x, y), w in zip(pts, wts):
            cx[x] += w
            cy[y] += w
            cxy[(x, y)] += w
        hx = -sum((v / tot) * math.log2(v / tot) for v in cx.values() if v > 0)
        hy = -sum((v / tot) * math.log2(v / tot) for v in cy.values() if v > 0)
        mi = 0.0
        for (x, y), v in cxy.items():
            pxy = v / tot
            mi += pxy * math.log2(pxy / ((cx[x] / tot) * (cy[y] / tot)))
        return hx, hy, max(0.0, mi), len(cx), len(cy), len(cxy)

    n = len(pairs)
    hx_r, hy_r, mi_r, kx, ky, kxy = _calc(pairs, [1.0] * n)
    hx_w, hy_w, mi_w, _, _, _ = _calc(pairs, weights)
    # Kish effective sample size on the active pair
    sw = sum(weights)
    sw2 = sum(w * w for w in weights)
    kish_neff = (sw * sw / sw2) if sw2 > 0 else 0.0
    # Miller-Madow plug-in bias estimate on raw counts: (kxy - kx - ky + 1) / (2 * N * ln 2)
    mm_bias_raw = max(0.0, (kxy - kx - ky + 1) / (2.0 * n * math.log(2.0))) if n > 0 else 0.0
    mi_raw_mm = max(0.0, mi_r - mm_bias_raw)
    nmi_min_r = mi_r / min(hx_r, hy_r) if min(hx_r, hy_r) > 0 else 0.0
    nmi_min_w = mi_w / min(hx_w, hy_w) if min(hx_w, hy_w) > 0 else 0.0
    nmi_geom_w = mi_w / math.sqrt(hx_w * hy_w) if (hx_w > 0 and hy_w > 0) else 0.0

    # Within-column permutation null (destroys pairing while preserving exact marginal states & weights)
    rng = random.Random(seed)
    xs = [p[0] for p in pairs]
    ys = [p[1] for p in pairs]
    perm_mis = []
    for _ in range(n_perm):
        ys_shuf = ys[:]
        rng.shuffle(ys_shuf)
        _, _, p_mi, _, _, _ = _calc(list(zip(xs, ys_shuf)), weights)
        perm_mis.append(p_mi)
    p_mean = float(np.mean(perm_mis))
    p_sd = float(np.std(perm_mis, ddof=1)) if len(perm_mis) > 1 else 0.0
    z_perm = (mi_w - p_mean) / p_sd if p_sd > 1e-9 else 0.0
    return {
        "n_raw": n,
        "kx_states": kx,
        "ky_states": ky,
        "kxy_cells": kxy,
        "n_clusters_sum_w": round(sw, 2),
        "kish_n_eff": round(kish_neff, 2),
        "H_site1_raw_bits": round(hx_r, 4),
        "H_site2_raw_bits": round(hy_r, 4),
        "MI_raw_bits": round(mi_r, 4),
        "MI_raw_MM_corrected_bits": round(mi_raw_mm, 4),
        "NMI_min_raw": round(nmi_min_r, 4),
        "H_site1_wt_bits": round(hx_w, 4),
        "H_site2_wt_bits": round(hy_w, 4),
        "MI_wt_bits": round(mi_w, 4),
        "NMI_min_wt": round(nmi_min_w, 4),
        "NMI_geom_wt": round(nmi_geom_w, 4),
        "perm1000_null_MI_wt_mean": round(p_mean, 4),
        "perm1000_null_MI_wt_sd": round(p_sd, 4),
        "MI_wt_excess_over_perm": round(mi_w - p_mean, 4),
        "z_vs_perm1000_unphylogenetic": round(z_perm, 2),
    }


def cluster_90pct_weights(aligned_seqs: list[str], threshold: float = 0.90) -> list[float]:
    """Greedy single-linkage-like 90% aligned-residue identity clustering (CD-HIT style on MSA columns)."""
    n = len(aligned_seqs)
    reps = []  # list of (rep_seq, member_indices)
    for idx, s in enumerate(aligned_seqs):
        placed = False
        for rep_s, members in reps:
            matches = sum(1 for a, b in zip(s, rep_s) if a != "-" and b != "-" and a == b)
            ung = sum(1 for a, b in zip(s, rep_s) if a != "-" and b != "-")
            if ung > 0 and (matches / ung) >= threshold:
                members.append(idx)
                placed = True
                break
        if not placed:
            reps.append((s, [idx]))
    weights = [0.0] * n
    for _, members in reps:
        w = 1.0 / len(members)
        for m in members:
            weights[m] = w
    return weights


def run_landmark_evolution_pilot(repo_root: Path):
    """pyfamsa MSA-verified (EXXR + C464) 4-landmark audit on MIN-R01 CYP736 (90%-identity cluster-weighted)."""
    seed_p = repo_root / "MIN-R01/min_r01_curated_seeds.fasta"
    u250_p = repo_root / "MIN-R01/uniprot_cyp736_250.json"
    fa = seed_p.read_text(encoding="utf-8")
    cur, recs = None, {}
    for ln in fa.splitlines():
        if ln.startswith(">"):
            cur = ln[1:].strip()
            recs[cur] = []
        elif cur:
            recs[cur].append(ln.strip())
    bcifs = next("".join(v).upper().rstrip("*") for k, v in recs.items() if "WYV92565" in k)

    u250 = json.loads(u250_p.read_text(encoding="utf-8"))["results"]
    raw_entries = [("BcIFS_REF", "Iris domestica", bcifs, hashlib.sha256(bcifs.encode()).hexdigest()[:12])]
    seen_sha = {hashlib.sha256(bcifs.encode()).hexdigest()[:12]}
    for e in u250:
        acc = e["accession"]
        seq_raw = e.get("sequence", "")
        seq = (seq_raw.get("value", "") if isinstance(seq_raw, dict) else str(seq_raw)).upper().rstrip("*")
        org_raw = e.get("organism", "")
        org = org_raw.get("scientificName", "") if isinstance(org_raw, dict) else str(org_raw)
        if not (450 <= len(seq) <= 600):
            continue
        sha = hashlib.sha256(seq.encode("ascii")).hexdigest()[:12]
        if sha in seen_sha:
            continue
        seen_sha.add(sha)
        raw_entries.append((acc, org, seq, sha))

    # Build true pyfamsa MSA (AGENTS.md Invariant 2)
    pf_seqs = [pyfamsa.Sequence(acc.encode(), seq.encode()) for acc, _, seq, _ in raw_entries]
    msa = pyfamsa.Aligner(threads=2).align(pf_seqs)
    aln_map = {s.id.decode(): s.sequence.decode() for s in msa}
    bc_aln = aln_map["BcIFS_REF"]
    # Map 1-based BcIFS positions to MSA columns
    bc_col = {}
    p = 0
    for ci, ch in enumerate(bc_aln):
        if ch != "-":
            p += 1
            bc_col[p] = ci
    # Verify BcIFS landmarks in MSA: K-helix EXXR = E383..R386, C464 = C
    assert bcifs[382] == "E" and bcifs[385] == "R" and bcifs[463] == "C", "BcIFS EXXR/C464 anchor mismatch"
    sites = [(330, "T330"), (391, "L391"), (395, "I395"), (456, "S456")]

    seq_rows = []
    excluded_no_exxr_or_c464 = 0
    for acc, org, seq, sha in raw_entries[1:]:
        a = aln_map[acc]
        # Verify BOTH canonical K-helix EXXR (E at 383, R at 386) AND axial Cys at 464 via MSA!
        if a[bc_col[464]] != "C" or a[bc_col[383]] != "E" or a[bc_col[386]] != "R":
            excluded_no_exxr_or_c464 += 1
            continue
        vals = {lbl: a[bc_col[pos]] for pos, lbl in sites}
        combo = "-".join(vals[lbl] for _, lbl in sites)
        seq_rows.append({
            "accession": acc,
            "organism": org,
            "sha256_12": sha,
            "length": len(seq),
            "aligned_seq": a,
            "T330": vals["T330"],
            "L391": vals["L391"],
            "I395": vals["I395"],
            "S456": vals["S456"],
            "combo_4site": combo,
        })

    weights_all = cluster_90pct_weights([r["aligned_seq"] for r in seq_rows], threshold=0.90)
    tot_w = sum(weights_all)
    combo_raw = Counter(r["combo_4site"] for r in seq_rows)
    combo_wt = Counter()
    for r, w in zip(seq_rows, weights_all):
        combo_wt[r["combo_4site"]] += w
    policy_str = "pyfamsa_MSA_EXXR_and_C464_verified_90pct_id_cluster_weighted"
    combo_rows = [
        {
            "family_panel": "CYP736_uniprot250_capped_450_600aa_EXXR_C464",
            "evidence_tier": "H",
            "alignment_policy": policy_str,
            "combo_T330_L391_I395_S456": k,
            "raw_count": v,
            "raw_frac": round(v / len(seq_rows), 4),
            "cluster90_weighted_count": round(combo_wt[k], 3),
            "cluster90_weighted_frac": round(combo_wt[k] / tot_w, 4),
        }
        for k, v in combo_raw.most_common()
    ]

    pairs_6 = [
        ("L391", "I395"),
        ("T330", "I395"),
        ("T330", "S456"),
        ("I395", "S456"),
        ("L391", "S456"),
        ("T330", "L391"),
    ]
    mi_rows = []
    for idx, (a, b) in enumerate(pairs_6):
        sub = [r for r in seq_rows if r[a] != "-" and r[b] != "-"]
        pts = [(r[a], r[b]) for r in sub]
        # Recompute exact 90%-identity cluster weights on the gap-free subset so weights stay exact!
        wts = cluster_90pct_weights([r["aligned_seq"] for r in sub], threshold=0.90)
        st = mutual_info_stats(pts, wts, n_perm=1000, seed=42 + idx)
        mi_rows.append({
            "family_panel": "CYP736_uniprot250_capped_450_600aa_EXXR_C464",
            "evidence_tier": "H",
            "alignment_policy": policy_str,
            "pair": f"{a}/{b}",
            "n_missing_gap": len(seq_rows) - len(sub),
            **st,
        })
    seq_manifest = [
        {"archive_id": "MIN-R01/uniprot_cyp736_250.json", "category": "H_sequence_panel", "status": "available", "sha256_12": sha256_file(u250_p)[:12], "note": f"{len(seq_rows)} EXXR+C464 full-length seqs ({excluded_no_exxr_or_c464} excluded)"},
        {"archive_id": "MIN-R01/min_r01_curated_seeds.fasta", "category": "H_sequence_reference", "status": "available", "sha256_12": sha256_file(seed_p)[:12], "note": "BcIFS WYV92565.1 reference numbering anchor"},
        {"archive_id": "CYP93_broad_uniprot_panel", "category": "H_sequence_panel", "status": "missing_not_yet_committed", "sha256_12": "", "note": "Broad CYP93 family snapshot not committed in Git; only reference crosswalk enzymes (MtCYP93C20, GeCYP93C2, OsCYP93G1/G2) are available"},
    ]
    return combo_rows, mi_rows, seq_manifest, excluded_no_exxr_or_c464


def write_tsv(path: Path, rows: list[dict]):
    if not rows:
        return
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    default_root = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser(description="PR #22 (NEXT-E/G) bounded existing-data functional-group convergence pilot.")
    ap.add_argument("--repo-root", type=Path, default=default_root)
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--af3-panel-dir", type=Path, default=None, help="Directory with fold_*_hem/ subdirs containing *_model_0..4.cif")
    ap.add_argument("--boltz-panel-dir", type=Path, default=None, help="Directory with boltz21_panel_out subdirs")
    ap.add_argument("--boltz-wt-cif", type=Path, default=None, help="Path to BcIFS WT Boltz-2.1 ternary CIF")
    ap.add_argument("--cif-cache", type=Path, default=None)
    ap.add_argument("--allow-partial", action="store_true", help="Allow writing partial tables when external AF3/Boltz archives are omitted")
    args = ap.parse_args()

    out_dir = args.out_dir or (args.repo_root / "NEXT-E" / "results")
    if not args.allow_partial and (args.af3_panel_dir is None or args.boltz_panel_dir is None or args.boltz_wt_cif is None):
        raise SystemExit(
            "Refusing to overwrite NEXT-E/results/ with partial inputs: supply --af3-panel-dir, --boltz-panel-dir, "
            "and --boltz-wt-cif (or pass --allow-partial with a separate --out-dir)."
        )
    out_dir.mkdir(parents=True, exist_ok=True)
    cif_cache = args.cif_cache or (args.repo_root / "results" / "pr22_cif_cache")

    manifest_rows = []
    local_pdb_dirs = [args.repo_root / "STR-R01" / "structures", args.repo_root / "STR-R02" / "structures"]
    p_5ylw, src_5ylw = fetch_rcsb_cif("5YLW", cif_cache, local_pdb_dirs)
    p_8e83, src_8e83 = fetch_rcsb_cif("8E83", cif_cache, local_pdb_dirs)
    manifest_rows.append({"archive_id": "5YLW", "category": "E1_crystal", "status": "available", "sha256_12": sha256_file(p_5ylw)[:12], "note": f"Canonical plant P450 reference (Salvia miltiorrhiza CYP76AH1); {src_5ylw}"})
    manifest_rows.append({"archive_id": "8E83", "category": "E1_crystal", "status": "available", "sha256_12": sha256_file(p_8e83)[:12], "note": f"MtCYP93C20 displaced-heme crystal, chains A and B separate; {src_8e83}"})

    m_5ylw = parse_structure_metrics(p_5ylw, "A", "5YLW_A", "E1", "canonical")
    m_8e83a = parse_structure_metrics(p_8e83, "A", "8E83_A", "E1", "displaced_heme_chainA")
    m_8e83b = parse_structure_metrics(p_8e83, "B", "8E83_B", "E1", "displaced_heme_chainB")
    models = [m_5ylw, m_8e83a, m_8e83b]

    # Measure exact per-chain heme plane tilt of 8E83 A/B relative to 5YLW_A in the 16-aa proximal frame
    for mc in (m_8e83a, m_8e83b):
        R16, _, _ = kabsch(mc["core_ca"], m_5ylw["core_ca"])
        z_rot = R16 @ mc["basis"][2]
        tilt = float(math.degrees(math.acos(np.clip(abs(float(np.dot(z_rot, m_5ylw["basis"][2]))), -1.0, 1.0))))
        mc["heme_tilt_vs_5ylw_16aa_deg"] = round(tilt, 2)
        for r in mc["oh_rows"]:
            r["heme_state"] = f"displaced_tilt_{tilt:.2f}deg"

    af3_targets = [
        ("BcIFS_AF3_HEM", "fold_bcifs_wyv92565_hem"),
        ("MtCYP93C20_AF3_HEM", "fold_mtcyp93c20_a0a072umr6_hem"),
        ("GeCYP93C2_AF3_HEM", "fold_gecyp93c2_q9sxs3_hem"),
    ]
    for prefix, subdir in af3_targets:
        d = (args.af3_panel_dir / subdir) if args.af3_panel_dir else None
        found = sorted(d.glob("*_model_*.cif")) if (d and d.is_dir()) else []
        if not found:
            manifest_rows.append({"archive_id": prefix, "category": "M2_AF3_5sample", "status": "missing_external_archive", "sha256_12": "", "note": f"Expected under --af3-panel-dir/{subdir}"})
            continue
        for p in found:
            idx = p.stem.split("_model_")[-1]
            lbl = f"{prefix}_m{idx}"
            models.append(parse_structure_metrics(p, "A", lbl, "M2", "canonical_af3_template_guided"))
            manifest_rows.append({"archive_id": lbl, "category": "M2_AF3_5sample", "status": "available", "sha256_12": sha256_file(p)[:12], "note": p.name})

    boltz_specs = [
        ("BcIFS_WT_2SNAR_boltz21", args.boltz_wt_cif),
        ("BcIFS_WT_2RNAR_boltz21", args.boltz_panel_dir / "bcifs_hem_2r_nar/bcifs_hem_2r_nar_model.cif" if args.boltz_panel_dir else None),
        ("BcIFS_D322A_2SNAR_boltz21", args.boltz_panel_dir / "bcifs_d322a_hem_2s_nar/bcifs_d322a_hem_2s_nar_model.cif" if args.boltz_panel_dir else None),
        ("BcIFS_L391A_2SNAR_boltz21", args.boltz_panel_dir / "bcifs_l391a_hem_2s_nar/bcifs_l391a_hem_2s_nar_model.cif" if args.boltz_panel_dir else None),
        ("BcIFS_V326A_2SNAR_boltz21", args.boltz_panel_dir / "bcifs_v326a_hem_2s_nar/bcifs_v326a_hem_2s_nar_model.cif" if args.boltz_panel_dir else None),
        ("MtCYP93C20_2SNAR_boltz21", args.boltz_panel_dir / "mtcyp93c20_hem_2s_nar/mtcyp93c20_hem_2s_nar_model.cif" if args.boltz_panel_dir else None),
        ("GeCYP93C2_2SNAR_boltz21", args.boltz_panel_dir / "gecyp93c2_hem_2s_nar/gecyp93c2_hem_2s_nar_model.cif" if args.boltz_panel_dir else None),
        ("SaCYP736A107_2SNAR_boltz21", args.boltz_panel_dir / "sacyp736a107_hem_2s_nar/sacyp736a107_hem_2s_nar_model.cif" if args.boltz_panel_dir else None),
    ]
    arom_all, basic_all = [], []
    model_by_label = {m["label"]: m for m in models}
    for blbl, bp in boltz_specs:
        if bp is None or not bp.is_file():
            manifest_rows.append({"archive_id": blbl, "category": "M2_Boltz21_ternary", "status": "missing_external_archive", "sha256_12": "", "note": "Boltz-2.1 CIF not provided"})
            continue
        manifest_rows.append({"archive_id": blbl, "category": "M2_Boltz21_ternary", "status": "available", "sha256_12": sha256_file(bp)[:12], "note": f"{bp.name}; Fe-S elongation artifact"})
        if blbl in ("BcIFS_WT_2SNAR_boltz21", "MtCYP93C20_2SNAR_boltz21", "GeCYP93C2_2SNAR_boltz21"):
            m_b = parse_structure_metrics(bp, "A", blbl, "M2", "boltz21_fe_s_elongated")
            models.append(m_b)
            model_by_label[blbl] = m_b
        arows, brows = audit_boltz_aromatics_one(bp, blbl)
        arom_all.extend(arows)
        basic_all.extend(brows)

    # Frame 1 (proximal 16-aa Cys-2..Cys+13 onto 5YLW_A) AND Frame 2 (rigid I+K+L helical core onto 5YLW_A, excluding deformed Cys-loop)
    # On 5YLW_A: I-helix Thr302 (302), K-helix EXXR Glu355 (355), L-helix Cys437+2 (439)
    ref_core = m_5ylw["core_ca"]
    all_oh = []
    key_oh = {}
    prox_xform = {}
    rigid_xform = {}
    for m in models:
        R_p, t_p, rmsd_p = kabsch(m["core_ca"], ref_core)
        prox_xform[m["label"]] = (R_p, t_p, rmsd_p)
        P_rig, Q_rig = rigid_core_ca_pairs(
            m_5ylw["seq_str"], m_5ylw["seq_cas"], m_5ylw["seq_rnums"],
            m["seq_str"], m["seq_cas"],
            ref_i_center=302, ref_k_center=355, ref_l_start=m_5ylw["axial_cys"] + 2,
        )
        R_r, t_r, rmsd_r = kabsch(P_rig, Q_rig)
        rigid_xform[m["label"]] = (R_r, t_r, rmsd_r, len(P_rig))
        for r in m["oh_rows"]:
            oc_prox = r["oc_xyz"] @ R_p.T + t_p
            oc_rigid = r["oc_xyz"] @ R_r.T + t_r
            r["prox16_rmsd_vs_5ylw_A"] = round(rmsd_p, 3)
            r["rigid_ikl_rmsd_vs_5ylw_A"] = round(rmsd_r, 3)
            r["rigid_ikl_n_ca"] = len(P_rig)
            r["fe_sg_A"] = m["fe_sg_A"]
            if r["resnum"] in key_sites_for_label(m["label"]):
                key_oh[(m["label"], r["resnum"])] = (
                    np.array([r["heme_x_A"], r["heme_y_A"], r["heme_z_distal_A"]]),
                    oc_prox,
                    oc_rigid,
                    r,
                )
            all_oh.append({k: v for k, v in r.items() if k != "oc_xyz"})

    # All 5x5 AF3 cross-pairs + 8E83 A/B + Boltz-2.1 (including MtCYP93C20_2SNAR T438!)
    comp_rows = []
    legume_sources = (
        [("8E83_A", 308, "Mt_S308"), ("8E83_A", 438, "Mt_T438"), ("8E83_B", 308, "Mt_S308"), ("8E83_B", 438, "Mt_T438")]
        + [(f"MtCYP93C20_AF3_HEM_m{i}", 308, "Mt_S308") for i in range(5)]
        + [(f"MtCYP93C20_AF3_HEM_m{i}", 438, "Mt_T438") for i in range(5)]
        + [(f"GeCYP93C2_AF3_HEM_m{i}", 310, "Ge_S310") for i in range(5)]
        + [("MtCYP93C20_2SNAR_boltz21", 308, "Mt_S308"), ("MtCYP93C20_2SNAR_boltz21", 438, "Mt_T438"), ("GeCYP93C2_2SNAR_boltz21", 310, "Ge_S310")]
    )
    bc_models = [m["label"] for m in models if m["label"].startswith("BcIFS")]
    for l_mod, l_pos, l_site in legume_sources:
        if (l_mod, l_pos) not in key_oh:
            continue
        h1, p1, rig1, r1 = key_oh[(l_mod, l_pos)]
        for bc_mod in bc_models:
            for bc_pos, bc_site in ((456, "Bc_S456"), (330, "Bc_T330")):
                if (bc_mod, bc_pos) not in key_oh:
                    continue
                h2, p2, rig2, r2 = key_oh[(bc_mod, bc_pos)]
                comp_rows.append({
                    "legume_model": l_mod,
                    "legume_tier": r1["evidence_tier"],
                    "legume_fe_sg_A": r1["fe_sg_A"],
                    "legume_site": l_site,
                    "bc_model": bc_mod,
                    "bc_tier": r2["evidence_tier"],
                    "bc_fe_sg_A": r2["fe_sg_A"],
                    "bc_site": bc_site,
                    "heme_frame_OH_disp_A": round(float(np.linalg.norm(h1 - h2)), 3),
                    "prox16_frame_OH_disp_A": round(float(np.linalg.norm(p1 - p2)), 3),
                    "rigid_ikl_frame_OH_disp_A": round(float(np.linalg.norm(rig1 - rig2)), 3),
                    "legume_heme_z_A": r1["heme_z_distal_A"],
                    "bc_heme_z_A": r2["heme_z_distal_A"],
                    "legume_d_fe_A": r1["d_fe_A"],
                    "bc_d_fe_A": r2["d_fe_A"],
                    "legume_min_prop_A": r1["min_prop_dist_A"],
                    "bc_min_prop_A": r2["min_prop_dist_A"],
                })

    # Dual-frame + rigid-core Bc_F129/F117 vs Mt_Y212 across 8E83 A/B, 5-sample AF3, and Boltz-2.1
    f129_y212_rows = []
    bc_arom_models = [m for m in models if m["label"].startswith("BcIFS_AF3_HEM_m") or m["label"] == "BcIFS_WT_2SNAR_boltz21"]
    mt_arom_models = [m for m in models if m["label"] in ("8E83_A", "8E83_B", "MtCYP93C20_2SNAR_boltz21") or m["label"].startswith("MtCYP93C20_AF3_HEM_m")]
    for mbc in bc_arom_models:
        Rp_b, tp_b, _ = prox_xform[mbc["label"]]
        Rr_b, tr_b, _, _ = rigid_xform[mbc["label"]]
        for bc_rnum in (129, 117):
            bc_res = mbc["prot_obj"][(" ", bc_rnum, " ")]
            bc_c = np.mean([bc_res[a].get_coord().astype(float) for a in AROM_SUBRINGS["PHE"][0][1]], axis=0)
            bc_h = to_heme_coords(bc_c, mbc["origin"], mbc["basis"])
            bc_p = bc_c @ Rp_b.T + tp_b
            bc_rig = bc_c @ Rr_b.T + tr_b
            for mmt in mt_arom_models:
                # Keep table compact: compare AF3 m0..m4 vs m0..m4 (all 25 pairs for F129, m0 for F117) and all E1/Boltz pairs
                if "AF3" in mbc["label"] and "AF3" in mmt["label"] and bc_rnum == 117 and not (mbc["label"].endswith("_m0") and mmt["label"].endswith("_m0")):
                    continue
                if "AF3" in mbc["label"] and mmt["label"] == "MtCYP93C20_2SNAR_boltz21":
                    continue
                if mbc["label"] == "BcIFS_WT_2SNAR_boltz21" and "AF3" in mmt["label"]:
                    continue
                Rp_m, tp_m, _ = prox_xform[mmt["label"]]
                Rr_m, tr_m, _, _ = rigid_xform[mmt["label"]]
                mt_res = mmt["prot_obj"][(" ", 212, " ")]
                mt_c = np.mean([mt_res[a].get_coord().astype(float) for a in AROM_SUBRINGS["TYR"][0][1]], axis=0)
                mt_h = to_heme_coords(mt_c, mmt["origin"], mmt["basis"])
                mt_p = mt_c @ Rp_m.T + tp_m
                mt_rig = mt_c @ Rr_m.T + tr_m
                f129_y212_rows.append({
                    "bc_model": mbc["label"],
                    "bc_tier": mbc["evidence_tier"],
                    "bc_fe_sg_A": mbc["fe_sg_A"],
                    "bc_aromatic": f"Bc_PHE{bc_rnum}",
                    "mt_model": mmt["label"],
                    "mt_tier": mmt["evidence_tier"],
                    "mt_fe_sg_A": mmt["fe_sg_A"],
                    "mt_aromatic": "Mt_TYR212",
                    "heme_frame_centroid_disp_A": round(float(np.linalg.norm(bc_h - mt_h)), 3),
                    "prox16_frame_centroid_disp_A": round(float(np.linalg.norm(bc_p - mt_p)), 3),
                    "rigid_ikl_frame_centroid_disp_A": round(float(np.linalg.norm(bc_rig - mt_rig)), 3),
                    "bc_heme_z_A": round(float(bc_h[2]), 3),
                    "mt_heme_z_A": round(float(mt_h[2]), 3),
                })

    combo_rows, mi_rows, seq_manifest, n_excl = run_landmark_evolution_pilot(args.repo_root)
    manifest_rows.extend(seq_manifest)

    write_tsv(out_dir / "functional_group_archive_manifest.tsv", manifest_rows)
    write_tsv(out_dir / "functional_group_hydroxyl_12A_atlas.tsv", all_oh)
    write_tsv(out_dir / "functional_group_hydroxyl_dual_frame.tsv", comp_rows)
    write_tsv(out_dir / "functional_group_aromatic_8panel.tsv", arom_all)
    write_tsv(out_dir / "functional_group_basic_ring_proximity_8panel.tsv", basic_all)
    write_tsv(out_dir / "functional_group_f129_y212_dual_frame.tsv", f129_y212_rows)
    write_tsv(out_dir / "functional_group_cyp736_4site_combos.tsv", combo_rows)
    write_tsv(out_dir / "functional_group_cyp736_4site_mi.tsv", mi_rows)

    print(f"[DONE] Wrote 8 upgraded TSV tables to {out_dir}")
    print(f"  8E83_A tilt={m_8e83a['heme_tilt_vs_5ylw_16aa_deg']} deg, rigid_ikl_rmsd={rigid_xform['8E83_A'][2]:.3f} A (n={rigid_xform['8E83_A'][3]}), wang={m_8e83a['wang_check']}")
    print(f"  8E83_B tilt={m_8e83b['heme_tilt_vs_5ylw_16aa_deg']} deg, rigid_ikl_rmsd={rigid_xform['8E83_B'][2]:.3f} A (n={rigid_xform['8E83_B'][3]}), wang={m_8e83b['wang_check']}")
    print(f"  GeCYP93C2 pos 439 residue = {model_by_label.get('GeCYP93C2_AF3_HEM_m0', {}).get('ge439_note', 'NA')}")
    print(f"  Heme handedness set = {sorted(set(m['heme_handedness'] for m in models))}")
    print(f"  Altloc disordered rows = {sum(r['altloc_disordered'] for r in all_oh)} / {len(all_oh)}")
    print("  Basic ring proximity (8-panel):")
    for r in basic_all:
        print(f"    {r['model']} {r['resname']}{r['resnum']}.{r['basic_atom']}: d_cent={r['dist_to_ring_centroid_A']} A, elev={r['elevation_deg']} deg, lat={r['lateral_offset_A']} A, O={r['nearest_lig_O']} [{r['geometry_class']}]")
    print("  6-pair CYP736 MSA (EXXR+C464, 90%-id cluster weighted) MI/NMI/MM/Perm1000:")
    for r in mi_rows:
        print(f"    {r['pair']:10s}: n={r['n_raw']} clust={r['n_clusters_sum_w']} kish={r['kish_n_eff']} | MI_wt={r['MI_wt_bits']:.4f} NMI_min={r['NMI_min_wt']:.4f} MM_raw={r['MI_raw_MM_corrected_bits']:.4f} perm_mean={r['perm1000_null_MI_wt_mean']:.4f} (z={r['z_vs_perm1000_unphylogenetic']})")


if __name__ == "__main__":
    main()
