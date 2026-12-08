"""Reproducible STR-R01 structural audit for 8E83 and P450 reference structures."""

import gzip
import json
import math
import pathlib
import shlex
from typing import Dict, List, Tuple

STRUCT_DIR = pathlib.Path(r"C:\Users\user\Documents\antigravity\intelligent-mendel\cyp_atlas\STR-R01\structures")
OUT_JSON = pathlib.Path(r"C:\Users\user\Documents\antigravity\intelligent-mendel\cyp_atlas\STR-R01\str_r01_audit.json")
OUT_MD = pathlib.Path(r"C:\Users\user\Documents\antigravity\intelligent-mendel\cyp_atlas\STR-R01\str_r01_audit.md")


def decompress_all() -> List[pathlib.Path]:
    cifs = []
    for gz in sorted(STRUCT_DIR.glob("*.cif.gz")):
        cif = gz.with_suffix("")
        if not cif.exists():
            cif.write_bytes(gzip.decompress(gz.read_bytes()))
        cifs.append(cif)
    for cif in sorted(STRUCT_DIR.glob("*.cif")):
        if cif not in cifs:
            cifs.append(cif)
    return cifs


def parse_mmcif_atoms(cif_path: pathlib.Path) -> Tuple[Dict[str, str], List[Dict[str, str]]]:
    meta: Dict[str, str] = {"pdb_id": cif_path.stem.replace("pdb_0000", "").upper()}
    cols: List[str] = []
    atoms: List[Dict[str, str]] = []
    in_atom_loop = False

    with cif_path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            s = raw.strip()
            if not s:
                continue
            if s.startswith("_refine.ls_d_res_high "):
                meta["resolution"] = s.split(None, 1)[1].strip("'\"")
            elif s.startswith("_exptl.method "):
                meta["method"] = s.split(None, 1)[1].strip("'\"")
            elif s == "loop_":
                in_atom_loop = False
                cols = []
            elif s.startswith("_atom_site."):
                in_atom_loop = True
                cols.append(s.split(".", 1)[1])
            elif in_atom_loop and cols:
                if s.startswith("#") or s.startswith("_") or s == "loop_":
                    in_atom_loop = False
                    cols = []
                elif s.startswith("ATOM ") or s.startswith("HETATM "):
                    # Fast whitespace split works for standard PDB mmCIFs; fallback to shlex only if quotes exist
                    parts = shlex.split(s) if ("'" in s or '"' in s) else s.split()
                    if len(parts) >= len(cols):
                        atoms.append(dict(zip(cols, parts[: len(cols)])))
    return meta, atoms


def xyz(a: Dict[str, str]) -> Tuple[float, float, float]:
    return (float(a["Cartn_x"]), float(a["Cartn_y"]), float(a["Cartn_z"]))


def dist(p1: Tuple[float, float, float], p2: Tuple[float, float, float]) -> float:
    return math.dist(p1, p2)


def sub(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> Tuple[float, float, float]:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def cross(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> Tuple[float, float, float]:
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def dot(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def norm(v: Tuple[float, float, float]) -> Tuple[float, float, float]:
    L = math.sqrt(dot(v, v))
    return (v[0] / L, v[1] / L, v[2] / L) if L > 1e-9 else (0.0, 0.0, 1.0)


def kabsch_rmsd(P: List[Tuple[float, float, float]], Q: List[Tuple[float, float, float]]) -> float:
    """Pure-Python 3D Kabsch alignment RMSD using Jacobi eigenvalue decomposition on 4x4 quaternion matrix."""
    n = len(P)
    if n < 3 or n != len(Q):
        return float("nan")
    cp = [sum(p[k] for p in P) / n for k in range(3)]
    cq = [sum(q[k] for q in Q) / n for k in range(3)]
    P0 = [(p[0] - cp[0], p[1] - cp[1], p[2] - cp[2]) for p in P]
    Q0 = [(q[0] - cq[0], q[1] - cq[1], q[2] - cq[2]) for q in Q]

    # Covariance H = sum P0^T Q0 (3x3)
    H = [[0.0] * 3 for _ in range(3)]
    for p, q in zip(P0, Q0):
        for i in range(3):
            for j in range(3):
                H[i][j] += p[i] * q[j]

    # Horn's quaternion matrix N (4x4)
    Sxx, Sxy, Sxz = H[0][0], H[0][1], H[0][2]
    Syx, Syy, Syz = H[1][0], H[1][1], H[1][2]
    Szx, Szy, Szz = H[2][0], H[2][1], H[2][2]
    N = [
        [Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx],
        [Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz],
        [Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy],
        [Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz],
    ]
    # Jacobi symmetric eigensolver for 4x4
    V = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    for _ in range(50):
        # Find largest off-diagonal
        p_idx, q_idx, max_val = 0, 1, abs(N[0][1])
        for i in range(4):
            for j in range(i + 1, 4):
                if abs(N[i][j]) > max_val:
                    max_val = abs(N[i][j])
                    p_idx, q_idx = i, j
        if max_val < 1e-12:
            break
        app, aqq, apq = N[p_idx][p_idx], N[q_idx][q_idx], N[p_idx][q_idx]
        phi = 0.5 * math.atan2(2.0 * apq, aqq - app)
        c, s = math.cos(phi), math.sin(phi)
        for i in range(4):
            if i != p_idx and i != q_idx:
                aip, aiq = N[i][p_idx], N[i][q_idx]
                N[i][p_idx] = N[p_idx][i] = c * aip - s * aiq
                N[i][q_idx] = N[q_idx][i] = s * aip + c * aiq
        N[p_idx][p_idx] = c * c * app - 2 * c * s * apq + s * s * aqq
        N[q_idx][q_idx] = s * s * app + 2 * c * s * apq + c * c * aqq
        N[p_idx][q_idx] = N[q_idx][p_idx] = 0.0
        for i in range(4):
            vip, viq = V[i][p_idx], V[i][q_idx]
            V[i][p_idx] = c * vip - s * viq
            V[i][q_idx] = s * vip + c * viq

    diag = [N[i][i] for i in range(4)]
    kmax = diag.index(max(diag))
    qw, qx, qy, qz = V[0][kmax], V[1][kmax], V[2][kmax], V[3][kmax]
    R = [
        [1 - 2 * (qy * qy + qz * qz), 2 * (qx * qy - qw * qz), 2 * (qx * qz + qw * qy)],
        [2 * (qx * qy + qw * qz), 1 - 2 * (qx * qx + qz * qz), 2 * (qy * qz - qw * qx)],
        [2 * (qx * qz - qw * qy), 2 * (qy * qz + qw * qx), 1 - 2 * (qx * qx + qy * qy)],
    ]
    sq_sum = 0.0
    for p, q in zip(P0, Q0):
        rp = (
            R[0][0] * p[0] + R[0][1] * p[1] + R[0][2] * p[2],
            R[1][0] * p[0] + R[1][1] * p[1] + R[1][2] * p[2],
            R[2][0] * p[0] + R[2][1] * p[1] + R[2][2] * p[2],
        )
        sq_sum += sum((rp[k] - q[k]) ** 2 for k in range(3))
    return math.sqrt(sq_sum / n)


def analyze_structure(cif_path: pathlib.Path) -> Dict:
    meta, all_atoms = parse_mmcif_atoms(cif_path)
    # Keep first altloc only
    atoms = [a for a in all_atoms if a.get("label_alt_id", ".") in (".", "A", "?")]

    # Non-water, non-heme heterogens
    het_summary = sorted(
        set(
            (a["auth_asym_id"], a["auth_seq_id"], a["auth_comp_id"])
            for a in atoms
            if a["group_PDB"] == "HETATM" and a["auth_comp_id"] not in ("HOH", "HEM")
        )
    )

    hemes = []
    # Group HEM by (auth_asym_id, auth_seq_id)
    hem_keys = sorted(set((a["auth_asym_id"], a["auth_seq_id"]) for a in atoms if a["auth_comp_id"] == "HEM"))

    for chain, hem_seq in hem_keys:
        hem_atoms = [a for a in atoms if a["auth_comp_id"] == "HEM" and a["auth_asym_id"] == chain and a["auth_seq_id"] == hem_seq]
        fe_list = [a for a in hem_atoms if a["auth_atom_id"] == "FE"]
        if not fe_list:
            continue
        fe = fe_list[0]
        fe_xyz = xyz(fe)
        fe_b = float(fe.get("B_iso_or_equiv", "0"))
        fe_occ = float(fe.get("occupancy", "1"))

        # 4 pyrrole nitrogens
        n_atoms = {a["auth_atom_id"]: xyz(a) for a in hem_atoms if a["auth_atom_id"] in ("NA", "NB", "NC", "ND")}
        fe_oop = None
        heme_normal = None
        if len(n_atoms) == 4:
            n_center = tuple(sum(n_atoms[k][i] for k in n_atoms) / 4.0 for i in range(3))
            v1 = sub(n_atoms["NA"], n_atoms["NC"])
            v2 = sub(n_atoms["NB"], n_atoms["ND"])
            heme_normal = norm(cross(v1, v2))
            fe_oop = abs(dot(sub(fe_xyz, n_center), heme_normal))

        # Closest CYS SG to FE (proximal thiolate)
        cys_candidates = []
        for a in atoms:
            if a["group_PDB"] == "ATOM" and a["auth_comp_id"] == "CYS" and a["auth_atom_id"] == "SG":
                d = dist(fe_xyz, xyz(a))
                if d < 4.5:
                    cys_candidates.append((d, a))
        cys_candidates.sort(key=lambda x: x[0])
        prox_cys = None
        if cys_candidates:
            d_sg, c_atom = cys_candidates[0]
            prox_cys = {
                "chain": c_atom["auth_asym_id"],
                "res_id": c_atom["auth_seq_id"],
                "fe_sg_dist_A": round(d_sg, 3),
                "sg_b": float(c_atom.get("B_iso_or_equiv", "0")),
            }

        # Closest distal non-heme, non-proximal-cys heavy atom within 4.5 A of Fe
        distal_hits = []
        for a in atoms:
            if a["auth_comp_id"] == "HEM" and a["auth_asym_id"] == chain and a["auth_seq_id"] == hem_seq:
                continue
            if prox_cys and a["auth_asym_id"] == prox_cys["chain"] and a["auth_seq_id"] == prox_cys["res_id"]:
                continue
            if a.get("type_symbol", "") == "H":
                continue
            d = dist(fe_xyz, xyz(a))
            if d < 4.5:
                distal_hits.append({
                    "chain": a["auth_asym_id"],
                    "comp": a["auth_comp_id"],
                    "seq": a["auth_seq_id"],
                    "atom": a["auth_atom_id"],
                    "dist_A": round(d, 3),
                    "occ": float(a.get("occupancy", "1")),
                    "b": float(a.get("B_iso_or_equiv", "0")),
                })
        distal_hits.sort(key=lambda x: x["dist_A"])

        # Propionate salt-bridge / H-bond partners (< 3.5 A from O1A, O2A, O1D, O2D)
        prop_oxy = [a for a in hem_atoms if a["auth_atom_id"] in ("O1A", "O2A", "O1D", "O2D")]
        prop_contacts = []
        for po in prop_oxy:
            po_xyz = xyz(po)
            for a in atoms:
                if a["auth_comp_id"] == "HEM" and a["auth_asym_id"] == chain and a["auth_seq_id"] == hem_seq:
                    continue
                if a["group_PDB"] == "ATOM" and a.get("type_symbol", "") in ("N", "O", "S"):
                    d = dist(po_xyz, xyz(a))
                    if d <= 3.5:
                        prop_contacts.append({
                            "heme_atom": po["auth_atom_id"],
                            "partner": f"{a['auth_comp_id']}{a['auth_seq_id']}.{a['auth_atom_id']}({a['auth_asym_id']})",
                            "dist_A": round(d, 2),
                        })
        prop_contacts.sort(key=lambda x: (x["heme_atom"], x["dist_A"]))

        # Protein CA median B-factor on this chain
        ca_bs = sorted(
            float(a.get("B_iso_or_equiv", "0"))
            for a in atoms
            if a["group_PDB"] == "ATOM" and a["auth_asym_id"] == chain and a["auth_atom_id"] == "CA"
        )
        med_ca_b = ca_bs[len(ca_bs) // 2] if ca_bs else None

        # Hemes B-factor median
        hem_bs = sorted(float(a.get("B_iso_or_equiv", "0")) for a in hem_atoms)
        med_hem_b = hem_bs[len(hem_bs) // 2] if hem_bs else None

        hemes.append({
            "chain": chain,
            "hem_seq": hem_seq,
            "fe_occ": fe_occ,
            "fe_b": round(fe_b, 2),
            "med_hem_b": round(med_hem_b, 2) if med_hem_b is not None else None,
            "med_chain_ca_b": round(med_ca_b, 2) if med_ca_b is not None else None,
            "fe_out_of_n4_plane_A": round(fe_oop, 3) if fe_oop is not None else None,
            "proximal_cys": prox_cys,
            "distal_contacts_lt_4_5A": distal_hits[:5],
            "propionate_contacts_le_3_5A": prop_contacts,
        })

    # Chain A vs B comparison if multiple chains exist
    chain_comp = None
    chains_with_ca = sorted(set(a["auth_asym_id"] for a in atoms if a["group_PDB"] == "ATOM" and a["auth_atom_id"] == "CA"))
    if "A" in chains_with_ca and "B" in chains_with_ca:
        ca_a = {a["auth_seq_id"]: xyz(a) for a in atoms if a["group_PDB"] == "ATOM" and a["auth_asym_id"] == "A" and a["auth_atom_id"] == "CA"}
        ca_b = {a["auth_seq_id"]: xyz(a) for a in atoms if a["group_PDB"] == "ATOM" and a["auth_asym_id"] == "B" and a["auth_atom_id"] == "CA"}
        common = sorted(set(ca_a) & set(ca_b), key=lambda x: int(x) if x.lstrip("-").isdigit() else 0)
        if len(common) >= 50:
            rmsd_ab = kabsch_rmsd([ca_a[k] for k in common], [ca_b[k] for k in common])
            chain_comp = {"common_ca_count": len(common), "ca_rmsd_A_vs_B_A": round(rmsd_ab, 3)}

    return {
        "pdb_id": meta["pdb_id"],
        "resolution_A": meta.get("resolution"),
        "method": meta.get("method"),
        "non_hem_ligands": [f"{c}:{comp}{seq}" for c, seq, comp in het_summary],
        "hemes": hemes,
        "chain_A_vs_B": chain_comp,
    }


def main():
    cifs = decompress_all()
    results = [analyze_structure(c) for c in cifs]
    OUT_JSON.write_text(json.dumps(results, indent=2), encoding="utf-8")

    # Write concise Markdown summary
    md = ["# STR-R01 Structural Audit (8E83 vs. P450 References)\n"]
    md.append("| PDB | Res (A) | Chain | Fe-S (A) | Fe OOP (A) | Fe B / Prot B | Closest Distal (<4.5 A) | Propionate Arg/Polar Contacts |")
    md.append("| :--- | :---: | :---: | :---: | :---: | :---: | :--- | :--- |")
    for r in results:
        for h in r["hemes"]:
            fe_s = h["proximal_cys"]["fe_sg_dist_A"] if h["proximal_cys"] else "NA"
            cys_lbl = f"(Cys{h['proximal_cys']['res_id']})" if h["proximal_cys"] else ""
            distal = h["distal_contacts_lt_4_5A"][0] if h["distal_contacts_lt_4_5A"] else None
            d_str = f"{distal['comp']}{distal['seq']}.{distal['atom']} ({distal['dist_A']} A, occ={distal['occ']})" if distal else "None"
            props = "; ".join(f"{p['heme_atom']}-{p['partner']} ({p['dist_A']})" for p in h["propionate_contacts_le_3_5A"][:4])
            md.append(
                f"| {r['pdb_id']} | {r['resolution_A']} | {h['chain']} | {fe_s} {cys_lbl} | {h['fe_out_of_n4_plane_A']} | {h['fe_b']} / {h['med_chain_ca_b']} | {d_str} | {props} |"
            )
        if r["chain_A_vs_B"]:
            md.append(f"\n*{r['pdb_id']} Chain A vs B CA RMSD ({r['chain_A_vs_B']['common_ca_count']} CA): {r['chain_A_vs_B']['ca_rmsd_A_vs_B_A']} A*\n")
    OUT_MD.write_text("\n".join(md), encoding="utf-8")
    print("Wrote:", OUT_JSON)
    print("Wrote:", OUT_MD)


if __name__ == "__main__":
    main()
