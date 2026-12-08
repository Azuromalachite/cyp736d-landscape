"""Reproducible STR-R01 structural audit for 8E83 and P450 reference structures.

Pure-Python (stdlib only). Parses experimental mmCIF coordinates, checks FE-SG
link restraints in _struct_conn, quantifies heme/L-helix geometry and proximal
SO4 contacts, and superposes each structure onto canonical plant P450 5YLW (A)
over the conserved proximal Cys-loop + L-helix C-alpha core.
"""

import argparse
import gzip
import json
import math
import pathlib
import statistics
import urllib.request
from typing import Dict, List, Optional, Tuple

HERE = pathlib.Path(__file__).resolve().parent
DEFAULT_PDB_IDS = ["1DT6", "4G46", "4G47", "5YLW", "7TEF", "8E83"]
AA3_TITLE = {
    "ALA": "Ala", "ARG": "Arg", "ASN": "Asn", "ASP": "Asp", "CYS": "Cys",
    "GLN": "Gln", "GLU": "Glu", "GLY": "Gly", "HIS": "His", "ILE": "Ile",
    "LEU": "Leu", "LYS": "Lys", "MET": "Met", "PHE": "Phe", "PRO": "Pro",
    "SER": "Ser", "THR": "Thr", "TRP": "Trp", "TYR": "Tyr", "VAL": "Val",
}


def fmt_res(comp: str, seq: str, ins: str = "") -> str:
    name = AA3_TITLE.get(comp.upper(), comp.upper())
    ins_s = "" if ins in ("", ".", "?") else ins
    return f"{name}{seq}{ins_s}"


def safe_float(val: Optional[str], default: Optional[float] = None) -> Optional[float]:
    if val is None:
        return default
    s = val.strip().strip("'\"")
    if not s or s in (".", "?"):
        return default
    try:
        return float(s)
    except ValueError:
        return default


def tokenize_mmcif_line(line: str) -> List[str]:
    """Tokenize a single mmCIF data row without breaking on prime chars (e.g. C1')."""
    tokens: List[str] = []
    n = len(line)
    i = 0
    while i < n:
        while i < n and line[i] in (" ", "\t", "\r", "\n"):
            i += 1
        if i >= n:
            break
        ch = line[i]
        if ch in ("'", '"'):
            quote = ch
            i += 1
            start = i
            while i < n:
                if line[i] == quote and (i + 1 == n or line[i + 1] in (" ", "\t", "\r", "\n")):
                    break
                i += 1
            tokens.append(line[start:i])
            if i < n and line[i] == quote:
                i += 1
        else:
            start = i
            while i < n and line[i] not in (" ", "\t", "\r", "\n"):
                i += 1
            tokens.append(line[start:i])
    return tokens


def download_pdb_cif(pdb_id: str, struct_dir: pathlib.Path) -> pathlib.Path:
    struct_dir.mkdir(parents=True, exist_ok=True)
    pid_l = pdb_id.lower()
    cif = struct_dir / f"pdb_0000{pid_l}.cif"
    gz = struct_dir / f"pdb_0000{pid_l}.cif.gz"
    if cif.exists():
        return cif
    if gz.exists():
        cif.write_bytes(gzip.decompress(gz.read_bytes()))
        return cif
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.cif.gz"
    req = urllib.request.Request(url, headers={"User-Agent": "cyp736d-landscape/1.0"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        raw = resp.read()
    gz.write_bytes(raw)
    cif.write_bytes(gzip.decompress(raw))
    return cif


def gather_cifs(struct_dir: pathlib.Path, pdb_ids: List[str], auto_download: bool) -> List[pathlib.Path]:
    cifs: List[pathlib.Path] = []
    for pid in pdb_ids:
        pid_l = pid.lower()
        candidates = [
            struct_dir / f"pdb_0000{pid_l}.cif",
            struct_dir / f"{pid.upper()}.cif",
            struct_dir / f"{pid_l}.cif",
        ]
        found = next((p for p in candidates if p.exists()), None)
        if found is None:
            gz_cands = [
                struct_dir / f"pdb_0000{pid_l}.cif.gz",
                struct_dir / f"{pid.upper()}.cif.gz",
                struct_dir / f"{pid_l}.cif.gz",
            ]
            gz = next((p for p in gz_cands if p.exists()), None)
            if gz is not None:
                found = gz.with_suffix("")
                found.write_bytes(gzip.decompress(gz.read_bytes()))
            elif auto_download:
                found = download_pdb_cif(pid, struct_dir)
        if found is not None:
            cifs.append(found)
    if not cifs:
        raise FileNotFoundError(
            f"No mmCIF files found in {struct_dir}. Pass --download or place structures in {struct_dir}."
        )
    return cifs


def parse_mmcif(cif_path: pathlib.Path) -> Tuple[Dict, List[Dict[str, str]], List[Dict[str, str]]]:
    """Parse metadata, _atom_site rows, _struct_conn rows, and _struct_ref UniProt mappings."""
    pid = cif_path.stem.replace("pdb_0000", "").upper()
    meta: Dict = {
        "pdb_id": pid,
        "resolution": None,
        "r_free": None,
        "method": None,
        "entity_uniprots": {},
        "uniprot_segments": [],
    }
    atoms: List[Dict[str, str]] = []
    struct_conns: List[Dict[str, str]] = []

    mode = None  # None | 'atom' | 'conn' | 'sref' | 'sref_seq'
    cols: List[str] = []
    single_sref: Dict[str, str] = {}
    sref_rows: List[Dict[str, str]] = []
    sref_seq_rows: List[Dict[str, str]] = []

    with cif_path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            s = raw.strip()
            if not s or s.startswith("#"):
                if s.startswith("#"):
                    mode = None
                    cols = []
                continue
            if s.startswith("_refine.ls_d_res_high "):
                meta["resolution"] = safe_float(s.split(None, 1)[1])
                continue
            if s.startswith("_refine.ls_R_factor_R_free "):
                meta["r_free"] = safe_float(s.split(None, 1)[1])
                continue
            if s.startswith("_exptl.method "):
                meta["method"] = s.split(None, 1)[1].strip("'\"")
                continue
            if s == "loop_":
                mode = None
                cols = []
                continue

            if s.startswith("_atom_site."):
                mode = "atom"
                cols.append(s.split(".", 1)[1].split()[0])
                continue
            if s.startswith("_struct_conn."):
                mode = "conn"
                cols.append(s.split(".", 1)[1].split()[0])
                continue
            if s.startswith("_struct_ref."):
                parts = tokenize_mmcif_line(s)
                if len(parts) == 1:
                    mode = "sref"
                    cols.append(s.split(".", 1)[1])
                elif len(parts) >= 2:
                    single_sref[s.split(".", 1)[1].split()[0]] = parts[1]
                continue
            if s.startswith("_struct_ref_seq."):
                parts = tokenize_mmcif_line(s)
                if len(parts) == 1:
                    mode = "sref_seq"
                    cols.append(s.split(".", 1)[1])
                continue

            if s.startswith("_"):
                mode = None
                cols = []
                continue

            if mode == "atom" and cols:
                if s.startswith("ATOM ") or s.startswith("HETATM "):
                    parts = tokenize_mmcif_line(s) if ("'" in s or '"' in s) else s.split()
                    if len(parts) >= len(cols):
                        atoms.append(dict(zip(cols, parts[: len(cols)])))
                else:
                    mode = None
                    cols = []
            elif mode == "conn" and cols:
                parts = tokenize_mmcif_line(s)
                if len(parts) >= len(cols):
                    struct_conns.append(dict(zip(cols, parts[: len(cols)])))
            elif mode == "sref" and cols:
                parts = tokenize_mmcif_line(s)
                if len(parts) >= len(cols):
                    sref_rows.append(dict(zip(cols, parts[: len(cols)])))
            elif mode == "sref_seq" and cols:
                parts = tokenize_mmcif_line(s)
                if len(parts) >= len(cols):
                    sref_seq_rows.append(dict(zip(cols, parts[: len(cols)])))

    if single_sref:
        sref_rows.append(single_sref)

    # Map entity_id -> list of UNP accessions, plus residue-range segments for fusion chains
    ref_id_to_unp: Dict[str, Tuple[str, str]] = {}
    for sr in sref_rows:
        if sr.get("db_name") == "UNP":
            eid = sr.get("entity_id", "")
            acc = sr.get("pdbx_db_accession", "")
            rid = sr.get("id", "")
            if acc and acc not in (".", "?"):
                if eid:
                    meta["entity_uniprots"].setdefault(eid, [])
                    if acc not in meta["entity_uniprots"][eid]:
                        meta["entity_uniprots"][eid].append(acc)
                if rid:
                    ref_id_to_unp[rid] = (eid, acc)

    for srs in sref_seq_rows:
        rid = srs.get("ref_id", "")
        if rid in ref_id_to_unp:
            eid, acc = ref_id_to_unp[rid]
            beg = srs.get("seq_align_beg", "")
            end = srs.get("seq_align_end", "")
            strand = srs.get("pdbx_strand_id", "")
            if beg.lstrip("-").isdigit() and end.lstrip("-").isdigit():
                meta["uniprot_segments"].append({
                    "entity_id": eid,
                    "chain": strand,
                    "uniprot": acc,
                    "beg": int(beg),
                    "end": int(end),
                })

    return meta, atoms, struct_conns


def xyz(a: Dict[str, str]) -> Tuple[float, float, float]:
    return (float(a["Cartn_x"]), float(a["Cartn_y"]), float(a["Cartn_z"]))


def dist(p1: Tuple[float, float, float], p2: Tuple[float, float, float]) -> float:
    return math.dist(p1, p2)


def sub(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> Tuple[float, float, float]:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def add(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> Tuple[float, float, float]:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def cross(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> Tuple[float, float, float]:
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def dot(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def norm(v: Tuple[float, float, float]) -> Tuple[float, float, float]:
    L = math.sqrt(dot(v, v))
    return (v[0] / L, v[1] / L, v[2] / L) if L > 1e-9 else (0.0, 0.0, 1.0)


def kabsch_fit(
    P: List[Tuple[float, float, float]], Q: List[Tuple[float, float, float]]
) -> Tuple[float, List[List[float]], Tuple[float, float, float], Tuple[float, float, float]]:
    """Return (rmsd, R, cp, cq) such that R @ (p - cp) + cq aligns P onto Q."""
    n = len(P)
    if n < 3 or n != len(Q):
        return (float("nan"), [[1, 0, 0], [0, 1, 0], [0, 0, 1]], (0, 0, 0), (0, 0, 0))
    cp = tuple(sum(p[k] for p in P) / n for k in range(3))
    cq = tuple(sum(q[k] for q in Q) / n for k in range(3))
    P0 = [(p[0] - cp[0], p[1] - cp[1], p[2] - cp[2]) for p in P]
    Q0 = [(q[0] - cq[0], q[1] - cq[1], q[2] - cq[2]) for q in Q]

    H = [[0.0] * 3 for _ in range(3)]
    for p, q in zip(P0, Q0):
        for i in range(3):
            for j in range(3):
                H[i][j] += p[i] * q[j]

    Sxx, Sxy, Sxz = H[0][0], H[0][1], H[0][2]
    Syx, Syy, Syz = H[1][0], H[1][1], H[1][2]
    Szx, Szy, Szz = H[2][0], H[2][1], H[2][2]
    N = [
        [Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx],
        [Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz],
        [Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy],
        [Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz],
    ]
    V = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    for _ in range(60):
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
        rp = apply_rot(R, p)
        sq_sum += sum((rp[k] - q[k]) ** 2 for k in range(3))
    return (math.sqrt(sq_sum / n), R, cp, cq)


def apply_rot(R: List[List[float]], v: Tuple[float, float, float]) -> Tuple[float, float, float]:
    return (
        R[0][0] * v[0] + R[0][1] * v[1] + R[0][2] * v[2],
        R[1][0] * v[0] + R[1][1] * v[1] + R[1][2] * v[2],
        R[2][0] * v[0] + R[2][1] * v[1] + R[2][2] * v[2],
    )


def has_fe_sg_struct_conn(
    struct_conns: List[Dict[str, str]], cys_chain: str, cys_seq: str, hem_chain: str, hem_seq: str
) -> bool:
    for sc in struct_conns:
        ctype = sc.get("conn_type_id", "").lower()
        if ctype not in ("metalc", "covale"):
            continue
        p1 = (sc.get("ptnr1_auth_asym_id"), sc.get("ptnr1_auth_comp_id"), sc.get("ptnr1_auth_seq_id"), sc.get("ptnr1_label_atom_id"))
        p2 = (sc.get("ptnr2_auth_asym_id"), sc.get("ptnr2_auth_comp_id"), sc.get("ptnr2_auth_seq_id"), sc.get("ptnr2_label_atom_id"))
        cys_t = (cys_chain, "CYS", cys_seq, "SG")
        hem_t = (hem_chain, "HEM", hem_seq, "FE")
        if (p1 == cys_t and p2 == hem_t) or (p2 == cys_t and p1 == hem_t):
            return True
    return False


def res_key(a: Dict[str, str]) -> Tuple[str, str, str]:
    ins = a.get("pdbx_PDB_ins_code", "")
    ins = "" if ins in (".", "?") else ins
    return (a["auth_asym_id"], a["auth_seq_id"], ins)


def analyze_structure(cif_path: pathlib.Path) -> Tuple[Dict, Dict]:
    meta, all_atoms, struct_conns = parse_mmcif(cif_path)
    altloc_residues = set(
        res_key(a) for a in all_atoms if a.get("label_alt_id", ".") not in (".", "?", "")
    )
    atoms = [a for a in all_atoms if a.get("label_alt_id", ".") in (".", "A", "?")]

    het_summary = sorted(
        set(
            (a["auth_asym_id"], a["auth_seq_id"], a["auth_comp_id"])
            for a in atoms
            if a["group_PDB"] == "HETATM" and a["auth_comp_id"] not in ("HOH", "HEM")
        )
    )

    so4_atoms = [a for a in atoms if a["auth_comp_id"] == "SO4"]
    hemes = []
    core_frames = {}  # chain -> dict with core CAs, fe_xyz, heme_normal

    hem_keys = sorted(set((a["auth_asym_id"], a["auth_seq_id"]) for a in atoms if a["auth_comp_id"] == "HEM"))

    for chain, hem_seq in hem_keys:
        hem_atoms = [
            a for a in atoms
            if a["auth_comp_id"] == "HEM" and a["auth_asym_id"] == chain and a["auth_seq_id"] == hem_seq
        ]
        fe_list = [a for a in hem_atoms if a["auth_atom_id"] == "FE"]
        if not fe_list:
            continue
        fe = fe_list[0]
        fe_xyz = xyz(fe)
        fe_b = safe_float(fe.get("B_iso_or_equiv"), 0.0)
        fe_occ = safe_float(fe.get("occupancy"), 1.0)
        fe_has_altloc = res_key(fe) in altloc_residues

        # Proximal CYS SG
        cys_candidates = []
        for a in atoms:
            if a["group_PDB"] == "ATOM" and a["auth_comp_id"] == "CYS" and a["auth_atom_id"] == "SG":
                d = dist(fe_xyz, xyz(a))
                if d < 4.5:
                    cys_candidates.append((d, a))
        cys_candidates.sort(key=lambda x: x[0])

        prox_cys = None
        cys_sg_xyz = None
        cys_chain = chain
        cys_seq = ""
        fe_sg_linked = False
        if cys_candidates:
            d_sg, c_atom = cys_candidates[0]
            cys_sg_xyz = xyz(c_atom)
            cys_chain = c_atom["auth_asym_id"]
            cys_seq = c_atom["auth_seq_id"]
            fe_sg_linked = has_fe_sg_struct_conn(struct_conns, cys_chain, cys_seq, chain, hem_seq)
            prox_cys = {
                "chain": cys_chain,
                "res_id": cys_seq,
                "fe_sg_dist_A": round(d_sg, 3),
                "sg_occ": round(safe_float(c_atom.get("occupancy"), 1.0), 2),
                "sg_b": round(safe_float(c_atom.get("B_iso_or_equiv"), 0.0), 2),
                "has_altloc": res_key(c_atom) in altloc_residues,
                "has_fe_sg_struct_conn": fe_sg_linked,
            }

        # 4 pyrrole nitrogens -> signed Fe out-of-plane (+ = proximal toward Cys SG, - = distal)
        n_atoms = {a["auth_atom_id"]: xyz(a) for a in hem_atoms if a["auth_atom_id"] in ("NA", "NB", "NC", "ND")}
        fe_oop_signed = None
        heme_normal = None
        fe_sg_tilt_deg = None
        if len(n_atoms) == 4:
            n_center = tuple(sum(n_atoms[k][i] for k in n_atoms) / 4.0 for i in range(3))
            v1 = sub(n_atoms["NA"], n_atoms["NC"])
            v2 = sub(n_atoms["NB"], n_atoms["ND"])
            heme_normal = norm(cross(v1, v2))
            if cys_sg_xyz is not None and dot(heme_normal, sub(cys_sg_xyz, fe_xyz)) < 0:
                heme_normal = (-heme_normal[0], -heme_normal[1], -heme_normal[2])
            fe_oop_signed = dot(sub(fe_xyz, n_center), heme_normal)
            if cys_sg_xyz is not None:
                v_fes = norm(sub(cys_sg_xyz, fe_xyz))
                fe_sg_tilt_deg = math.degrees(math.acos(max(-1.0, min(1.0, dot(heme_normal, v_fes)))))

        # Proximal Cys-loop and L-helix angles
        heme_loop_ang = None
        heme_lhelix_ang = None
        if heme_normal is not None and cys_seq.lstrip("-").isdigit():
            c_num = int(cys_seq)
            ca_map = {
                int(a["auth_seq_id"]): xyz(a)
                for a in atoms
                if a["group_PDB"] == "ATOM"
                and a["auth_asym_id"] == cys_chain
                and a["auth_atom_id"] == "CA"
                and a["auth_seq_id"].lstrip("-").isdigit()
            }
            if c_num in ca_map and (c_num - 2) in ca_map:
                v_loop = norm(sub(ca_map[c_num], ca_map[c_num - 2]))
                heme_loop_ang = math.degrees(math.acos(max(-1.0, min(1.0, abs(dot(heme_normal, v_loop))))))
            if (c_num + 3) in ca_map and (c_num + 14) in ca_map:
                v_lh = norm(sub(ca_map[c_num + 14], ca_map[c_num + 3]))
                heme_lhelix_ang = math.degrees(math.acos(max(-1.0, min(1.0, abs(dot(heme_normal, v_lh))))))
            window = [c_num + offset for offset in range(-2, 14)]
            if all(k in ca_map for k in window):
                core_frames[chain] = {
                    "ca_window": [ca_map[k] for k in window],
                    "fe_xyz": fe_xyz,
                    "heme_normal": heme_normal,
                }

        # Distal hemisphere contacts (< 4.5 A, strictly on distal side relative to proximal Cys SG)
        distal_hits = []
        prox_vec = sub(fe_xyz, cys_sg_xyz) if cys_sg_xyz is not None else None
        for a in atoms:
            if a["auth_comp_id"] == "HEM" and a["auth_asym_id"] == chain and a["auth_seq_id"] == hem_seq:
                continue
            if prox_cys and a["auth_asym_id"] == cys_chain and a["auth_seq_id"] == cys_seq:
                continue
            if a.get("type_symbol", "") == "H":
                continue
            axyz = xyz(a)
            d = dist(fe_xyz, axyz)
            if d < 4.5:
                if prox_vec is not None and dot(sub(axyz, fe_xyz), prox_vec) <= 0:
                    continue
                distal_hits.append({
                    "chain": a["auth_asym_id"],
                    "comp": a["auth_comp_id"],
                    "seq": a["auth_seq_id"],
                    "atom": a["auth_atom_id"],
                    "dist_A": round(d, 3),
                    "occ": round(safe_float(a.get("occupancy"), 1.0), 2),
                    "b": round(safe_float(a.get("B_iso_or_equiv"), 0.0), 2),
                })
        distal_hits.sort(key=lambda x: x["dist_A"])

        # Propionate salt-bridge / H-bond partners (<= 3.5 A on same polymer chain)
        prop_oxy = [a for a in hem_atoms if a["auth_atom_id"] in ("O1A", "O2A", "O1D", "O2D")]
        prop_contacts = []
        for po in prop_oxy:
            po_xyz = xyz(po)
            for a in atoms:
                if a["group_PDB"] != "ATOM" or a["auth_asym_id"] != cys_chain:
                    continue
                if a.get("type_symbol", "") in ("N", "O", "S"):
                    d = dist(po_xyz, xyz(a))
                    if d <= 3.5:
                        prop_contacts.append({
                            "heme_atom": po["auth_atom_id"],
                            "comp": a["auth_comp_id"],
                            "seq": a["auth_seq_id"],
                            "atom": a["auth_atom_id"],
                            "partner": f"{fmt_res(a['auth_comp_id'], a['auth_seq_id'])}.{a['auth_atom_id']}",
                            "dist_A": round(d, 2),
                        })
        prop_contacts.sort(key=lambda x: (x["heme_atom"], x["dist_A"]))

        # Explicit proximal SO4 & conserved Arg (Cys-16 .. Cys+2) contact audit
        so4_proximal_contacts = []
        proximal_arg_to_heme = []
        if cys_seq.lstrip("-").isdigit():
            c_num = int(cys_seq)
            prox_window = {str(x) for x in range(c_num - 16, c_num + 3)}
            prox_atoms = [
                a for a in atoms
                if a["group_PDB"] == "ATOM"
                and a["auth_asym_id"] == cys_chain
                and a["auth_seq_id"] in prox_window
                and a.get("type_symbol", "") in ("N", "O", "S")
            ]
            for pa in prox_atoms:
                px = xyz(pa)
                for sa in so4_atoms:
                    if sa.get("type_symbol", "") == "H":
                        continue
                    d = dist(px, xyz(sa))
                    if d <= 4.0:
                        so4_proximal_contacts.append({
                            "protein_atom": f"{fmt_res(pa['auth_comp_id'], pa['auth_seq_id'])}.{pa['auth_atom_id']}",
                            "so4_atom": f"SO4 {sa['auth_seq_id']}({sa['auth_asym_id']}).{sa['auth_atom_id']}",
                            "dist_A": round(d, 2),
                        })
            so4_proximal_contacts.sort(key=lambda x: x["dist_A"])

            # Check Arg residues within Cys-16..Cys-1 distance to heme propionates (up to 5.0 A)
            prox_args = sorted(
                set(
                    int(a["auth_seq_id"])
                    for a in atoms
                    if a["group_PDB"] == "ATOM"
                    and a["auth_asym_id"] == cys_chain
                    and a["auth_comp_id"] == "ARG"
                    and a["auth_seq_id"] in prox_window
                )
            )
            for arg_num in prox_args:
                arg_ns = [
                    a for a in atoms
                    if a["group_PDB"] == "ATOM"
                    and a["auth_asym_id"] == cys_chain
                    and a["auth_seq_id"] == str(arg_num)
                    and a["auth_atom_id"] in ("NE", "NH1", "NH2")
                ]
                best = None
                for rn in arg_ns:
                    for po in prop_oxy:
                        d = dist(xyz(rn), xyz(po))
                        if best is None or d < best[0]:
                            best = (d, rn["auth_atom_id"], po["auth_atom_id"])
                if best is not None and best[0] <= 6.0:
                    proximal_arg_to_heme.append({
                        "residue": f"Arg{arg_num}",
                        "arg_atom": best[1],
                        "heme_atom": best[2],
                        "min_dist_A": round(best[0], 2),
                    })

        ca_bs = [
            safe_float(a.get("B_iso_or_equiv"), 0.0)
            for a in atoms
            if a["group_PDB"] == "ATOM" and a["auth_asym_id"] == cys_chain and a["auth_atom_id"] == "CA"
        ]
        med_ca_b = statistics.median(ca_bs) if ca_bs else None
        hem_bs = [safe_float(a.get("B_iso_or_equiv"), 0.0) for a in hem_atoms]
        med_hem_b = statistics.median(hem_bs) if hem_bs else None

        hemes.append({
            "chain": chain,
            "hem_seq": hem_seq,
            "fe_occ": round(fe_occ, 2),
            "fe_has_altloc": fe_has_altloc,
            "fe_b": round(fe_b, 2),
            "med_hem_b": round(med_hem_b, 2) if med_hem_b is not None else None,
            "med_chain_ca_b": round(med_ca_b, 2) if med_ca_b is not None else None,
            "fe_out_of_n4_plane_signed_A": round(fe_oop_signed, 3) if fe_oop_signed is not None else None,
            "fe_sg_tilt_deg": round(fe_sg_tilt_deg, 1) if fe_sg_tilt_deg is not None else None,
            "heme_loop_angle_deg": round(heme_loop_ang, 1) if heme_loop_ang is not None else None,
            "heme_lhelix_angle_deg": round(heme_lhelix_ang, 1) if heme_lhelix_ang is not None else None,
            "proximal_cys": prox_cys,
            "distal_contacts_lt_4_5A": distal_hits[:5],
            "propionate_contacts_le_3_5A": prop_contacts,
            "proximal_so4_contacts_le_4_0A": so4_proximal_contacts[:12],
            "proximal_arg_to_propionate": proximal_arg_to_heme,
        })

    # Chain A vs B comparison if present (keyed by (seq_id, ins_code))
    chain_comp = None
    chains_with_ca = sorted(set(a["auth_asym_id"] for a in atoms if a["group_PDB"] == "ATOM" and a["auth_atom_id"] == "CA"))
    if "A" in chains_with_ca and "B" in chains_with_ca:
        ca_a = {
            (a["auth_seq_id"], a.get("pdbx_PDB_ins_code", ".")): xyz(a)
            for a in atoms
            if a["group_PDB"] == "ATOM" and a["auth_asym_id"] == "A" and a["auth_atom_id"] == "CA"
        }
        ca_b = {
            (a["auth_seq_id"], a.get("pdbx_PDB_ins_code", ".")): xyz(a)
            for a in atoms
            if a["group_PDB"] == "ATOM" and a["auth_asym_id"] == "B" and a["auth_atom_id"] == "CA"
        }
        common = sorted(
            set(ca_a) & set(ca_b),
            key=lambda x: (int(x[0]) if x[0].lstrip("-").isdigit() else 0, x[1]),
        )
        if len(common) >= 50:
            rmsd_ab, _, _, _ = kabsch_fit([ca_a[k] for k in common], [ca_b[k] for k in common])
            chain_comp = {"common_ca_count": len(common), "ca_rmsd_A_vs_B_A": round(rmsd_ab, 3)}

    result = {
        "pdb_id": meta["pdb_id"],
        "resolution_A": meta["resolution"],
        "r_free": meta["r_free"],
        "method": meta["method"],
        "non_hem_ligands": [f"{c}:{comp}{seq}" for c, seq, comp in het_summary],
        "hemes": hemes,
        "chain_A_vs_B": chain_comp,
    }
    return result, core_frames


def add_5ylw_superposition(results: List[Dict], all_frames: Dict[str, Dict]) -> None:
    ref = all_frames.get("5YLW", {}).get("A")
    if ref is None:
        return
    ref_ca = ref["ca_window"]
    ref_fe = ref["fe_xyz"]
    ref_hn = ref["heme_normal"]

    for r in results:
        pid = r["pdb_id"]
        for h in r["hemes"]:
            fr = all_frames.get(pid, {}).get(h["chain"])
            if fr is None:
                continue
            rmsd, R, cp, cq = kabsch_fit(fr["ca_window"], ref_ca)
            aligned_fe = add(apply_rot(R, sub(fr["fe_xyz"], cp)), cq)
            aligned_hn = norm(apply_rot(R, fr["heme_normal"]))
            fe_shift = dist(aligned_fe, ref_fe)
            tilt_vs_5ylw = math.degrees(math.acos(max(-1.0, min(1.0, dot(aligned_hn, ref_hn)))))
            h["vs_5ylw_core"] = {
                "core_16ca_rmsd_A": round(rmsd, 3),
                "fe_displacement_A": round(fe_shift, 2),
                "heme_normal_tilt_deg": round(tilt_vs_5ylw, 1),
            }


def main():
    parser = argparse.ArgumentParser(description="STR-R01 structural audit for 8E83 and P450 references.")
    parser.add_argument("--structures-dir", type=pathlib.Path, default=HERE / "structures")
    parser.add_argument("--out-dir", type=pathlib.Path, default=HERE)
    parser.add_argument("--download", action="store_true", help="Download missing mmCIFs from RCSB PDB.")
    args = parser.parse_args()

    cifs = gather_cifs(args.structures_dir, DEFAULT_PDB_IDS, auto_download=args.download)
    results = []
    all_frames = {}
    for c in cifs:
        res, frames = analyze_structure(c)
        results.append(res)
        all_frames[res["pdb_id"]] = frames

    add_5ylw_superposition(results, all_frames)

    out_json = args.out_dir / "str_r01_audit.json"
    out_md = args.out_dir / "str_r01_audit.md"
    out_json.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8", newline="\n")

    md = [
        "# STR-R01 Structural Audit (`8E83` vs. P450 References)",
        "",
        "Metric definitions: `Fe OOP` is signed iron out-of-N4-plane displacement (`+` = proximal toward Cys Sγ, `-` = distal); "
        "`L-Helix Angle` is the angle between the heme normal and the conserved L-helix axis (`Cα[Cys+3] → Cα[Cys+14]`); "
        "`Fe Shift / Tilt vs. 5YLW` superposes the 16-residue proximal Cys-loop + L-helix Cα core (`Cys-2 .. Cys+13`) onto canonical plant P450 `5YLW` Chain A. "
        "`1DT6` (`3.00 Å`) is included as a historical CYP2C5 reference from the Wang–Poulos discussion and exceeds the `≤ 2.8 Å` cutoff used in `STR-R02`.",
        "",
        "| PDB | Res (Å) | R-free | Chain | Fe–Sγ (Å) | FE–SG Link | Signed Fe OOP (Å) | L-Helix Angle (°) | Fe Shift / Tilt vs. 5YLW | Fe B / Prot B | Closest Distal (<4.5 Å) | Propionate Polar Contacts (≤3.5 Å) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :--- |",
    ]

    for r in results:
        res_s = f"{r['resolution_A']:.2f}" if r["resolution_A"] is not None else "NA"
        rf_s = f"{r['r_free']:.3f}" if r["r_free"] is not None else "NA"
        for h in r["hemes"]:
            pc = h["proximal_cys"]
            fe_s = f"{pc['fe_sg_dist_A']:.3f} (Cys{pc['res_id']})" if pc else "NA"
            link_s = "Yes" if (pc and pc["has_fe_sg_struct_conn"]) else "No"
            oop_s = f"{h['fe_out_of_n4_plane_signed_A']:+.3f}" if h["fe_out_of_n4_plane_signed_A"] is not None else "NA"
            lh_s = f"{h['heme_lhelix_angle_deg']:.1f}" if h["heme_lhelix_angle_deg"] is not None else "NA"
            v5 = h.get("vs_5ylw_core")
            v5_s = f"{v5['fe_displacement_A']:.2f} Å / {v5['heme_normal_tilt_deg']:.1f}°" if v5 else "NA"
            b_s = f"{h['fe_b']:.1f} / {h['med_chain_ca_b']:.1f}" if h["med_chain_ca_b"] is not None else "NA"
            distal = h["distal_contacts_lt_4_5A"][0] if h["distal_contacts_lt_4_5A"] else None
            if distal:
                comp_lbl = "Water (HOH)" if distal["comp"] == "HOH" else distal["comp"]
                d_str = f"{comp_lbl} {distal['seq']}.{distal['atom']} ({distal['dist_A']:.3f} Å, occ={distal['occ']:.2f})"
            else:
                d_str = "None (<4.5 Å)"

            # Show all distinct Arg/His contacts first, then up to 4 total with (+N more)
            all_props = h["propionate_contacts_le_3_5A"]
            arg_his = [p for p in all_props if p["comp"] in ("ARG", "HIS")]
            others = [p for p in all_props if p["comp"] not in ("ARG", "HIS")]
            ordered = arg_his + others
            shown = ordered[:5]
            extra = len(ordered) - len(shown)
            p_str = "; ".join(f"{p['heme_atom']}–{p['partner']} ({p['dist_A']:.2f} Å)" for p in shown)
            if extra > 0:
                p_str += f" (+{extra} more)"
            if not p_str:
                p_str = "None"

            md.append(
                f"| {r['pdb_id']} | {res_s} | {rf_s} | {h['chain']} | {fe_s} | {link_s} | {oop_s} | {lh_s} | {v5_s} | {b_s} | {d_str} | {p_str} |"
            )

    md.append("")
    md.append("## Proximal Sulfate (`SO4`) & Conserved Arginine Audit (`8E83`)")
    md.append("")
    e83 = next((r for r in results if r["pdb_id"] == "8E83"), None)
    if e83:
        if e83["chain_A_vs_B"]:
            cb = e83["chain_A_vs_B"]
            md.append(
                f"- **Chain A vs. Chain B backbone difference:** `Cα` RMSD = **{cb['ca_rmsd_A_vs_B_A']:.3f} Å** across {cb['common_ca_count']} aligned residues."
            )
        for h in e83["hemes"]:
            so4_top = "; ".join(
                f"`{c['protein_atom']}` → `{c['so4_atom']}` ({c['dist_A']:.2f} Å)"
                for c in h["proximal_so4_contacts_le_4_0A"][:5]
            ) or "None (≤4.0 Å)"
            arg_top = "; ".join(
                f"`{a['residue']}.{a['arg_atom']}` → `{a['heme_atom']}` ({a['min_dist_A']:.2f} Å)"
                for a in h["proximal_arg_to_propionate"]
            ) or "None (≤6.0 Å)"
            md.append(f"- **Chain {h['chain']} proximal `SO4` contacts (≤4.0 Å):** {so4_top}.")
            md.append(f"- **Chain {h['chain']} proximal `Arg` → heme propionate distances:** {arg_top}.")

    out_md.write_text("\n".join(md) + "\n", encoding="utf-8", newline="\n")
    print("Wrote:", out_json)
    print("Wrote:", out_md)


if __name__ == "__main__":
    main()
