"""STR-R02 Step 2: Build the Global PDB P450 Heme Geometry Atlas and statistical comparisons.

Pure-Python (stdlib only). Maps each heme chain strictly to its proximal Cys
polymer entity UniProt accession (eliminating non-CYP redox-partner inflation),
quantifies Fe-SG distance, signed Fe OOP, L-helix angle, and 16-CA proximal-core
Kabsch superposition (Fe shift & heme tilt vs. canonical plant P450 5YLW Chain A),
and evaluates SO4 proximity via deduplicated Mann-Whitney U and within-enzyme
paired Wilcoxon signed-rank tests.
"""

import argparse
import csv
import gzip
import json
import math
import pathlib
import random
import statistics
import sys
import urllib.request
from typing import Dict, List, Optional, Tuple

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "STR-R01"))
import audit_str_r01 as A  # noqa: E402

BUFFER_CRYO_COMPS = {
    "SO4", "PO4", "GOL", "EDO", "EPE", "MES", "TRS", "ACT", "FMT", "PEG",
    "PGE", "MPD", "DMS", "CL", "NA", "MG", "K", "CA", "ZN", "BR", "IOD",
    "CIT", "TAR", "NO3", "ACY", "BME", "DTT", "BTB", "HEZ", "PE4", "1PE",
}
POLAR_PROP_RES = {"ARG", "HIS", "LYS", "TRP", "GLN", "SER", "THR", "TYR", "ASN"}
EUKARYOTE_HINTS = (
    "Homo sapiens", "Mus musculus", "Rattus", "Oryctolagus", "Sus scrofa", "Bos taurus",
    "Danio", "Drosophila", "Caenorhabditis", "Arabidopsis", "Medicago", "Salvia",
    "Oryza", "Zea", "Nicotiana", "Solanum", "Glycine", "Papaver", "Catharanthus",
    "Saccharomyces", "Candida", "Aspergillus", "Fusarium", "Trypanosoma", "Leishmania",
    "Naegleria", "Acanthamoeba", "Plasmodium", "Avena", "Hordeum", "Triticum", "Lotus",
    "Camptotheca", "Taxus", "Pinus", "Picea", "Cichorium", "Citrus", "Malus", "Vitis",
    "Chlamydomonas", "Phaeodactylum", "Magnaporthe", "Phanerochaete", "Ustilago",
)


def download_missing(pdb_ids: List[str], struct_dir: pathlib.Path, str01_dir: pathlib.Path) -> None:
    struct_dir.mkdir(parents=True, exist_ok=True)
    needed = []
    for pid in sorted(pdb_ids):
        if find_cif(pid, struct_dir, str01_dir) is None:
            needed.append(pid)
    print(f"Downloading {len(needed)} missing structures into {struct_dir}...")
    for i, pid in enumerate(needed, 1):
        try:
            A.download_pdb_cif(pid, struct_dir)
            if i % 25 == 0 or i == len(needed):
                print(f"  Downloaded {i} / {len(needed)}")
        except Exception as exc:
            print(f"  [WARN] Failed {pid}: {exc}")


def find_cif(pid: str, struct_dir: pathlib.Path, str01_dir: pathlib.Path) -> Optional[pathlib.Path]:
    pid_l = pid.lower()
    for d in (str01_dir, struct_dir):
        for name in (f"pdb_0000{pid_l}.cif", f"{pid.upper()}.cif", f"{pid_l}.cif"):
            p = d / name
            if p.exists():
                return p
        for name in (f"pdb_0000{pid_l}.cif.gz", f"{pid.upper()}.cif.gz", f"{pid_l}.cif.gz"):
            gz = d / name
            if gz.exists():
                out = gz.with_suffix("")
                out.write_bytes(gzip.decompress(gz.read_bytes()))
                return out
    return None


def resolve_cys_uniprot(meta: Dict, cys_atom: Dict[str, str], meta_rec: Dict) -> str:
    """Resolve the UniProt ID strictly for the heme-coordinating Cys polymer entity/domain."""
    cys_eid = cys_atom.get("label_entity_id", "")
    cys_chain = cys_atom.get("auth_asym_id", "")
    cys_lseq = cys_atom.get("label_seq_id", "")

    # 1. Check domain-specific _struct_ref_seq segment (critical for fusion proteins like 8AMQ)
    if cys_lseq.lstrip("-").isdigit() and meta.get("uniprot_segments"):
        lseq_num = int(cys_lseq)
        for seg in meta["uniprot_segments"]:
            if seg["entity_id"] == cys_eid and (not seg["chain"] or seg["chain"] == cys_chain):
                if seg["beg"] <= lseq_num <= seg["end"]:
                    return seg["uniprot"]

    # 2. Check entity-level _struct_ref mapping (separates P450 from redox partner chains)
    ent_map = meta.get("entity_uniprots", {})
    if cys_eid in ent_map and ent_map[cys_eid]:
        # If RCSB SIFTS gave a single updated UniProt for this entry (e.g. 8E83 A0A072UMR6 vs Q49BZ0),
        # prefer the single SIFTS ID when entry has 1 polymer entity and 1 UniProt.
        if len(ent_map) == 1 and len(meta_rec.get("uniprots", [])) == 1:
            return meta_rec["uniprots"][0]
        return ent_map[cys_eid][0]

    # 3. Fallback to RCSB metadata only if unambiguous (single UniProt)
    if len(meta_rec.get("uniprots", [])) == 1:
        return meta_rec["uniprots"][0]
    return ""


def get_5ylw_ref_frame(struct_dir: pathlib.Path, str01_dir: pathlib.Path) -> Optional[Dict]:
    cif = find_cif("5YLW", struct_dir, str01_dir)
    if cif is None:
        return None
    _, frames = A.analyze_structure(cif)
    return frames.get("A")


def classify_domain_kingdom(orgs: List[str]) -> str:
    joined = " ".join(orgs)
    if any(h in joined for h in EUKARYOTE_HINTS):
        return "Eukaryote"
    return "Prokaryote/Other"


def analyze_entry(
    pid: str,
    meta_rec: dict,
    struct_dir: pathlib.Path,
    str01_dir: pathlib.Path,
    ref_5ylw: Optional[Dict],
) -> Tuple[List[dict], Optional[str]]:
    cif = find_cif(pid, struct_dir, str01_dir)
    if cif is None:
        return [], "mmCIF file missing"
    meta, all_atoms, struct_conns = A.parse_mmcif(cif)
    altloc_res = set(A.res_key(a) for a in all_atoms if a.get("label_alt_id", ".") not in (".", "?", ""))
    atoms = [a for a in all_atoms if a.get("label_alt_id", ".") in (".", "A", "?")]

    so4_atoms = [a for a in atoms if a["auth_comp_id"] == "SO4" and a.get("type_symbol", "") != "H"]
    hem_keys = sorted(set((a["auth_asym_id"], a["auth_seq_id"]) for a in atoms if a["auth_comp_id"] == "HEM"))
    if not hem_keys:
        return [], "No HEM residues found in _atom_site"

    rows = []
    for chain, hem_seq in hem_keys:
        hem_atoms = [
            a for a in atoms
            if a["auth_comp_id"] == "HEM" and a["auth_asym_id"] == chain and a["auth_seq_id"] == hem_seq
        ]
        fe_list = [a for a in hem_atoms if a["auth_atom_id"] == "FE"]
        if not fe_list:
            continue
        fe = fe_list[0]
        fe_xyz = A.xyz(fe)
        fe_b = A.safe_float(fe.get("B_iso_or_equiv"), 0.0)
        fe_occ = A.safe_float(fe.get("occupancy"), 1.0)

        n_atoms = {a["auth_atom_id"]: A.xyz(a) for a in hem_atoms if a["auth_atom_id"] in ("NA", "NB", "NC", "ND")}
        if len(n_atoms) != 4:
            continue

        # Closest CYS SG to Fe (< 5.0 A)
        cys_cands = []
        for a in atoms:
            if a["group_PDB"] == "ATOM" and a["auth_comp_id"] == "CYS" and a["auth_atom_id"] == "SG":
                d = A.dist(fe_xyz, A.xyz(a))
                if d < 5.0:
                    cys_cands.append((d, a))
        if not cys_cands:
            continue
        cys_cands.sort(key=lambda x: x[0])
        fe_sg, cys_atom = cys_cands[0]
        cys_sg_xyz = A.xyz(cys_atom)
        cys_chain = cys_atom["auth_asym_id"]
        cys_seq_str = cys_atom["auth_seq_id"]
        sg_occ = A.safe_float(cys_atom.get("occupancy"), 1.0)
        has_altloc = (A.res_key(fe) in altloc_res) or (A.res_key(cys_atom) in altloc_res)
        fe_sg_linked = A.has_fe_sg_struct_conn(struct_conns, cys_chain, cys_seq_str, chain, hem_seq)
        cyp_uniprot = resolve_cys_uniprot(meta, cys_atom, meta_rec)

        # Signed Fe out-of-N4-plane (+ = proximal toward Cys SG, - = distal)
        n_center = tuple(sum(n_atoms[k][i] for k in n_atoms) / 4.0 for i in range(3))
        heme_normal = A.norm(A.cross(A.sub(n_atoms["NA"], n_atoms["NC"]), A.sub(n_atoms["NB"], n_atoms["ND"])))
        if A.dot(heme_normal, A.sub(cys_sg_xyz, fe_xyz)) < 0:
            heme_normal = (-heme_normal[0], -heme_normal[1], -heme_normal[2])
        fe_oop_signed = A.dot(A.sub(fe_xyz, n_center), heme_normal)

        # Local Cys-loop angle, L-helix angle, and Kabsch superposition vs. 5YLW Chain A
        loop_deg = None
        lhelix_deg = None
        fe_shift_5ylw = None
        heme_tilt_5ylw = None
        if cys_seq_str.lstrip("-").isdigit():
            c_num = int(cys_seq_str)
            ca_map = {
                int(a["auth_seq_id"]): A.xyz(a)
                for a in atoms
                if a["group_PDB"] == "ATOM"
                and a["auth_asym_id"] == cys_chain
                and a["auth_atom_id"] == "CA"
                and a["auth_seq_id"].lstrip("-").isdigit()
            }
            if c_num in ca_map and (c_num - 2) in ca_map:
                v_loop = A.norm(A.sub(ca_map[c_num], ca_map[c_num - 2]))
                loop_deg = math.degrees(math.acos(max(-1.0, min(1.0, abs(A.dot(heme_normal, v_loop))))))
            if (c_num + 3) in ca_map and (c_num + 14) in ca_map:
                v_lh = A.norm(A.sub(ca_map[c_num + 14], ca_map[c_num + 3]))
                lhelix_deg = math.degrees(math.acos(max(-1.0, min(1.0, abs(A.dot(heme_normal, v_lh))))))
            if ref_5ylw is not None:
                window = [c_num + offset for offset in range(-2, 14)]
                if all(k in ca_map for k in window):
                    _, R, cp, cq = A.kabsch_fit([ca_map[k] for k in window], ref_5ylw["ca_window"])
                    aligned_fe = A.add(A.apply_rot(R, A.sub(fe_xyz, cp)), cq)
                    aligned_hn = A.norm(A.apply_rot(R, heme_normal))
                    fe_shift_5ylw = A.dist(aligned_fe, ref_5ylw["fe_xyz"])
                    heme_tilt_5ylw = math.degrees(
                        math.acos(max(-1.0, min(1.0, A.dot(aligned_hn, ref_5ylw["heme_normal"]))))
                    )

        # Distal hemisphere ligand (< 3.2 A, strictly on distal side relative to proximal Cys SG)
        prox_vec = A.sub(fe_xyz, cys_sg_xyz)
        distal_hits = []
        so4_distal_flag = False
        for a in atoms:
            if a["auth_comp_id"] == "HEM" and a["auth_asym_id"] == chain and a["auth_seq_id"] == hem_seq:
                continue
            if a["auth_asym_id"] == cys_chain and a["auth_seq_id"] == cys_seq_str:
                continue
            if a.get("type_symbol", "") == "H":
                continue
            axyz = A.xyz(a)
            d = A.dist(fe_xyz, axyz)
            if d < 4.5 and A.dot(A.sub(axyz, fe_xyz), prox_vec) > 0:
                if a["auth_comp_id"] == "SO4":
                    so4_distal_flag = True
                if d < 3.2:
                    distal_hits.append((d, a["auth_comp_id"]))
        distal_hits.sort(key=lambda x: x[0])
        if not distal_hits:
            distal_class = "None (>3.2 Å)"
            distal_comp = ""
            distal_dist = None
        else:
            distal_dist, distal_comp = distal_hits[0]
            if distal_comp == "HOH":
                distal_class = "Water (HOH)"
            elif distal_comp in BUFFER_CRYO_COMPS:
                distal_class = "Buffer/Cryo"
            else:
                distal_class = "Organic/Type-II"

        # Same-chain propionate contacts (distinct Arg/His/polar residues <= 3.5 A)
        prop_oxy = [a for a in hem_atoms if a["auth_atom_id"] in ("O1A", "O2A", "O1D", "O2D")]
        same_chain_polar = [
            a for a in atoms
            if a["group_PDB"] == "ATOM"
            and a["auth_asym_id"] == cys_chain
            and a.get("type_symbol", "") in ("N", "O", "S")
        ]
        min_prop_arg = 99.0
        prop_polar_res = set()
        prop_arg_his_seq = set()
        for po in prop_oxy:
            px = A.xyz(po)
            for a in same_chain_polar:
                d = A.dist(px, A.xyz(a))
                if a["auth_comp_id"] == "ARG" and a["auth_atom_id"] in ("NE", "NH1", "NH2") and d < min_prop_arg:
                    min_prop_arg = d
                if d <= 3.5:
                    if a["auth_comp_id"] in POLAR_PROP_RES or a["auth_atom_id"] == "N":
                        prop_polar_res.add(f"{a['auth_comp_id']}{a['auth_seq_id']}")
                    if a["auth_comp_id"] in ("ARG", "HIS"):
                        prop_arg_his_seq.add(a["auth_seq_id"])

        # Proximal SO4 check: within 4.5 A of Cys-5..Cys+2, EXCLUDING distal-cavity SO4 (e.g. 1PHE)
        so4_near_loop = False
        so4_hbonds_prop_anchor = False
        if so4_atoms and not so4_distal_flag and cys_seq_str.lstrip("-").isdigit():
            c_num = int(cys_seq_str)
            loop_seq = {str(x) for x in range(c_num - 5, c_num + 3)}
            loop_atoms = [
                a for a in atoms
                if a["group_PDB"] == "ATOM"
                and a["auth_asym_id"] == cys_chain
                and a["auth_seq_id"] in loop_seq
                and a.get("type_symbol", "") != "H"
            ]
            for la in loop_atoms:
                lx = A.xyz(la)
                if any(A.dist(lx, A.xyz(sa)) <= 4.5 for sa in so4_atoms):
                    so4_near_loop = True
                    break
            if prop_arg_his_seq:
                anchor_atoms = [
                    a for a in same_chain_polar
                    if a["auth_seq_id"] in prop_arg_his_seq
                ]
                for aa in anchor_atoms:
                    ax = A.xyz(aa)
                    if any(A.dist(ax, A.xyz(sa)) <= 3.5 for sa in so4_atoms):
                        so4_hbonds_prop_anchor = True
                        break

        ca_bs = [
            A.safe_float(a.get("B_iso_or_equiv"), 0.0)
            for a in atoms
            if a["group_PDB"] == "ATOM" and a["auth_asym_id"] == cys_chain and a["auth_atom_id"] == "CA"
        ]
        med_ca_b = statistics.median(ca_bs) if ca_bs else 1.0
        b_ratio = fe_b / med_ca_b if med_ca_b > 0 else 1.0

        rows.append({
            "pdb_id": pid,
            "chain": chain,
            "cys_chain": cys_chain,
            "res_A": meta_rec["res"],
            "r_free": round(meta["r_free"], 3) if meta["r_free"] is not None else "",
            "cyp_uniprot": cyp_uniprot,
            "kingdom": classify_domain_kingdom(meta_rec.get("orgs", [])),
            "has_so4": "SO4" in meta_rec["ligs"],
            "so4_distal": so4_distal_flag,
            "so4_near_cys_loop": so4_near_loop,
            "so4_hbonds_prop_anchor": so4_hbonds_prop_anchor,
            "fe_sg_A": round(fe_sg, 3),
            "fe_sg_struct_conn": fe_sg_linked,
            "fe_oop_signed_A": round(fe_oop_signed, 3),
            "heme_loop_angle_deg": round(loop_deg, 2) if loop_deg is not None else "",
            "heme_lhelix_angle_deg": round(lhelix_deg, 2) if lhelix_deg is not None else "",
            "fe_shift_vs_5ylw_A": round(fe_shift_5ylw, 3) if fe_shift_5ylw is not None else "",
            "heme_tilt_vs_5ylw_deg": round(heme_tilt_5ylw, 2) if heme_tilt_5ylw is not None else "",
            "distal_class": distal_class,
            "distal_comp": distal_comp,
            "distal_dist_A": round(distal_dist, 3) if distal_dist is not None else "",
            "min_prop_arg_A": round(min_prop_arg, 2) if min_prop_arg < 50 else "",
            "prop_polar_residues_3_5A": len(prop_polar_res),
            "fe_b_ratio": round(b_ratio, 3),
            "fe_occ": round(fe_occ, 2),
            "sg_occ": round(sg_occ, 2),
            "has_altloc": has_altloc,
        })
    if not rows:
        return [], "No HEM with proximal CYS SG (<5.0 A) and 4 pyrrole N atoms"
    return rows, None


def percentile_linear(vals: List[float], q: float) -> float:
    s = sorted(vals)
    if not s:
        return float("nan")
    pos = (len(s) - 1) * q
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return s[lo]
    return s[lo] + (s[hi] - s[lo]) * (pos - lo)


def mann_whitney_u(x: List[float], y: List[float]) -> Dict[str, float]:
    """Two-sided Mann-Whitney U test (tie-corrected normal approx) + Hodges-Lehmann shift + bootstrap 95% CI."""
    n1, n2 = len(x), len(y)
    if n1 == 0 or n2 == 0:
        return {"n1": n1, "n2": n2, "u": float("nan"), "p": float("nan"), "hl_diff": float("nan"), "ci_lo": float("nan"), "ci_hi": float("nan")}
    combined = [(v, 0) for v in x] + [(v, 1) for v in y]
    combined.sort(key=lambda t: t[0])
    ranks = [0.0] * len(combined)
    tie_term = 0.0
    i = 0
    while i < len(combined):
        j = i + 1
        while j < len(combined) and combined[j][0] == combined[i][0]:
            j += 1
        avg_r = 0.5 * (i + 1 + j)
        for k in range(i, j):
            ranks[k] = avg_r
        t = j - i
        if t > 1:
            tie_term += t * t * t - t
        i = j
    r1 = sum(r for r, (_, grp) in zip(ranks, combined) if grp == 0)
    u1 = r1 - n1 * (n1 + 1) / 2.0
    u2 = n1 * n2 - u1
    u = min(u1, u2)
    N = n1 + n2
    mu = n1 * n2 / 2.0
    sigma = math.sqrt((n1 * n2 / 12.0) * ((N + 1) - tie_term / (N * (N - 1)))) if N > 1 else 0.0
    z = (abs(u1 - mu) - 0.5) / sigma if sigma > 0 else 0.0
    p = math.erfc(max(0.0, z) / math.sqrt(2.0))

    diffs = [a - b for a in x for b in y]
    hl = statistics.median(diffs)

    rng = random.Random(42)
    boot = []
    for _ in range(2000):
        bx = [x[rng.randrange(n1)] for _ in range(n1)]
        by = [y[rng.randrange(n2)] for _ in range(n2)]
        boot.append(statistics.median(bx) - statistics.median(by))
    ci_lo = percentile_linear(boot, 0.025)
    ci_hi = percentile_linear(boot, 0.975)
    return {"n1": n1, "n2": n2, "u": u, "p": p, "hl_diff": hl, "ci_lo": ci_lo, "ci_hi": ci_hi}


def wilcoxon_signed_rank(diffs: List[float]) -> Dict[str, float]:
    """Two-sided Wilcoxon signed-rank test on non-zero paired differences (normal approximation)."""
    nz = [d for d in diffs if abs(d) > 1e-12]
    n = len(nz)
    if n < 3:
        return {"n": n, "med_diff": statistics.median(diffs) if diffs else float("nan"), "p": float("nan")}
    order = sorted((abs(d), 1 if d > 0 else -1) for d in nz)
    w_plus = 0.0
    w_minus = 0.0
    tie_term = 0.0
    i = 0
    while i < n:
        j = i + 1
        while j < n and order[j][0] == order[i][0]:
            j += 1
        avg_r = 0.5 * (i + 1 + j)
        for k in range(i, j):
            if order[k][1] > 0:
                w_plus += avg_r
            else:
                w_minus += avg_r
        t = j - i
        if t > 1:
            tie_term += t * t * t - t
        i = j
    mu = n * (n + 1) / 4.0
    var = (n * (n + 1) * (2 * n + 1) - 0.5 * tie_term) / 24.0
    sigma = math.sqrt(var) if var > 0 else 0.0
    z = (abs(w_plus - mu) - 0.5) / sigma if sigma > 0 else 0.0
    p = math.erfc(max(0.0, z) / math.sqrt(2.0))
    return {"n": n, "med_diff": statistics.median(diffs), "w_plus": w_plus, "w_minus": w_minus, "p": p}


def dedup_by_uniprot(rows: List[dict]) -> List[dict]:
    nr: Dict[str, dict] = {}
    for r in rows:
        u = r["cyp_uniprot"]
        if not u:
            continue
        if u not in nr or (r["res_A"], r["pdb_id"], r["chain"]) < (nr[u]["res_A"], nr[u]["pdb_id"], nr[u]["chain"]):
            nr[u] = r
    return list(nr.values())


def main():
    parser = argparse.ArgumentParser(description="Build STR-R02 Global PDB P450 Heme Geometry Atlas.")
    parser.add_argument("--structures-dir", type=pathlib.Path, default=HERE / "structures")
    parser.add_argument("--str01-dir", type=pathlib.Path, default=HERE.parent / "STR-R01" / "structures")
    parser.add_argument("--selected-json", type=pathlib.Path, default=HERE / "selected_entries.json")
    parser.add_argument("--out-dir", type=pathlib.Path, default=HERE)
    parser.add_argument("--download", action="store_true", help="Download missing mmCIFs from RCSB PDB.")
    args = parser.parse_args()

    sel = json.loads(args.selected_json.read_text(encoding="utf-8"))
    if args.download:
        download_missing(list(sel.keys()), args.structures_dir, args.str01_dir)

    ref_5ylw = get_5ylw_ref_frame(args.structures_dir, args.str01_dir)
    if ref_5ylw is None:
        raise FileNotFoundError("Reference structure 5YLW is required for Kabsch superposition.")

    all_rows = []
    skipped = {}
    for pid, rec in sorted(sel.items()):
        rows, reason = analyze_entry(pid, rec, args.structures_dir, args.str01_dir, ref_5ylw)
        if rows:
            all_rows.extend(rows)
        elif reason:
            skipped[pid] = reason

    out_csv = args.out_dir / "str_r02_heme_atlas.csv"
    out_summary = args.out_dir / "str_r02_summary.md"
    out_skipped = args.out_dir / "skipped_entries.json"

    fieldnames = [
        "pdb_id", "chain", "cys_chain", "res_A", "r_free", "cyp_uniprot", "kingdom",
        "has_so4", "so4_distal", "so4_near_cys_loop", "so4_hbonds_prop_anchor",
        "fe_sg_A", "fe_sg_struct_conn", "fe_oop_signed_A", "heme_loop_angle_deg",
        "heme_lhelix_angle_deg", "fe_shift_vs_5ylw_A", "heme_tilt_vs_5ylw_deg",
        "distal_class", "distal_comp", "distal_dist_A", "min_prop_arg_A",
        "prop_polar_residues_3_5A", "fe_b_ratio", "fe_occ", "sg_occ", "has_altloc",
    ]
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        w.writeheader()
        w.writerows(all_rows)
    out_skipped.write_text(json.dumps(skipped, indent=2) + "\n", encoding="utf-8", newline="\n")

    # Background excluding 8E83 (no self-leakage)
    bg_all = [r for r in all_rows if r["pdb_id"] != "8E83"]
    nr_bg = dedup_by_uniprot(bg_all)
    nr_res20 = dedup_by_uniprot([r for r in bg_all if r["res_A"] <= 2.0])
    nr_hoh = dedup_by_uniprot([r for r in bg_all if r["distal_class"] == "Water (HOH)"])
    nr_euk = dedup_by_uniprot([r for r in bg_all if r["kingdom"] == "Eukaryote"])
    nr_linked = dedup_by_uniprot([r for r in bg_all if r["fe_sg_struct_conn"]])
    nr_unlinked = dedup_by_uniprot([r for r in bg_all if not r["fe_sg_struct_conn"]])

    # Symmetric per-UniProt SO4 comparison (excluding 8E83 and distal-SO4 chains)
    so4_loop_nr = dedup_by_uniprot([r for r in bg_all if r["so4_near_cys_loop"] and not r["so4_distal"]])
    so4_other_nr = dedup_by_uniprot([r for r in bg_all if r["has_so4"] and not r["so4_near_cys_loop"] and not r["so4_distal"]])
    no_so4_nr = dedup_by_uniprot([r for r in bg_all if not r["has_so4"]])
    mwu_loop_vs_noso4 = mann_whitney_u([r["fe_sg_A"] for r in so4_loop_nr], [r["fe_sg_A"] for r in no_so4_nr])
    mwu_loop_vs_so4other = mann_whitney_u([r["fe_sg_A"] for r in so4_loop_nr], [r["fe_sg_A"] for r in so4_other_nr])

    # Within-enzyme paired Wilcoxon test (UniProt enzymes having BOTH so4_near_cys_loop=True and False)
    by_u: Dict[str, Dict[bool, List[float]]] = {}
    for r in bg_all:
        u = r["cyp_uniprot"]
        if not u or r["so4_distal"]:
            continue
        by_u.setdefault(u, {True: [], False: []})[r["so4_near_cys_loop"]].append(r["fe_sg_A"])
    paired_diffs = []
    paired_enzymes = []
    for u, grp in sorted(by_u.items()):
        if grp[True] and grp[False]:
            d = statistics.median(grp[True]) - statistics.median(grp[False])
            paired_diffs.append(d)
            paired_enzymes.append((u, statistics.median(grp[True]), statistics.median(grp[False]), d))
    wilc = wilcoxon_signed_rank(paired_diffs)

    # All-chain SO4 counts (for transparency against pseudoreplication)
    so4_loop_all = [r for r in bg_all if r["so4_near_cys_loop"] and not r["so4_distal"]]
    so4_u_counts: Dict[str, int] = {}
    for r in so4_loop_all:
        so4_u_counts[r["cyp_uniprot"]] = so4_u_counts.get(r["cyp_uniprot"], 0) + 1
    top_pseudo = sorted(so4_u_counts.items(), key=lambda x: -x[1])[:3]

    e83 = [r for r in all_rows if r["pdb_id"] == "8E83"]
    ylw = [r for r in all_rows if r["pdb_id"] == "5YLW"]

    def metric_row(label: str, key: str, fmt: str = ".3f", unit: str = "") -> str:
        vals = [float(r[key]) for r in nr_bg if r[key] != ""]
        e_str = " / ".join(f"{float(x[key]):{fmt}}" for x in e83 if x[key] != "")
        y_str = f"{float(ylw[0][key]):{fmt}}" if (ylw and ylw[0][key] != "") else "NA"
        return (
            f"| **{label}** | {percentile_linear(vals, 0.05):{fmt}} | {percentile_linear(vals, 0.25):{fmt}} | "
            f"{percentile_linear(vals, 0.50):{fmt}} | {percentile_linear(vals, 0.75):{fmt}} | "
            f"{percentile_linear(vals, 0.95):{fmt}} | {percentile_linear(vals, 0.99):{fmt}} | {e_str} | {y_str} |"
        )

    md = [
        "# STR-R02 Global PDB P450 Heme Geometry Atlas",
        "",
        f"- **Structures analyzed:** **{len(all_rows)}** heme chains across **{len(set(r['pdb_id'] for r in all_rows))}** experimental PDB entries (≤ 2.8 Å; {len(skipped)} of {len(sel)} selected entries excluded and logged in `skipped_entries.json`).",
        f"- **Non-redundant CYP background (excluding `8E83`):** **{len(nr_bg)}** unique UniProt CYP enzymes (mapped strictly to the proximal `Cys` polymer chain/domain, eliminating non-CYP redox-partner double-counting).",
        "- **Signed `Fe OOP` convention:** `+` = proximal doming toward `Cys Sγ`; `-` = distal displacement toward the active site.",
        "- **Core superposition:** 16-residue proximal Cys-loop + L-helix `Cα` core (`Cys-2 .. Cys+13`) superposed onto canonical plant P450 `5YLW` Chain A.",
        "",
        "## Empirical Background Distribution (Non-Redundant UniProt CYPs, Excluding `8E83`)",
        "",
        "| Metric | p05 | p25 | Median (p50) | p75 | p95 | p99 | 8E83 (A / B) | 5YLW (A) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
        metric_row("Fe–Sγ (Å)", "fe_sg_A", ".3f"),
        metric_row("Signed Fe OOP (Å)", "fe_oop_signed_A", "+.3f"),
        metric_row("Heme–Cys-Loop Angle (°)", "heme_loop_angle_deg", ".1f"),
        metric_row("Heme–L-Helix Angle (°)", "heme_lhelix_angle_deg", ".1f"),
        metric_row("Fe Shift vs. 5YLW (Å)", "fe_shift_vs_5ylw_A", ".2f"),
        metric_row("Heme Tilt vs. 5YLW (°)", "heme_tilt_vs_5ylw_deg", ".1f"),
        metric_row("Fe B / Protein CA B", "fe_b_ratio", ".2f"),
        "",
        "## Stratified `Fe–Sγ` Sensitivity Checks (Non-Redundant Background, Excluding `8E83`)",
        "",
        "| Subset | n (UniProt) | Median Fe–Sγ (Å) | p95 Fe–Sγ (Å) | Max Heme Tilt vs. 5YLW (°) |",
        "| :--- | :---: | :---: | :---: | :---: |",
    ]
    for lbl, sub_rows in [
        ("All non-redundant CYPs", nr_bg),
        ("High resolution (≤ 2.0 Å, matching `8E83`)", nr_res20),
        ("Aqua-coordinated (`Water (HOH)`, matching `8E83`)", nr_hoh),
        ("Eukaryotic CYPs", nr_euk),
        ("Explicit `_struct_conn` `FE–SG` link present", nr_linked),
        ("No `_struct_conn` `FE–SG` link", nr_unlinked),
    ]:
        fvals = [r["fe_sg_A"] for r in sub_rows]
        tvals = [float(r["heme_tilt_vs_5ylw_deg"]) for r in sub_rows if r["heme_tilt_vs_5ylw_deg"] != ""]
        max_t = f"{max(tvals):.1f}" if tvals else "NA"
        md.append(
            f"| {lbl} | {len(sub_rows)} | {percentile_linear(fvals, 0.50):.3f} | {percentile_linear(fvals, 0.95):.3f} | {max_t} |"
        )

    md.extend([
        "",
        "## Proximal Sulfate (`SO4`) Comparison (Deduplicated & Paired Within-Enzyme Tests)",
        "",
        "Chains where `SO4` coordinates the distal active-site face (e.g., `1PHE`, where `SO4` is the distal axial ligand at `2.014 Å`) and `8E83` itself are excluded from the background test arms. "
        f"Across all redundant chains with proximal `SO4` (`n = {len(so4_loop_all)}`), just {len(so4_loop_nr)} unique UniProt enzymes are represented (top contributor: "
        + ", ".join(f"`{u}` = {c} chains" for u, c in top_pseudo)
        + "); all hypothesis tests below therefore deduplicate identically to 1 chain per UniProt enzyme or pair within the same enzyme.",
        "",
        f"- **Per-UniProt deduplicated `SO4` near Cys-loop (`n = {len(so4_loop_nr)}`) vs. no `SO4` (`n = {len(no_so4_nr)}`):** "
        f"median `Fe–Sγ` = **{percentile_linear([r['fe_sg_A'] for r in so4_loop_nr], 0.50):.3f} Å** vs. **{percentile_linear([r['fe_sg_A'] for r in no_so4_nr], 0.50):.3f} Å** "
        f"(Hodges–Lehmann Δ = `{mwu_loop_vs_noso4['hl_diff']:+.3f} Å`, 95% bootstrap CI `[{mwu_loop_vs_noso4['ci_lo']:+.3f}, {mwu_loop_vs_noso4['ci_hi']:+.3f}] Å`, two-sided Mann–Whitney U `p = {mwu_loop_vs_noso4['p']:.3f}`).",
        f"- **Per-UniProt deduplicated `SO4` near Cys-loop (`n = {len(so4_loop_nr)}`) vs. `SO4` elsewhere in crystal (`n = {len(so4_other_nr)}`):** "
        f"median `Fe–Sγ` = **{percentile_linear([r['fe_sg_A'] for r in so4_loop_nr], 0.50):.3f} Å** vs. **{percentile_linear([r['fe_sg_A'] for r in so4_other_nr], 0.50):.3f} Å** "
        f"(Hodges–Lehmann Δ = `{mwu_loop_vs_so4other['hl_diff']:+.3f} Å`, two-sided Mann–Whitney U `p = {mwu_loop_vs_so4other['p']:.3f}`).",
        f"- **Within-enzyme paired Wilcoxon signed-rank test (`n = {len(paired_diffs)}` enzymes with both states):** "
        f"median within-enzyme Δ(`SO4 near loop` − `no SO4 near loop`) = **`{wilc['med_diff']:+.3f} Å`** (two-sided `p = {wilc['p']:.3f}`).",
        "",
        "## Top 10 Outliers in Heme Tilt vs. `5YLW` (All Chains)",
        "",
        "| PDB | Chain | Res (Å) | Heme Tilt vs. 5YLW (°) | Fe Shift vs. 5YLW (Å) | L-Helix Angle (°) | Fe–Sγ (Å) | SO4 Near Loop | Distal Ligand |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |",
    ])
    tilt_outliers = sorted(
        [r for r in all_rows if r["heme_tilt_vs_5ylw_deg"] != ""],
        key=lambda x: -float(x["heme_tilt_vs_5ylw_deg"]),
    )
    for o in tilt_outliers[:10]:
        d_lbl = o["distal_class"] if not o["distal_comp"] or o["distal_comp"] == "HOH" else f"{o['distal_class']} ({o['distal_comp']})"
        md.append(
            f"| {o['pdb_id']} | {o['chain']} | {o['res_A']:.2f} | {float(o['heme_tilt_vs_5ylw_deg']):.1f} | {float(o['fe_shift_vs_5ylw_A']):.2f} | "
            f"{float(o['heme_lhelix_angle_deg']):.1f} | {o['fe_sg_A']:.3f} | {'Yes' if o['so4_near_cys_loop'] else 'No'} | {d_lbl} |"
        )

    md.extend([
        "",
        "## Top 20 Longest `Fe–Sγ` Chains (`≥ 2.50 Å`)",
        "",
        "| PDB | Chain | Res (Å) | Fe–Sγ (Å) | FE–SG Link | Heme Tilt vs. 5YLW (°) | SO4 Near Loop | Distal Ligand |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |",
    ])
    sg_outliers = sorted([r for r in all_rows if r["fe_sg_A"] >= 2.50], key=lambda x: -x["fe_sg_A"])
    for o in sg_outliers[:20]:
        d_lbl = o["distal_class"] if not o["distal_comp"] or o["distal_comp"] == "HOH" else f"{o['distal_class']} ({o['distal_comp']})"
        t_s = f"{float(o['heme_tilt_vs_5ylw_deg']):.1f}" if o["heme_tilt_vs_5ylw_deg"] != "" else "NA"
        md.append(
            f"| {o['pdb_id']} | {o['chain']} | {o['res_A']:.2f} | {o['fe_sg_A']:.3f} | {'Yes' if o['fe_sg_struct_conn'] else 'No'} | {t_s} | "
            f"{'Yes' if o['so4_near_cys_loop'] else 'No'} | {d_lbl} |"
        )

    out_summary.write_text("\n".join(md) + "\n", encoding="utf-8", newline="\n")
    print("Wrote:", out_csv)
    print("Wrote:", out_summary)
    print("Wrote:", out_skipped)


if __name__ == "__main__":
    main()
