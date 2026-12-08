"""Download 282 selected P450 mmCIFs and build the STR-R02 Global Heme Geometry Atlas."""

import csv
import gzip
import json
import math
import pathlib
import shlex
import subprocess
import sys

sys.path.insert(0, r"C:\Users\user\Documents\antigravity\intelligent-mendel\cyp_atlas\STR-R01")
import audit_str_r01 as A

ROOT = pathlib.Path(r"C:\Users\user\Documents\antigravity\intelligent-mendel\cyp_atlas\STR-R02")
STRUCT_DIR = ROOT / "structures"
STR01_DIR = pathlib.Path(r"C:\Users\user\Documents\antigravity\intelligent-mendel\cyp_atlas\STR-R01\structures")
SELECTED_JSON = ROOT / "selected_entries.json"
DL_SCRIPT = r"C:\Users\user\.gemini\config\plugins\structural-biology\skills\pdb_database\scripts\download_coordinate_files.py"
OUT_CSV = ROOT / "str_r02_heme_atlas.csv"
OUT_SUMMARY = ROOT / "str_r02_summary.md"


def download_missing(pdb_ids):
    STRUCT_DIR.mkdir(parents=True, exist_ok=True)
    needed = []
    for pid in sorted(pdb_ids):
        fname = f"pdb_0000{pid.lower()}.cif.gz"
        cif_name = f"pdb_0000{pid.lower()}.cif"
        if (STRUCT_DIR / fname).exists() or (STRUCT_DIR / cif_name).exists():
            continue
        if (STR01_DIR / fname).exists() or (STR01_DIR / cif_name).exists():
            continue
        needed.append(pid)

    print(f"Need to download {len(needed)} / {len(pdb_ids)} structures")
    chunk = 40
    for i in range(0, len(needed), chunk):
        ids_str = ",".join(needed[i : i + chunk])
        cmd = ["uv", "run", DL_SCRIPT, "--ids", ids_str, "--format", "mmcif", "--output_dir", str(STRUCT_DIR)]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            print(f"Download chunk {i} warning:", res.stderr[:300])
        else:
            print(f"Downloaded chunk {i}..{min(i+chunk, len(needed))}")


def find_cif(pid: str):
    for d in (STR01_DIR, STRUCT_DIR):
        cif = d / f"pdb_0000{pid.lower()}.cif"
        if cif.exists():
            return cif
        gz = d / f"pdb_0000{pid.lower()}.cif.gz"
        if gz.exists():
            cif.write_bytes(gzip.decompress(gz.read_bytes()))
            return cif
    return None


def analyze_entry(pid: str, meta_rec: dict):
    cif = find_cif(pid)
    if not cif:
        return []
    _, all_atoms = A.parse_mmcif_atoms(cif)
    atoms = [a for a in all_atoms if a.get("label_alt_id", ".") in (".", "A", "?")]

    so4_atoms = [a for a in atoms if a["auth_comp_id"] == "SO4"]
    hem_keys = sorted(set((a["auth_asym_id"], a["auth_seq_id"]) for a in atoms if a["auth_comp_id"] == "HEM"))

    rows = []
    for chain, hem_seq in hem_keys:
        hem_atoms = [a for a in atoms if a["auth_comp_id"] == "HEM" and a["auth_asym_id"] == chain and a["auth_seq_id"] == hem_seq]
        fe_list = [a for a in hem_atoms if a["auth_atom_id"] == "FE"]
        if not fe_list:
            continue
        fe = fe_list[0]
        fe_xyz = A.xyz(fe)
        fe_b = float(fe.get("B_iso_or_equiv", "0"))

        n_atoms = {a["auth_atom_id"]: A.xyz(a) for a in hem_atoms if a["auth_atom_id"] in ("NA", "NB", "NC", "ND")}
        if len(n_atoms) != 4:
            continue
        n_center = tuple(sum(n_atoms[k][i] for k in n_atoms) / 4.0 for i in range(3))
        heme_normal = A.norm(A.cross(A.sub(n_atoms["NA"], n_atoms["NC"]), A.sub(n_atoms["NB"], n_atoms["ND"])))
        fe_oop = abs(A.dot(A.sub(fe_xyz, n_center), heme_normal))

        # Closest CYS SG to Fe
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
        cys_chain = cys_atom["auth_asym_id"]
        cys_seq_str = cys_atom["auth_seq_id"]

        # Local Cys-loop CA frame angle (heme normal vs CA(Cys-2)->CA(Cys))
        tilt_deg = None
        if cys_seq_str.lstrip("-").isdigit():
            c_num = int(cys_seq_str)
            ca_cys = [a for a in atoms if a["group_PDB"] == "ATOM" and a["auth_asym_id"] == cys_chain and a["auth_seq_id"] == str(c_num) and a["auth_atom_id"] == "CA"]
            ca_m2 = [a for a in atoms if a["group_PDB"] == "ATOM" and a["auth_asym_id"] == cys_chain and a["auth_seq_id"] == str(c_num - 2) and a["auth_atom_id"] == "CA"]
            if ca_cys and ca_m2:
                v_loop = A.norm(A.sub(A.xyz(ca_cys[0]), A.xyz(ca_m2[0])))
                cos_t = max(-1.0, min(1.0, abs(A.dot(heme_normal, v_loop))))
                tilt_deg = math.degrees(math.acos(cos_t))

        # Distal ligand (<3.2 A, excluding HEM and proximal CYS)
        distal_hits = []
        for a in atoms:
            if a["auth_comp_id"] == "HEM" and a["auth_asym_id"] == chain and a["auth_seq_id"] == hem_seq:
                continue
            if a["auth_asym_id"] == cys_chain and a["auth_seq_id"] == cys_seq_str:
                continue
            if a.get("type_symbol", "") == "H":
                continue
            d = A.dist(fe_xyz, A.xyz(a))
            if d < 3.2:
                distal_hits.append((d, a["auth_comp_id"]))
        distal_hits.sort(key=lambda x: x[0])
        if not distal_hits:
            distal_class = "empty_gt_3.2A"
            distal_comp = ""
            distal_dist = None
        else:
            distal_dist, distal_comp = distal_hits[0]
            distal_class = "HOH" if distal_comp == "HOH" else "ligand"

        # Propionate-Arg contacts
        prop_oxy = [a for a in hem_atoms if a["auth_atom_id"] in ("O1A", "O2A", "O1D", "O2D")]
        arg_n = [a for a in atoms if a["group_PDB"] == "ATOM" and a["auth_comp_id"] == "ARG" and a["auth_atom_id"] in ("NE", "NH1", "NH2")]
        min_prop_arg = 99.0
        prop_arg_35 = 0
        for po in prop_oxy:
            px = A.xyz(po)
            for rn in arg_n:
                d = A.dist(px, A.xyz(rn))
                if d < min_prop_arg:
                    min_prop_arg = d
                if d <= 3.5:
                    prop_arg_35 += 1

        # SO4 near proximal Cys-loop (Cys-5..Cys+2 within 4.5 A)
        so4_near_loop = False
        if so4_atoms and cys_seq_str.lstrip("-").isdigit():
            c_num = int(cys_seq_str)
            loop_seq = {str(x) for x in range(c_num - 5, c_num + 3)}
            loop_atoms = [a for a in atoms if a["group_PDB"] == "ATOM" and a["auth_asym_id"] == cys_chain and a["auth_seq_id"] in loop_seq and a.get("type_symbol", "") != "H"]
            for la in loop_atoms:
                lx = A.xyz(la)
                if any(A.dist(lx, A.xyz(sa)) <= 4.5 for sa in so4_atoms):
                    so4_near_loop = True
                    break

        ca_bs = sorted(float(a.get("B_iso_or_equiv", "0")) for a in atoms if a["group_PDB"] == "ATOM" and a["auth_asym_id"] == chain and a["auth_atom_id"] == "CA")
        med_ca_b = ca_bs[len(ca_bs) // 2] if ca_bs else 1.0
        b_ratio = fe_b / med_ca_b if med_ca_b > 0 else 1.0

        rows.append({
            "pdb_id": pid,
            "chain": chain,
            "res_A": meta_rec["res"],
            "uniprot": ";".join(meta_rec["uniprots"]),
            "has_so4": "SO4" in meta_rec["ligs"],
            "so4_near_cys_loop": so4_near_loop,
            "fe_sg_A": round(fe_sg, 3),
            "fe_oop_A": round(fe_oop, 3),
            "heme_loop_angle_deg": round(tilt_deg, 2) if tilt_deg is not None else "",
            "distal_class": distal_class,
            "distal_comp": distal_comp,
            "distal_dist_A": round(distal_dist, 3) if distal_dist is not None else "",
            "min_prop_arg_A": round(min_prop_arg, 2) if min_prop_arg < 50 else "",
            "prop_arg_contacts_3_5A": prop_arg_35,
            "fe_b_ratio": round(b_ratio, 3),
        })
    return rows


def pct(vals, q):
    s = sorted(vals)
    if not s:
        return float("nan")
    idx = int(round((len(s) - 1) * q))
    return s[idx]


def main():
    sel = json.loads(SELECTED_JSON.read_text(encoding="utf-8"))
    download_missing(sel.keys())

    all_rows = []
    for pid, rec in sorted(sel.items()):
        all_rows.extend(analyze_entry(pid, rec))

    fieldnames = [
        "pdb_id", "chain", "res_A", "uniprot", "has_so4", "so4_near_cys_loop",
        "fe_sg_A", "fe_oop_A", "heme_loop_angle_deg", "distal_class", "distal_comp",
        "distal_dist_A", "min_prop_arg_A", "prop_arg_contacts_3_5A", "fe_b_ratio",
    ]
    with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(all_rows)

    # Deduplicate to 1 chain per UniProt (best res, chain A preferred) for clean background distribution
    nr = {}
    for r in all_rows:
        for u in r["uniprot"].split(";"):
            if not u:
                continue
            if u not in nr or (r["res_A"], r["chain"]) < (nr[u]["res_A"], nr[u]["chain"]):
                nr[u] = r
    nr_rows = list(nr.values())

    fe_sg_nr = [r["fe_sg_A"] for r in nr_rows]
    fe_oop_nr = [r["fe_oop_A"] for r in nr_rows]
    so4_loop_rows = [r for r in all_rows if r["so4_near_cys_loop"]]
    no_so4_rows = [r for r in nr_rows if not r["has_so4"]]

    e83 = [r for r in all_rows if r["pdb_id"] == "8E83"]
    ylw = [r for r in all_rows if r["pdb_id"] == "5YLW"]

    md = [
        "# STR-R02 Global PDB P450 Heme Geometry Atlas\n",
        f"- Total heme chains analyzed: **{len(all_rows)}** across **{len(set(r['pdb_id'] for r in all_rows))}** PDB structures",
        f"- Non-redundant UniProt CYP enzymes: **{len(nr_rows)}**\n",
        "## Empirical Background Distribution (Non-Redundant UniProt CYPs)\n",
        "| Metric | p05 | p25 | Median (p50) | p75 | p95 | p99 | 8E83 (A / B) | 5YLW (A) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
        f"| **Fe–Sγ (Å)** | {pct(fe_sg_nr,0.05):.3f} | {pct(fe_sg_nr,0.25):.3f} | {pct(fe_sg_nr,0.50):.3f} | {pct(fe_sg_nr,0.75):.3f} | {pct(fe_sg_nr,0.95):.3f} | {pct(fe_sg_nr,0.99):.3f} | {' / '.join(str(x['fe_sg_A']) for x in e83)} | {ylw[0]['fe_sg_A'] if ylw else 'NA'} |",
        f"| **Fe out-of-N4-plane (Å)** | {pct(fe_oop_nr,0.05):.3f} | {pct(fe_oop_nr,0.25):.3f} | {pct(fe_oop_nr,0.50):.3f} | {pct(fe_oop_nr,0.75):.3f} | {pct(fe_oop_nr,0.95):.3f} | {pct(fe_oop_nr,0.99):.3f} | {' / '.join(str(x['fe_oop_A']) for x in e83)} | {ylw[0]['fe_oop_A'] if ylw else 'NA'} |",
        "\n## Does SO4 Near the Proximal Cys-Loop Shift Fe–Sγ?\n",
        f"- Chains with `SO4` within 4.5 Å of Cys-loop (`n = {len(so4_loop_rows)}`): median `Fe–Sγ` = **{pct([r['fe_sg_A'] for r in so4_loop_rows], 0.5):.3f} Å** (p95 = {pct([r['fe_sg_A'] for r in so4_loop_rows], 0.95):.3f} Å)",
        f"- Non-redundant chains without `SO4` (`n = {len(no_so4_rows)}`): median `Fe–Sγ` = **{pct([r['fe_sg_A'] for r in no_so4_rows], 0.5):.3f} Å** (p95 = {pct([r['fe_sg_A'] for r in no_so4_rows], 0.95):.3f} Å)",
        "\n## Top Outliers in `Fe–Sγ` (>= 2.50 Å)\n",
        "| PDB | Chain | Res (A) | Fe–Sγ (A) | SO4 near loop? | Distal |",
        "| :--- | :---: | :---: | :---: | :---: | :--- |",
    ]
    outliers = sorted([r for r in all_rows if r["fe_sg_A"] >= 2.50], key=lambda x: -x["fe_sg_A"])
    for o in outliers[:20]:
        md.append(f"| {o['pdb_id']} | {o['chain']} | {o['res_A']} | {o['fe_sg_A']} | {o['so4_near_cys_loop']} | {o['distal_class']} ({o['distal_comp']}) |")

    OUT_SUMMARY.write_text("\n".join(md), encoding="utf-8")
    print("Wrote:", OUT_CSV)
    print("Wrote:", OUT_SUMMARY)


if __name__ == "__main__":
    main()
