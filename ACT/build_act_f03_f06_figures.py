# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biopython",
#     "matplotlib",
#     "numpy",
# ]
# ///
"""PR #23 (ACT-F03/F06) PandaMap qualification QC (precision + recall), ACT-contact-schema mapping, and pure-vector SVG plate.

1. Audits PandaMap (v4.10.0 @ 43bbdb27fa9a9548308015bad455e83f4cf2f8cd) CSV/JSON outputs across 6 complexes
   (1M17/AQ4 smoke, 2CPP/CAM, 3G5H/YTT [M. tuberculosis CYP121A1, P9WPP7, 1.40 A], BcIFS_Boltz21,
   MtCYP93C20_Boltz21, GeCYP93C2_Boltz21) for:
   - Precision: direct Bio.PDB heavy-atom distance verification (<=0.005 A rounding).
   - Recall: independent Bio.PDB polar (N/O <=3.5 A) contact recall check against PandaMap CSVs.
   - Cofactor coverage (HEM omitted in 5/5 P450s; not_applicable for non-heme 1M17).
   - Detector artifacts: 5.5 A distance-only pi_pi_stacking, neutral backbone LYS.N pi_cation,
     non-donor GLU.C / carboxylate ASP.OD1 donor_pi, and aliphatic ASN.CB amide_pi.
2. Maps all 5 P450 contacts into exact 19-column proposals/ACT-contact-schema.tsv format with full
   canonical flavanone atom mapping (O1/O4/O5/O7/O4'/C2/C3/C4/C1'/A-ring/B-ring/C-ring) and
   policy-compliant interaction_type (distance-only no-H H-bonds, water bridges, and artifacts -> candidate).
3. Renders 100% pure-vector (no raster imshow) editable sans-serif Okabe-Ito 3-panel SVG
   (ACT/act_f06_comparative_functional_groups.svg). Supports --svg-only for offline regeneration from committed TSVs.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("SVG")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
from Bio.PDB import MMCIFParser

PANDAMAP_COMMIT = "43bbdb27fa9a9548308015bad455e83f4cf2f8cd"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for c in iter(lambda: f.read(65536), b""):
            h.update(c)
    return h.hexdigest()


def find_ligand_residue(model, lig_resname: str, lig_chain: str, lig_resnum: str):
    """Strict chain + resnum + resname ligand lookup (no silent first-match fallback)."""
    ch = model[lig_chain]
    target_num = int(lig_resnum)
    for r in ch.get_residues():
        if r.get_resname().strip() == lig_resname and r.id[1] == target_num:
            return r
    raise RuntimeError(f"Ligand {lig_resname}:{lig_chain}:{lig_resnum} not found")


def map_boltz_naringenin_atoms(cif_path: Path, lig_resname: str, lig_chain: str, lig_resnum: str) -> dict[str, str]:
    """Map all 20 heavy atoms of (2S)-naringenin (C15O5) to canonical ACT scaffold names via bicyclic graph topology."""
    parser = MMCIFParser(QUIET=True)
    model = next(parser.get_structure("s", str(cif_path)).get_models())
    lig = find_ligand_residue(model, lig_resname, lig_chain, lig_resnum)
    atoms = {a.get_name(): a.get_coord().astype(float) for a in lig.get_atoms() if a.element != "H"}
    elem = {a.get_name(): a.element for a in lig.get_atoms() if a.element != "H"}
    n_c = sum(1 for v in elem.values() if v == "C")
    n_o = sum(1 for v in elem.values() if v == "O")
    assert n_c == 15 and n_o == 5, f"Expected C15O5 naringenin stoichiometry, got C{n_c}O{n_o}"

    names = list(atoms.keys())
    adj = {n: [] for n in names}
    for i, a in enumerate(names):
        for b in names[i + 1 :]:
            if np.linalg.norm(atoms[a] - atoms[b]) < 1.65:
                adj[a].append(b)
                adj[b].append(a)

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
    assert len(c_only_6) == 2 and len(o_ring_6) == 1
    c_ring = o_ring_6[0]
    a_ring = next(rg for rg in c_only_6 if len(rg & c_ring) == 2)
    b_ring = next(rg for rg in c_only_6 if len(rg & c_ring) == 0)

    mp = {}
    # C-ring: O1, C2 (bonded to O1 and B-ring C1'), C3 (bonded to C2 and C4), C4 (bonded to O4), C4a, C8a
    o1 = next(x for x in c_ring if elem[x] == "O")
    mp[o1] = "O1[C-ring]"
    c4 = next(c for c in c_ring if elem[c] == "C" and any(elem[nb] == "O" and nb not in c_ring for nb in adj[c]))
    o4 = next(nb for nb in adj[c4] if elem[nb] == "O" and nb not in c_ring)
    mp[c4] = "C4[C-ring]"
    mp[o4] = "O4[C4=O]"
    c4a = next(c for c in (a_ring & c_ring) if c4 in adj[c])
    c8a = next(c for c in (a_ring & c_ring) if c != c4a)
    mp[c4a] = "C4a[A-ring]"
    mp[c8a] = "C8a[A-ring]"
    c2 = next(c for c in c_ring if c != o1 and c not in a_ring and o1 in adj[c])
    c3 = next(c for c in c_ring if c not in (o1, c2, c4, c4a, c8a))
    mp[c2] = "C2[C-ring]"
    mp[c3] = "C3[C-ring]"

    # B-ring: C1' (bonded to C2), C4' (bonded to O4'), C2'/C6' (ortho to C1'), C3'/C5' (meta to C1')
    c1p = next(c for c in b_ring if c2 in adj[c])
    c4p = next(c for c in b_ring if any(elem[nb] == "O" for nb in adj[c]))
    o4p = next(nb for nb in adj[c4p] if elem[nb] == "O")
    mp[c1p] = "C1'[B-ring]"
    mp[c4p] = "C4'[B-ring]"
    mp[o4p] = "O4'[4'-OH]"
    ortho_b = sorted(c for c in b_ring if c1p in adj[c])
    meta_b = sorted(c for c in b_ring if c4p in adj[c])
    for lbl, c in zip(("C2'", "C6'"), ortho_b):
        mp[c] = f"{lbl}[B-ring]"
    for lbl, c in zip(("C3'", "C5'"), meta_b):
        mp[c] = f"{lbl}[B-ring]"

    # A-ring: C5 (bonded to C4a & O5), C6, C7 (bonded to O7), C8 (bonded to C8a)
    c5 = next(c for c in a_ring if c not in (c4a, c8a) and c4a in adj[c])
    c8 = next(c for c in a_ring if c not in (c4a, c8a) and c8a in adj[c])
    c6 = next(c for c in a_ring if c not in (c4a, c8a, c5, c8) and c5 in adj[c])
    c7 = next(c for c in a_ring if c not in (c4a, c8a, c5, c8, c6))
    o5 = next(nb for nb in adj[c5] if elem[nb] == "O")
    o7 = next(nb for nb in adj[c7] if elem[nb] == "O")
    mp[c5] = "C5[A-ring]"
    mp[c6] = "C6[A-ring]"
    mp[c7] = "C7[A-ring]"
    mp[c8] = "C8[A-ring]"
    mp[o5] = "O5[5-OH]"
    mp[o7] = "O7[7-OH]"
    assert len(mp) == 20
    return mp


def direct_atom_pair_info(cif_path: Path, prot_chain: str, resnum: int, prot_atom: str,
                          lig_resname: str, lig_chain: str, lig_resnum: str, lig_atom: str):
    parser = MMCIFParser(QUIET=True)
    model = next(parser.get_structure("s", str(cif_path)).get_models())
    res = model[prot_chain][(" ", int(resnum), " ")]
    lig = find_ligand_residue(model, lig_resname, lig_chain, lig_resnum)
    if prot_atom not in res or lig_atom not in lig:
        return None, None
    d = float(np.linalg.norm(res[prot_atom].get_coord().astype(float) - lig[lig_atom].get_coord().astype(float)))
    bf = round(float(res[prot_atom].get_bfactor()), 2)
    return d, bf


def biopdb_polar_recall(cif_path: Path, prot_chain: str, lig_resname: str, lig_chain: str, lig_resnum: str,
                        pm_rows: list[dict], atom_map: dict[str, str], cutoff: float = 3.5):
    """Independent Bio.PDB polar heavy-atom (N/O <= cutoff) recall check vs PandaMap direct CSV rows."""
    parser = MMCIFParser(QUIET=True)
    model = next(parser.get_structure("s", str(cif_path)).get_models())
    prot = model[prot_chain]
    lig = find_ligand_residue(model, lig_resname, lig_chain, lig_resnum)
    lig_pol = [(a.get_name(), a.get_coord().astype(float)) for a in lig.get_atoms() if a.element in ("N", "O")]
    # Set of (resnum, prot_atom, lig_atom) present in PandaMap direct rows
    pm_direct_pairs = {
        (int(r["protein_resnum"]), r["protein_atom"], r["ligand_atom"])
        for r in pm_rows if r["interaction_type"] != "water_bridges"
    }
    pm_res_lig = {
        (int(r["protein_resnum"]), r["ligand_atom"])
        for r in pm_rows if r["interaction_type"] != "water_bridges"
    }
    expected = []
    missed = []
    for res in prot.get_residues():
        if res.id[0] != " ":
            continue
        for pa in res.get_atoms():
            if pa.element not in ("N", "O"):
                continue
            pc = pa.get_coord().astype(float)
            for la_name, lc in lig_pol:
                d = float(np.linalg.norm(pc - lc))
                if d <= cutoff:
                    expected.append((res.id[1], res.get_resname().strip(), pa.get_name(), la_name, d))
                    if (res.id[1], pa.get_name(), la_name) not in pm_direct_pairs:
                        la_lbl = atom_map.get(la_name, la_name)
                        missed.append(f"{res.get_resname().strip()}{res.id[1]}.{pa.get_name()}-{la_lbl}({d:.2f}A)")
    return len(expected), len(expected) - len(missed), missed


def measure_fe_sg(cif_path: Path, prot_chain: str = "A") -> float | None:
    parser = MMCIFParser(QUIET=True)
    model = next(parser.get_structure("s", str(cif_path)).get_models())
    prot = model[prot_chain]
    cys = [r for r in prot.get_residues() if r.id[0] == " " and r.get_resname().strip() == "CYS" and "SG" in r]
    best = 1e9
    for ch in model.get_chains():
        for r in ch.get_residues():
            if r.get_resname().strip() in ("HEM", "HEC") and "FE" in r:
                fe = r["FE"].get_coord().astype(float)
                best = min(best, min(float(np.linalg.norm(fe - c["SG"].get_coord().astype(float))) for c in cys))
    return round(best, 3) if best < 10.0 else None


def classify_schema_type_and_artifact(r: dict, d_eff: float, lig_id: str) -> tuple[str, str, str]:
    """Return (schema_interaction_type, artifact_tag_or_empty, policy_note)."""
    raw = r["interaction_type"]
    resn = r["protein_residue"]
    rnum = r["protein_resnum"]
    pat = r["protein_atom"]
    if raw == "water_bridges":
        return "candidate", "", "water-mediated bridge (CSV reports single water-leg distance; direct prot-lig not verified as direct Hbond)"
    if raw == "hydrogen_bonds":
        # Per ACT-active-site-architecture.md line 83: without H coordinates -> distance-only candidate!
        return "candidate", "", "distance-only H-bond candidate (no H coordinates; PandaMap 100-deg vs ACT 120-deg policy)"
    if raw == "pi_cation" and resn == "LYS" and pat == "N":
        return "candidate", f"backbone_N_pi_cation:{resn}{rnum}.N", "ARTIFACT: neutral backbone amide LYS.N misclassified as pi_cation"
    if raw == "donor_pi" and (pat == "C" or (resn in ("ASP", "GLU") and pat in ("OD1", "OD2", "OE1", "OE2"))):
        return "candidate", f"non_donor_pi:{resn}{rnum}.{pat}", f"ARTIFACT: non-donor {resn}.{pat} misclassified as donor_pi"
    if raw == "amide_pi" and pat == "CB":
        return "candidate", f"aliphatic_amide_pi:{resn}{rnum}.{pat}", f"ARTIFACT: aliphatic {resn}.CB misclassified as amide_pi"
    if raw == "pi_pi_stacking" and lig_id == "LIG1":
        return "aromatic", f"pi_pi_atom_cutoff:{resn}{rnum}(min_atom={d_eff:.2f}A)", "DISAGREEMENT: PandaMap 5.5A atom-distance cutoff labels tilted/offset wall as pi_pi_stacking (cf. PR #22 ring-plane audit)"
    if raw == "pi_pi_stacking":
        return "aromatic", "", "PandaMap 5.5A atom-distance pi_pi_stacking label"
    if raw == "pi_cation":
        return "cation_pi", "", "PandaMap pi_cation label (verify axial vs equatorial geometry)"
    if raw == "alkyl_pi":
        note = "PandaMap alkyl_pi (<=5.5A)" + ("; exceeds ACT 4.0A nonpolar screen" if d_eff > 4.0 else "")
        return ("candidate" if d_eff > 4.0 else "nonpolar"), "", note
    if raw == "hydrophobic":
        return "nonpolar", "", "PandaMap hydrophobic contact"
    return "candidate", "", f"PandaMap {raw}"


def build_qc_and_schema(pm_out_dir: Path, cifs: dict[str, Path], out_dir: Path):
    specs = [
        ("1M17_AQ4_smoke", "1M17_AQ4_smoke", "1M17", "AQ4", "A", "999", "none", "P00533", "E1", "2.60 A EGFR crystal smoke test (RCSB 1M17)"),
        ("2CPP_CAM_control", "2CPP_CAM_control", "2CPP", "CAM", "A", "422", "ferric", "P00183", "E1", "1.63 A P450cam crystal control (RCSB 2CPP)"),
        ("3G5H_YTT_control", "3G5H_control", "3G5H", "YTT", "A", "397", "ferric", "P9WPP7", "E1", "1.40 A M. tuberculosis CYP121A1 crystal control (RCSB 3G5H; ACT-BENCH)"),
        ("BcIFS_Boltz21_2SNAR", "BcIFS_Boltz21_2SNAR", "BcIFS_Boltz21", "LIG1", "L", "1", "other", "WYV92565.1", "M2", "Boltz-2.1 n=1 exploratory"),
        ("MtCYP93C20_Boltz21_2SNAR", "MtCYP93C20_Boltz21_2SNAR", "MtCYP93C20_Boltz21", "LIG1", "L", "1", "other", "A0A072UMR6", "M2", "Boltz-2.1 n=1 exploratory"),
        ("GeCYP93C2_Boltz21_2SNAR", "GeCYP93C2_Boltz21_2SNAR", "GeCYP93C2_Boltz21", "LIG1", "L", "1", "other", "Q9SXS3", "M2", "Boltz-2.1 n=1 exploratory"),
    ]

    qc_rows = []
    schema_rows = []
    for cname, folder, model_id, lig_id, lch, lres, cof_state, acc, tier, base_conf in specs:
        cdir = pm_out_dir / folder
        csv_p = cdir / "contacts.csv"
        json_p = cdir / "contacts.json"
        cif_p = cifs[cname]
        pm_rows = list(csv.DictReader(csv_p.open(encoding="utf-8")))
        pm_json = json.loads(json_p.read_text(encoding="utf-8"))
        pm_ver = pm_json.get("pandamap_version", "unknown")
        fe_sg = measure_fe_sg(cif_p, "A") if cof_state != "none" else None
        atom_map = map_boltz_naringenin_atoms(cif_p, lig_id, lch, lres) if lig_id == "LIG1" else {}
        n_pol_exp, n_pol_rec, missed_pol = biopdb_polar_recall(cif_p, "A", lig_id, lch, lres, pm_rows, atom_map, cutoff=3.5)

        max_err = 0.0
        n_checked = 0
        n_water = 0
        hem_present = any(r["protein_residue"] in ("HEM", "HEC") for r in pm_rows)
        flag_notes = []
        if cof_state != "none" and not hem_present:
            flag_notes.append("HEM_omitted_by_detector")
        if fe_sg is not None and fe_sg > 2.8:
            flag_notes.append(f"model_Fe_Sg_elongated({fe_sg}A)")
        if missed_pol:
            flag_notes.append(f"missed_polar_<=3.5A:{','.join(missed_pol)}")

        for r in pm_rows:
            d_pm = float(r["distance_A"])
            is_wb = r["interaction_type"] == "water_bridges"
            d_dir, bf_or_plddt = direct_atom_pair_info(cif_p, r["protein_chain"], int(r["protein_resnum"]), r["protein_atom"], lig_id, lch, lres, r["ligand_atom"])
            if is_wb:
                n_water += 1
            elif d_dir is not None:
                n_checked += 1
                max_err = max(max_err, abs(d_pm - d_dir))
            d_eff = d_pm if is_wb else (d_dir if d_dir is not None else d_pm)
            stype, art_flag, pol_note = classify_schema_type_and_artifact(r, d_eff, lig_id)
            if art_flag:
                flag_notes.append(art_flag)

            if cof_state != "none":
                lig_mapped = atom_map.get(r["ligand_atom"], r["ligand_atom"])
                gdef = (
                    f"PandaMap_{pm_ver}_water_bridges_water_leg_unverified_by_direct_pair"
                    if is_wb
                    else f"PandaMap_{pm_ver}_{r['interaction_type']}_direct_heavy_atom_verified"
                )
                bf_lbl = f"B={bf_or_plddt}" if tier == "E1" else f"pLDDT={bf_or_plddt}"
                conf_str = f"{base_conf}; Fe-Sg={fe_sg}A; {bf_lbl}"
                det_note = (
                    f"PandaMap raw_type={r['interaction_type']}; direct_BioPDB={d_dir:.3f}A; {pol_note}"
                    if d_dir is not None
                    else f"PandaMap raw_type={r['interaction_type']}; {pol_note}"
                )
                schema_rows.append({
                    "model_id": model_id,
                    "pose_id": f"{model_id}_{lig_id}_{lch}{lres}",
                    "cofactor_state": cof_state,
                    "protein_accession": acc,
                    "chain": r["protein_chain"],
                    "model_residue_id": r["protein_resnum"],
                    "anchor_position": r["protein_resnum"] if model_id == "BcIFS_Boltz21" else "null",
                    "protein_residue": r["protein_residue"],
                    "protein_atom": r["protein_atom"],
                    "ligand_id": "(2S)-naringenin_CID439246" if lig_id == "LIG1" else f"{lig_id}_{model_id}",
                    "ligand_atom": lig_mapped,
                    "interaction_type": stype,
                    "distance_A": d_pm if is_wb else (round(d_dir, 3) if d_dir is not None else d_pm),
                    "angle_deg": "null",
                    "geometry_definition": gdef,
                    "evidence_tag": tier,
                    "confidence": conf_str,
                    "method_version": f"PandaMap@{PANDAMAP_COMMIT[:12]} (v{pm_ver})",
                    "notes": det_note,
                })

        if n_water > 0:
            flag_notes.append(f"water_bridges_leg_dist_only(n={n_water})")
        # Fail-closed qualification guard: require >=1 verified direct contact and <=0.01 A max direct error
        if n_checked == 0 or max_err > 0.01:
            qstat = "fail"
        elif flag_notes:
            qstat = "pass_with_caveats"
        else:
            qstat = "pass"

        qc_rows.append({
            "case": cname,
            "evidence_tier": tier,
            "protein_accession": acc,
            "cif_sha256": sha256_file(cif_p),
            "pandamap_version": pm_ver,
            "pandamap_commit": PANDAMAP_COMMIT[:12],
            "ligand_selector": f"{lig_id}:{lch}:{lres}",
            "fe_sg_A": fe_sg if fe_sg is not None else "not_applicable",
            "n_contacts_csv": len(pm_rows),
            "n_direct_checked": n_checked,
            "n_water_bridges": n_water,
            "max_abs_direct_dist_diff_A": round(max_err, 4),
            "biopdb_polar_3.5A_total": n_pol_exp,
            "pandamap_polar_3.5A_recalled": n_pol_rec,
            "hem_cofactor_in_detector": "not_applicable" if cof_state == "none" else int(hem_present),
            "detector_flags": "; ".join(flag_notes) if flag_notes else "none",
            "qualification_status": qstat,
        })

    for fn, rows in [
        ("act_f03_pandamap_qualification_qc.tsv", qc_rows),
        ("act_f03_pandamap_contacts_schema.tsv", schema_rows),
    ]:
        with (out_dir / fn).open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    return qc_rows, schema_rows


def build_comparative_svg(repo_root: Path, schema_rows: list[dict], out_svg: Path):
    """Render 100% pure-vector (no raster imshow) editable sans-serif Okabe-Ito 3-panel SVG from committed TSVs."""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "svg.fonttype": "none",
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    oh_rows = list(csv.DictReader((repo_root / "NEXT-E/results/functional_group_hydroxyl_12A_atlas.tsv").open(encoding="utf-8"), delimiter="\t"))
    ar_rows = list(csv.DictReader((repo_root / "NEXT-E/results/functional_group_aromatic_8panel.tsv").open(encoding="utf-8"), delimiter="\t"))

    fig = plt.figure(figsize=(17.5, 6.2), facecolor="white")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.22, 1.28], wspace=0.30, left=0.045, right=0.985, top=0.84, bottom=0.17)

    C_BLUE = "#0072B2"
    C_SKY = "#56B4E9"
    C_ORG = "#E69F00"
    C_VERM = "#D55E00"
    C_TEAL = "#009E73"
    C_PURP = "#CC79A7"

    # --- Panel A: Heme-Frame Hydroxyl Atlas (all <=12 A controls unclipped; Mt vs Ge & 8E83 A vs B separated) ---
    axA = fig.add_subplot(gs[0, 0], facecolor="white")
    axA.axhline(0.0, color="#444444", lw=1.0, ls="--", zorder=1)
    axA.text(15.6, 0.4, "Distal (+z)", fontsize=7.2, color="#444444", ha="right")
    axA.text(15.6, -1.1, "Proximal (-z)", fontsize=7.2, color="#444444", ha="right")

    fg_keys = {
        ("BcIFS_AF3_HEM_m0", "330"), ("BcIFS_AF3_HEM_m0", "456"), ("BcIFS_AF3_HEM_m0", "128"),
        ("8E83_A", "308"), ("8E83_A", "438"), ("8E83_B", "308"), ("8E83_B", "438"),
    }
    bg_r, bg_z = [], []
    for r in oh_rows:
        if r["model"] in ("5YLW_A", "BcIFS_AF3_HEM_m0", "8E83_A", "8E83_B") and r["within_12A_Fe"] == "1":
            if (r["model"], r["resnum"]) not in fg_keys:
                bg_r.append(float(r["in_plane_r_A"]))
                bg_z.append(float(r["heme_z_distal_A"]))
    axA.scatter(bg_r, bg_z, s=22, color="#CFCFCF", edgecolor="none", label="Other <=12 Å OH (5YLW/8E83/Bc)", zorder=2)

    groups = [
        ("Bc T330 (AF3 m0–4, M2)", lambda r: r["model"].startswith("BcIFS_AF3") and r["resnum"] == "330", C_BLUE, "o", (3.0, 6.2)),
        ("Bc S456 (AF3 m0–4, M2)", lambda r: r["model"].startswith("BcIFS_AF3") and r["resnum"] == "456", C_VERM, "s", (6.5, -4.8)),
        ("Bc S128 ctrl (AF3 m0–4, M2)", lambda r: r["model"].startswith("BcIFS_AF3") and r["resnum"] == "128", C_TEAL, "^", (8.2, 5.2)),
        ("Mt S308 (AF3 m0–4, M2)", lambda r: r["model"].startswith("MtCYP93C20_AF3") and r["resnum"] == "308", C_ORG, "D", (3.0, 2.0)),
        ("Ge S310 bimodal (AF3 m0–4, M2)", lambda r: r["model"].startswith("GeCYP93C2_AF3") and r["resnum"] == "310", C_SKY, "v", (4.0, 8.8)),
        ("8E83_A S308 / T438 (E1, 41.2° tilt)", lambda r: r["model"] == "8E83_A" and r["resnum"] in ("308", "438"), C_PURP, "P", None),
        ("8E83_B S308 / T438 (E1, 40.4° tilt)", lambda r: r["model"] == "8E83_B" and r["resnum"] in ("308", "438"), "#222222", "X", None),
    ]
    for lbl, pred, col, mk, txt_xy in groups:
        pts = [(float(r["in_plane_r_A"]), float(r["heme_z_distal_A"]), r["resnum"]) for r in oh_rows if pred(r)]
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        axA.scatter(xs, ys, s=50, color=col, marker=mk, edgecolor="black", lw=0.6, label=lbl, zorder=4)
        if txt_xy is not None:
            axA.annotate(lbl.split(" (")[0], (float(np.mean(xs)), float(np.mean(ys))), xytext=txt_xy,
                         fontsize=7.0, fontweight="bold", color=col,
                         arrowprops=dict(arrowstyle="-", color=col, lw=0.7, shrinkA=1, shrinkB=3))
        else:
            ch_tag = "8E83_A" if "8E83_A" in lbl else "8E83_B"
            for x0, y0, rnum in pts:
                off = (x0 - 2.3, y0 + 2.2) if (ch_tag == "8E83_A" and rnum == "308") else (
                      (x0 - 2.4, y0 - 2.8) if (ch_tag == "8E83_A" and rnum == "438") else (
                      (x0 - 0.5, y0 + 2.6) if (ch_tag == "8E83_B" and rnum == "308") else (x0 - 0.8, y0 - 2.2)))
                axA.annotate(f"{ch_tag[-1]}:{'S308' if rnum=='308' else 'T438'}", (x0, y0), xytext=off,
                             fontsize=6.6, fontweight="bold", color=col,
                             arrowprops=dict(arrowstyle="-", color=col, lw=0.6, shrinkA=1, shrinkB=2))

    axA.set_xlim(2.2, 16.2)
    axA.set_ylim(-11.5, 12.2)
    axA.set_xlabel("In-plane distance from Fe, r (Å)", fontsize=9)
    axA.set_ylabel("Signed height above 24-atom heme plane, z (Å)", fontsize=9)
    axA.set_title("A. Heme-Frame Hydroxyl Atlas (all ≤12 Å unclipped)", fontsize=9.8, fontweight="bold", loc="left")
    axA.legend(fontsize=6.1, loc="lower left", frameon=True, facecolor="white", framealpha=0.92, ncol=1)

    # --- Panel B: Aromatic Ring Geometry with lateral-offset color channel & all 5 PM pi-pi labels ---
    axB = fig.add_subplot(gs[0, 1], facecolor="white")
    axB.axvspan(3.0, 4.5, ymin=0.0, ymax=30.0 / 95.0, color="#E8F5E9", alpha=0.85, zorder=0)
    axB.text(3.75, 4.0, "Parallel\nπ–π zone", fontsize=6.8, color="#2E7D32", ha="center")
    pm_audited_models = {"BcIFS_WT_2SNAR_boltz21", "MtCYP93C20_2SNAR_boltz21", "GeCYP93C2_2SNAR_boltz21"}

    sc_ref = None
    for ring_id, mk in [("A_ring", "o"), ("B_ring", "s")]:
        for audited, ec, lw in [(True, "black", 1.15), (False, "#888888", 0.5)]:
            sub = [r for r in ar_rows if r["ligand_ring"] == ring_id and (r["model"] in pm_audited_models) == audited]
            if not sub:
                continue
            xs = [float(r["centroid_dist_A"]) for r in sub]
            ys = [float(r["acute_interplane_deg"]) for r in sub]
            lat = [float(r["lat_off_lig_frame_A"]) for r in sub]
            sizes = [76 if r["within_5A"] == "1" else (44 if r["within_6A"] == "1" else 22) for r in sub]
            sc = axB.scatter(xs, ys, s=sizes, c=lat, cmap="cividis_r", vmin=0.0, vmax=8.5,
                             marker=mk, edgecolor=ec, lw=lw, alpha=0.92, zorder=4 if audited else 3)
            if sc_ref is None:
                sc_ref = sc

    cbar = fig.colorbar(sc_ref, ax=axB, pad=0.02, fraction=0.045)
    cbar.solids.set_rasterized(False)
    cbar.set_label("Ligand-frame lateral offset (Å)", fontsize=7.8)
    cbar.ax.tick_params(labelsize=7.2)

    annot_targets = [
        ("BcIFS_WT_2SNAR_boltz21", "B_ring", "129", "Bc F129 (B) [PM:π–π]", (3.15, 62.0)),
        ("BcIFS_WT_2SNAR_boltz21", "A_ring", "129", "Bc F129 (A)", (5.65, 11.0)),
        ("BcIFS_WT_2SNAR_boltz21", "A_ring", "120", "Bc F120 (A) [PM:π–π]", (6.2, 84.5)),
        ("BcIFS_WT_2SNAR_boltz21", "B_ring", "117", "Bc F117 (B) [PM:π–π]", (6.3, 62.5)),
        ("MtCYP93C20_2SNAR_boltz21", "A_ring", "212", "Mt Y212 (A) [PM:π–π, lat 5.5Å]", (3.15, 36.0)),
        ("GeCYP93C2_2SNAR_boltz21", "A_ring", "209", "Ge F209 (A) [PM:π–π]", (3.15, 81.5)),
    ]
    for mod, rng, rnum, lbl, xy_t in annot_targets:
        m = next((r for r in ar_rows if r["model"] == mod and r["ligand_ring"] == rng and r["resnum"] == rnum), None)
        if m:
            axB.annotate(lbl, (float(m["centroid_dist_A"]), float(m["acute_interplane_deg"])),
                         xytext=xy_t, fontsize=6.5, fontweight="bold", color="#1A1A1A",
                         arrowprops=dict(arrowstyle="-", color="#444444", lw=0.7))

    leg_b = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#666666", markeredgecolor="black", markersize=7, label="A-ring (bold edge = 3 PM-audited WT)"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#666666", markeredgecolor="#888888", markersize=7, label="B-ring (grey edge = 5 other Boltz M2)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#AAAAAA", markersize=8.5, label="Size: large ≤5 Å, med ≤6 Å, small ≤7 Å"),
    ]
    axB.legend(handles=leg_b, fontsize=6.1, loc="lower right", frameon=True, facecolor="white", framealpha=0.92)
    axB.set_xlim(3.0, 9.2)
    axB.set_ylim(0, 96)
    axB.set_xlabel("Ring centroid separation (Å)", fontsize=9)
    axB.set_ylabel("Acute inter-plane angle (°)", fontsize=9)
    axB.set_title("B. Aromatic Geometry (8 Boltz-2.1 M2, n=1; color=offset)", fontsize=9.8, fontweight="bold", loc="left")

    # --- Panel C: Pure-Vector Functional-Group Fingerprint Matrix (ring carbons strictly separated from OH oxygens + C-ring) ---
    axC = fig.add_subplot(gs[0, 2], facecolor="white")
    enzymes = ["BcIFS_Boltz21", "MtCYP93C20_Boltz21", "GeCYP93C2_Boltz21"]
    enz_labels = ["BcIFS\n(CYP736D, n=1)", "MtCYP93C20\n(CYP93C, n=1)", "GeCYP93C2\n(CYP93C, n=1)"]
    groups_y = [
        ("A-ring (C)", lambda a: a.startswith("C") and "[A-ring]" in a),
        ("B-ring (C)", lambda a: a.startswith("C") and "[B-ring]" in a),
        ("C-ring (C/O1)", lambda a: "[C-ring]" in a),
        ("C4=O (O4)", lambda a: a.startswith("O4[")),
        ("5-OH (O5)", lambda a: a.startswith("O5[")),
        ("7-OH (O7)", lambda a: a.startswith("O7[")),
        ("4'-OH (O4')", lambda a: a.startswith("O4'[")),
        ("HEM cofactor", lambda a: False),
    ]
    # Okabe-Ito-derived light pastel vector fills (high text contrast, pure SVG <rect>, no raster!)
    FILLS = {
        0: "#F2F2F2",  # no PM hit
        1: "#CFE8F7",  # Okabe-Ito sky-blue tint: nonpolar / aromatic wall
        2: "#FCE5B6",  # Okabe-Ito orange tint: polar H-bond candidate
        3: "#C7ECE0",  # Okabe-Ito bluish-green tint: mixed polar + nonpolar/arom
        4: "#F7D3C5",  # Okabe-Ito vermillion tint: omitted by PandaMap
    }

    n_rows, n_cols = len(groups_y), len(enzymes)
    for ri, (gname, gpred) in enumerate(groups_y):
        y_pos = n_rows - 1 - ri
        for ci, enz in enumerate(enzymes):
            erows = [r for r in schema_rows if r["model_id"] == enz]
            if gname == "HEM cofactor":
                code, txt = 4, "Omitted by PM\n(use cofactor QC)"
            else:
                hits = [r for r in erows if gpred(r["ligand_atom"]) and "ARTIFACT:" not in r["notes"]]
                if not hits:
                    code, txt = 0, "none in PM\n(see recall QC)"
                else:
                    has_hb = any("hydrogen_bonds" in r["notes"] for r in hits)
                    has_np = any("hydrogen_bonds" not in r["notes"] for r in hits)
                    code = 3 if (has_hb and has_np) else (2 if has_hb else 1)
                    hits.sort(key=lambda r: float(r["distance_A"]))
                    seen_res = []
                    for h in hits:
                        tag = f"{h['protein_residue'][0]}{h['protein_residue'][1:].lower()}{h['model_residue_id']}.{h['protein_atom']}"
                        base_r = f"{h['protein_residue']}{h['model_residue_id']}"
                        if base_r not in [s[0] for s in seen_res]:
                            seen_res.append((base_r, f"{tag} ({float(h['distance_A']):.2f}Å)"))
                        if len(seen_res) == 2:
                            break
                    txt = "\n".join(s[1] for s in seen_res)
            rect = mpatches.Rectangle((ci, y_pos), 1.0, 1.0, facecolor=FILLS[code], edgecolor="white", lw=1.8)
            axC.add_patch(rect)
            axC.text(ci + 0.5, y_pos + 0.5, txt, ha="center", va="center", fontsize=6.4, color="#1A1A1A")

    axC.set_xlim(0, n_cols)
    axC.set_ylim(0, n_rows)
    axC.set_xticks([i + 0.5 for i in range(n_cols)])
    axC.set_xticklabels(enz_labels, fontsize=8.0)
    axC.set_yticks([n_rows - 1 - i + 0.5 for i in range(n_rows)])
    axC.set_yticklabels([g[0] for g in groups_y], fontsize=8.0)
    axC.tick_params(length=0)
    for sp in axC.spines.values():
        sp.set_visible(False)
    axC.set_title("C. Functional-Group Fingerprint (M2 Boltz-2.1, PM clean)", fontsize=9.8, fontweight="bold", loc="left")

    leg_c = [
        mpatches.Patch(facecolor=FILLS[1], edgecolor="#999999", label="Nonpolar/Arom"),
        mpatches.Patch(facecolor=FILLS[2], edgecolor="#999999", label="H-bond cand."),
        mpatches.Patch(facecolor=FILLS[3], edgecolor="#999999", label="Mixed"),
        mpatches.Patch(facecolor=FILLS[0], edgecolor="#999999", label="No PM hit"),
        mpatches.Patch(facecolor=FILLS[4], edgecolor="#999999", label="HEM omitted"),
    ]
    axC.legend(handles=leg_c, loc="upper center", bbox_to_anchor=(0.5, -0.10), ncol=3, fontsize=6.4, frameon=True, facecolor="white")

    fig.suptitle(
        "ACT-F03/F06 Comparative Functional-Group & PandaMap Qualification Plate  |  "
        "M2 Boltz-2.1 models carry Fe–Sγ = 3.032–3.046 Å elongation (exploratory only)",
        fontsize=10.8, fontweight="bold", y=0.96,
    )
    fig.savefig(out_svg, format="svg", facecolor="white")
    plt.close(fig)


def main():
    default_root = Path(__file__).resolve().parents[1]
    ap = argparse.ArgumentParser(description="PR #23 (ACT-F03/F06) PandaMap QC, ACT-contact-schema mapping, and pure-vector SVG.")
    ap.add_argument("--repo-root", type=Path, default=default_root)
    ap.add_argument("--svg-only", action="store_true", help="Regenerate SVG offline from committed NEXT-E and ACT TSVs")
    ap.add_argument("--pandamap-out-dir", type=Path, default=None)
    ap.add_argument("--cif-1m17", type=Path, default=None)
    ap.add_argument("--cif-2cpp", type=Path, default=None)
    ap.add_argument("--cif-3g5h", type=Path, default=None)
    ap.add_argument("--cif-bcifs", type=Path, default=None)
    ap.add_argument("--cif-mt", type=Path, default=None)
    ap.add_argument("--cif-ge", type=Path, default=None)
    ap.add_argument("--out-dir", type=Path, default=None)
    args = ap.parse_args()
    out_dir = args.out_dir or (args.repo_root / "ACT")
    out_dir.mkdir(parents=True, exist_ok=True)
    svg_p = out_dir / "act_f06_comparative_functional_groups.svg"

    if args.svg_only:
        schema_rows = list(csv.DictReader((out_dir / "act_f03_pandamap_contacts_schema.tsv").open(encoding="utf-8"), delimiter="\t"))
        build_comparative_svg(args.repo_root, schema_rows, svg_p)
        print(f"[DONE --svg-only] Regenerated pure-vector SVG ({svg_p.stat().st_size} bytes)")
        return

    cifs = {
        "1M17_AQ4_smoke": args.cif_1m17,
        "2CPP_CAM_control": args.cif_2cpp,
        "3G5H_YTT_control": args.cif_3g5h,
        "BcIFS_Boltz21_2SNAR": args.cif_bcifs,
        "MtCYP93C20_Boltz21_2SNAR": args.cif_mt,
        "GeCYP93C2_Boltz21_2SNAR": args.cif_ge,
    }
    qc_rows, schema_rows = build_qc_and_schema(args.pandamap_out_dir, cifs, out_dir)
    build_comparative_svg(args.repo_root, schema_rows, svg_p)
    has_raster = "<image " in svg_p.read_text(encoding="utf-8")
    print(f"[DONE] Wrote QC ({len(qc_rows)} rows), ACT-contact-schema ({len(schema_rows)} rows), SVG ({svg_p.stat().st_size} bytes, has_raster={has_raster})")
    for r in qc_rows:
        print(f"  {r['case']} ({r['protein_accession']}): n={r['n_contacts_csv']} direct={r['n_direct_checked']} wb={r['n_water_bridges']} max_err={r['max_abs_direct_dist_diff_A']}A polar_recall={r['pandamap_polar_3.5A_recalled']}/{r['biopdb_polar_3.5A_total']} status={r['qualification_status']} flags={r['detector_flags']}")


if __name__ == "__main__":
    main()
