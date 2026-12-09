# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biopython",
#     "gemmi",
#     "mini3di",
#     "numpy",
#     "rdkit",
# ]
# ///
"""Analyze Boltz-2.1 RICE-R03 (OsCYP93G1/G2 + HEM + (2S)-NAR) & STR-R03-FU04 (BcIFS + HEM-only) against matched IFS panel."""

import argparse
import csv
import json
from pathlib import Path

import gemmi
import mini3di
import numpy as np
from Bio.PDB import MMCIFParser
from rdkit import Chem

SMILES_2S = "C1[C@H](OC2=CC(=CC(=C2C1=O)O)O)C3=CC=C(C=C3)O"
NAR_SMARTS = Chem.MolFromSmarts(
    "[CH1:2]1([CH2:3][C:4](=[O:14])[c:45]2[c:5]([OH:15])[cH:6][c:7]([OH:17])[cH:8][c:85]2[O:1]1)"
    "[c:11]3[cH:12][cH:13][c:140]([OH:141])[cH:150][cH:160]3"
)


def vec(atom):
    return np.array([atom.pos.x, atom.pos.y, atom.pos.z], dtype=float)


def heme_qc(st, prot_chain="A"):
    model = st[0]
    hem_res = None
    best_cys_d = 999.0
    best_cys, best_sg = None, None
    # Pair HEM closest to Chain A Cys SG
    cys_list = [(r, vec(r.find_atom("SG", "\0"))) for r in model[prot_chain] if r.name == "CYS" and r.find_atom("SG", "\0")]
    for ch in model:
        for res in ch:
            if res.name in ("HEM", "HEC"):
                fe_a = res.find_atom("FE", "\0")
                if not fe_a:
                    continue
                fe_v = vec(fe_a)
                for cr, sg_v in cys_list:
                    d = float(np.linalg.norm(sg_v - fe_v))
                    if d < best_cys_d:
                        best_cys_d, hem_res, best_cys, best_sg = d, res, cr, sg_v
    if hem_res is None:
        raise RuntimeError("HEM residue paired to Chain A Cys not found")
    fe = vec(hem_res.find_atom("FE", "\0"))
    ns = np.array([vec(hem_res.find_atom(nm, "\0")) for nm in ("NA", "NB", "NC", "ND")])
    nc = ns.mean(axis=0)
    _, _, vt = np.linalg.svd(ns - nc)
    norm = vt[-1] / np.linalg.norm(vt[-1])
    if np.dot(norm, best_sg - nc) > 0:
        norm = -norm
    # Protein-HEM clashes (< 2.0 A, excluding axial Cys SG and Fe)
    hem_atoms = [a for a in hem_res if a.element.name != "H" and a.name != "FE"]
    prot_hem_clashes = 0
    for res in model[prot_chain].get_polymer():
        for pa in res:
            if pa.element.name == "H":
                continue
            if res.seqid.num == best_cys.seqid.num and pa.name == "SG":
                continue
            pp = vec(pa)
            for ha in hem_atoms:
                if float(np.linalg.norm(pp - vec(ha))) < 2.0:
                    prot_hem_clashes += 1
    return {
        "hem_res": hem_res,
        "fe_pos": fe,
        "n_center": nc,
        "normal_distal": norm,
        "axial_cys": f"{best_cys.name}{best_cys.seqid.num}",
        "axial_cys_num": best_cys.seqid.num,
        "fe_sg_A": round(best_cys_d, 3),
        "fe_oop_A": round(float(np.dot(fe - nc, norm)), 3),
        "hem_plddt": round(float(np.mean([a.b_iso for a in hem_res])), 2),
        "prot_hem_clashes_lt2A": prot_hem_clashes,
    }


def align_heme(mob_st, mob_hem, ref_st, ref_hem):
    """Global-core superposition + signed (non-abs) distal normal tilt & STR-R02 16-res core tilt."""
    sup = gemmi.calculate_superposition(
        ref_st[0]["A"].get_polymer(),
        mob_st[0]["A"].get_polymer(),
        gemmi.PolymerType.PeptideL,
        gemmi.SupSelect.CaP,
        trim_cycles=3,
        trim_cutoff=2.0,
    )
    R = np.array(sup.transform.mat.tolist(), dtype=float)
    t = np.array([sup.transform.vec.x, sup.transform.vec.y, sup.transform.vec.z], dtype=float)
    mob_n = R @ mob_hem["normal_distal"]
    mob_n /= np.linalg.norm(mob_n)
    # Signed distal normal angle (0-180 deg; no abs() folding!)
    tilt_global = float(np.degrees(np.arccos(np.clip(np.dot(mob_n, ref_hem["normal_distal"]), -1.0, 1.0))))
    fe_shift = float(np.linalg.norm((R @ mob_hem["fe_pos"] + t) - ref_hem["fe_pos"]))

    m_map = {r.seqid.num: r for r in mob_st[0]["A"].get_polymer()}
    r_map = {r.seqid.num: r for r in ref_st[0]["A"].get_polymer()}
    sq = []
    for d in range(-8, 3):
        mr, rr = m_map.get(mob_hem["axial_cys_num"] + d), r_map.get(ref_hem["axial_cys_num"] + d)
        if mr and rr:
            mca, rca = mr.find_atom("CA", "\0"), rr.find_atom("CA", "\0")
            if mca and rca:
                sq.append(float(np.sum(((R @ vec(mca) + t) - vec(rca)) ** 2)))
    return {
        "heme_tilt_deg": round(tilt_global, 2),
        "fe_shift_A": round(fe_shift, 3),
        "prox_loop_rmsd_A": round(float(np.sqrt(np.mean(sq))), 3) if sq else None,
        "core_ca_rmsd": round(sup.rmsd, 3),
    }


def find_ligand_residue(st):
    """Locate the non-polymer, non-HEM/HEC organic ligand residue dynamically."""
    for ch in st[0]:
        for res in ch:
            if res.name not in ("HEM", "HEC", "HOH") and not res.is_water():
                if ch.name != "A":
                    return res
    raise RuntimeError("No organic ligand residue found outside Chain A")


def build_mol_from_cif(cif_path: Path, smi: str):
    st = gemmi.read_structure(str(cif_path))
    lig_res = find_ligand_residue(st)
    atoms = [a for a in lig_res if a.element.name != "H"]
    rw = Chem.RWMol()
    coords = []
    for a in atoms:
        rw.AddAtom(Chem.Atom(a.element.name))
        coords.append(vec(a))
    coords = np.array(coords)
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            if float(np.linalg.norm(coords[i] - coords[j])) <= 1.72:
                rw.AddBond(i, j, Chem.BondType.SINGLE)
    mol = rw.GetMol()
    conf = Chem.Conformer(len(atoms))
    for i, c in enumerate(coords):
        conf.SetAtomPosition(i, (float(c[0]), float(c[1]), float(c[2])))
    mol.AddConformer(conf, assignId=True)
    ref = Chem.MolFromSmiles(smi)
    ref_single = Chem.RWMol(ref)
    for b in ref_single.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    for at in ref_single.GetAtoms():
        at.SetIsAromatic(False)
    ref_single = ref_single.GetMol()
    match = mol.GetSubstructMatch(ref_single)
    if len(match) != ref.GetNumAtoms():
        raise RuntimeError(f"Graph match failed on {cif_path}: {len(match)} vs {ref.GetNumAtoms()}")
    out_mol = Chem.Mol(ref)
    out_conf = Chem.Conformer(ref.GetNumAtoms())
    for ref_i, mob_i in enumerate(match):
        c = coords[mob_i]
        out_conf.SetAtomPosition(ref_i, (float(c[0]), float(c[1]), float(c[2])))
    out_mol.AddConformer(out_conf, assignId=True)
    Chem.AssignStereochemistryFrom3D(out_mol)
    return st, out_mol, lig_res


def analyze_pose(st, mol, lig_res, hem):
    conf = mol.GetConformer()
    chiral = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    cip = chiral[0][1] if chiral else "?"
    match = mol.GetSubstructMatch(NAR_SMARTS)
    amap = {NAR_SMARTS.GetAtomWithIdx(q_idx).GetAtomMapNum(): m_idx for q_idx, m_idx in enumerate(match) if NAR_SMARTS.GetAtomWithIdx(q_idx).GetAtomMapNum()}

    fe = hem["fe_pos"]

    def pos_of(mp):
        p = conf.GetAtomPosition(amap[mp])
        return np.array([p.x, p.y, p.z], dtype=float)

    labels = {
        3: "C3", 2: "C2", 4: "C4", 14: "O4", 1: "O1",
        5: "C5", 15: "O5", 6: "C6", 7: "C7", 17: "O7",
        8: "C8", 45: "C4a", 85: "C8a", 11: "C1p",
        12: "C2p", 13: "C3p", 140: "C4p", 141: "O4p", 150: "C5p", 160: "C6p",
    }
    dists = {lbl: round(float(np.linalg.norm(pos_of(mp) - fe)), 3) for mp, lbl in labels.items() if mp in amap}
    closest_lbl = min(dists, key=dists.get)
    closest_d = dists[closest_lbl]

    lig_pts = [(lbl, pos_of(mp), lbl.startswith("O")) for mp, lbl in labels.items() if mp in amap]
    polar_contacts = []
    prot_lig_clashes = 0
    pocket_4A = []
    for res in st[0]["A"].get_polymer():
        min_d = 999.0
        for pa in res:
            if pa.element.name == "H":
                continue
            pp = vec(pa)
            for lbl, lp, is_o in lig_pts:
                d = float(np.linalg.norm(pp - lp))
                if d < min_d:
                    min_d = d
                if d < 2.0:
                    prot_lig_clashes += 1
                if d <= 3.5 and is_o and pa.element.name in ("N", "O"):
                    polar_contacts.append(f"{res.name}{res.seqid.num}.{pa.name}-{lbl}({d:.2f}A)")
        if min_d <= 4.0:
            pocket_4A.append((round(min_d, 2), f"{res.name}{res.seqid.num}"))
    pocket_4A.sort()

    # Ligand-HEM clashes (< 2.0 A)
    hem_atoms = [a for a in hem["hem_res"] if a.element.name != "H"]
    lig_hem_clashes = sum(
        1 for _, lp, _ in lig_pts for ha in hem_atoms if float(np.linalg.norm(lp - vec(ha))) < 2.0
    )

    return {
        "cip_3D": cip,
        "lig_plddt": round(float(np.mean([a.b_iso for a in lig_res])), 2),
        "closest_atom_to_Fe": closest_lbl,
        "closest_dist_A": closest_d,
        "C2_to_Fe_A": dists["C2"],
        "C3_to_Fe_A": dists["C3"],
        "C2_minus_C3_A": round(dists["C2"] - dists["C3"], 3),
        "C6_to_Fe_A": dists["C6"],
        "C8_to_Fe_A": dists["C8"],
        "C1p_to_Fe_A": dists["C1p"],
        "O4p_to_Fe_A": dists["O4p"],
        "O7_to_Fe_A": dists["O7"],
        "prot_lig_clashes_lt2A": prot_lig_clashes,
        "lig_hem_clashes_lt2A": lig_hem_clashes,
        "polar_contacts_3p5A": sorted(set(polar_contacts)),
        "top_contacts_4A": [f"{r}({d})" for d, r in pocket_4A[:12]],
    }


def encode_3di_cif(cif_path: Path) -> str:
    parser = MMCIFParser(QUIET=True)
    st = parser.get_structure("s", str(cif_path))
    ch = next(st.get_models())["A"]
    enc = mini3di.Encoder()
    return enc.build_sequence(enc.encode_chain(ch))


def bcifs_induced_fit(holo_cif: Path, tern_cif: Path, af3_cif: Path):
    st_h = gemmi.read_structure(str(holo_cif))
    st_t = gemmi.read_structure(str(tern_cif))
    st_a = gemmi.read_structure(str(af3_cif))

    def pair_ca_shifts(st1, st2, key_resnums):
        sup = gemmi.calculate_superposition(
            st1[0]["A"].get_polymer(), st2[0]["A"].get_polymer(),
            gemmi.PolymerType.PeptideL, gemmi.SupSelect.CaP, trim_cycles=3, trim_cutoff=2.0,
        )
        R = np.array(sup.transform.mat.tolist(), dtype=float)
        t = np.array([sup.transform.vec.x, sup.transform.vec.y, sup.transform.vec.z], dtype=float)
        m1 = {r.seqid.num: r for r in st1[0]["A"].get_polymer()}
        m2 = {r.seqid.num: r for r in st2[0]["A"].get_polymer()}
        shifts = {}
        for rn in key_resnums:
            if rn in m1 and rn in m2:
                a1, a2 = m1[rn].find_atom("CA", "\0"), m2[rn].find_atom("CA", "\0")
                if a1 and a2:
                    shifts[rn] = round(float(np.linalg.norm(vec(a1) - (R @ vec(a2) + t))), 3)
        return round(sup.rmsd, 3), shifts

    landmarks = [128, 322, 325, 326, 327, 329, 330, 391, 394, 456, 464, 507]
    rmsd_ht, sh_ht = pair_ca_shifts(st_t, st_h, landmarks)
    rmsd_ha, sh_ha = pair_ca_shifts(st_a, st_h, landmarks)
    rmsd_ta, sh_ta = pair_ca_shifts(st_a, st_t, landmarks)

    tdi_h, tdi_t, tdi_a = encode_3di_cif(holo_cif), encode_3di_cif(tern_cif), encode_3di_cif(af3_cif)
    if not (len(tdi_h) == len(tdi_t) == len(tdi_a)):
        raise RuntimeError("BcIFS 3Di length mismatch across models")
    return {
        "boltz_HEM_only_vs_HEM_2S_NAR": {"core_ca_rmsd_A": rmsd_ht, "full_chain_3Di_identity": round(sum(x == y for x, y in zip(tdi_h, tdi_t)) / len(tdi_h), 4), "landmark_CA_shifts_A": sh_ht},
        "boltz_HEM_only_vs_AF3_HEM": {"core_ca_rmsd_A": rmsd_ha, "full_chain_3Di_identity": round(sum(x == y for x, y in zip(tdi_h, tdi_a)) / len(tdi_h), 4), "landmark_CA_shifts_A": sh_ha},
        "boltz_HEM_2S_NAR_vs_AF3_HEM": {"core_ca_rmsd_A": rmsd_ta, "full_chain_3Di_identity": round(sum(x == y for x, y in zip(tdi_t, tdi_a)) / len(tdi_h), 4), "landmark_CA_shifts_A": sh_ta},
    }


def main():
    default_base = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser(description="Analyze Boltz-2.1 RICE-R03 and STR-R03-FU04 complexes.")
    ap.add_argument("--base-dir", type=Path, default=default_base, help="Path to cyp736d-landscape root directory")
    ap.add_argument("--out-dir", type=Path, default=None, help="Output directory for TSV/JSON summaries")
    args = ap.parse_args()
    base = args.base_dir
    out_dir = args.out_dir or (base / "NEXT-E" / "results")
    out_dir.mkdir(parents=True, exist_ok=True)

    ref5_st = gemmi.read_structure(str(base / "STR-R01" / "structures" / "pdb_00005ylw.cif"))
    ref5_hem = heme_qc(ref5_st)
    ref8_st = gemmi.read_structure(str(base / "STR-R01" / "structures" / "pdb_00008e83.cif"))
    ref8_hem = heme_qc(ref8_st)

    next_b = base / "NEXT-E" / "boltz21_out"
    cof_p = base / "COFOLD" / "boltz21_panel_out"
    cof_wt = base / "COFOLD" / "boltz_api_out"

    ternary_jobs = [
        ("BcIFS_WT", "CYP736D", "IFS", cof_wt / "bcifs_hem_naringenin_boltz_api_model.cif", cof_wt / "inference_metadata.json"),
        ("GeCYP93C2", "CYP93C", "IFS", cof_p / "gecyp93c2_hem_2s_nar" / "gecyp93c2_hem_2s_nar_model.cif", cof_p / "gecyp93c2_hem_2s_nar" / "inference_metadata.json"),
        ("MtCYP93C20", "CYP93C", "IFS", cof_p / "mtcyp93c20_hem_2s_nar" / "mtcyp93c20_hem_2s_nar_model.cif", cof_p / "mtcyp93c20_hem_2s_nar" / "inference_metadata.json"),
        ("OsCYP93G1", "CYP93G", "FNSII_desat", next_b / "oscyp93g1_hem_2s_nar" / "oscyp93g1_hem_2s_nar_model.cif", next_b / "oscyp93g1_hem_2s_nar" / "inference_metadata.json"),
        ("OsCYP93G2", "CYP93G", "F2H_C2_OH", next_b / "oscyp93g2_hem_2s_nar" / "oscyp93g2_hem_2s_nar_model.cif", next_b / "oscyp93g2_hem_2s_nar" / "inference_metadata.json"),
        ("SaCYP736A107", "CYP736A", "B4H_ctrl", cof_p / "sacyp736a107_hem_2s_nar" / "sacyp736a107_hem_2s_nar_model.cif", cof_p / "sacyp736a107_hem_2s_nar" / "inference_metadata.json"),
    ]

    rows = []
    for name, fam, rxn, cif_p, meta_p in ternary_jobs:
        if not cif_p.is_file() or not meta_p.is_file():
            raise FileNotFoundError(f"Missing Boltz-2.1 output for {name}: {cif_p}")
        meta = json.loads(meta_p.read_text(encoding="utf-8"))
        st, mol, lig_res = build_mol_from_cif(cif_p, SMILES_2S)
        hem = heme_qc(st)
        v5 = align_heme(st, hem, ref5_st, ref5_hem)
        v8 = align_heme(st, hem, ref8_st, ref8_hem)
        pose = analyze_pose(st, mol, lig_res, hem)
        rows.append({
            "enzyme": name,
            "family": fam,
            "reaction": rxn,
            "prediction_id": meta.get("prediction_id"),
            "iptm": round(meta["metrics"]["iptm"], 4),
            "ptm": round(meta["metrics"]["ptm"], 4),
            "binding_confidence": round(meta["binding_metrics"]["binding_confidence"], 4),
            "axial_cys": hem["axial_cys"],
            "fe_sg_A": hem["fe_sg_A"],
            "fe_oop_A": hem["fe_oop_A"],
            "fe_shift_5YLW_A": v5["fe_shift_A"],
            "hem_plddt": hem["hem_plddt"],
            "prot_hem_clashes_lt2A": hem["prot_hem_clashes_lt2A"],
            "tilt_5YLW_deg": v5["heme_tilt_deg"],
            "tilt_8E83_deg": v8["heme_tilt_deg"],
            **pose,
        })

    fu04_cif = next_b / "bcifs_hem_only" / "bcifs_hem_only_model.cif"
    fu04_meta_p = next_b / "bcifs_hem_only" / "inference_metadata.json"
    if not fu04_cif.is_file() or not fu04_meta_p.is_file():
        raise FileNotFoundError(f"Missing BcIFS HEM-only output: {fu04_cif}")
    fu04_meta = json.loads(fu04_meta_p.read_text(encoding="utf-8"))
    st_fu04 = gemmi.read_structure(str(fu04_cif))
    hem_fu04 = heme_qc(st_fu04)
    v5_fu04 = align_heme(st_fu04, hem_fu04, ref5_st, ref5_hem)
    v8_fu04 = align_heme(st_fu04, hem_fu04, ref8_st, ref8_hem)
    af3_hits = sorted((base / "COFOLD" / "af3_server_out").glob("*_model_0.cif"))
    if not af3_hits:
        raise FileNotFoundError("Missing AF3 BcIFS model_0.cif")
    ind_fit = bcifs_induced_fit(fu04_cif, cof_wt / "bcifs_hem_naringenin_boltz_api_model.cif", af3_hits[0])

    fu04_summary = {
        "enzyme": "BcIFS_WT_HEM_only",
        "prediction_id": fu04_meta.get("prediction_id"),
        "iptm": round(fu04_meta["metrics"]["iptm"], 4),
        "ptm": round(fu04_meta["metrics"]["ptm"], 4),
        "axial_cys": hem_fu04["axial_cys"],
        "fe_sg_A": hem_fu04["fe_sg_A"],
        "fe_oop_A": hem_fu04["fe_oop_A"],
        "fe_shift_5YLW_A": v5_fu04["fe_shift_A"],
        "hem_plddt": hem_fu04["hem_plddt"],
        "prot_hem_clashes_lt2A": hem_fu04["prot_hem_clashes_lt2A"],
        "tilt_5YLW_deg": v5_fu04["heme_tilt_deg"],
        "loop_5YLW_A": v5_fu04["prox_loop_rmsd_A"],
        "tilt_8E83_deg": v8_fu04["heme_tilt_deg"],
        "induced_fit_comparison": ind_fit,
    }

    tsv_cols = [
        "enzyme", "family", "reaction", "prediction_id", "cip_3D", "iptm", "binding_confidence",
        "lig_plddt", "fe_sg_A", "fe_oop_A", "fe_shift_5YLW_A", "tilt_5YLW_deg",
        "closest_atom_to_Fe", "closest_dist_A", "C2_to_Fe_A", "C3_to_Fe_A", "C2_minus_C3_A",
        "C6_to_Fe_A", "O4p_to_Fe_A", "O7_to_Fe_A", "prot_lig_clashes_lt2A", "lig_hem_clashes_lt2A",
        "prot_hem_clashes_lt2A", "polar_contacts_3p5A", "top_contacts_4A",
    ]
    with (out_dir / "boltz21_rice_vs_ifs_ternary.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(tsv_cols)
        for r in rows:
            w.writerow(["; ".join(r[c]) if isinstance(r[c], list) else r[c] for c in tsv_cols])

    (out_dir / "boltz21_rice_fu04_summary.json").write_text(
        json.dumps({"ternary_panel": rows, "bcifs_hem_only_fu04": fu04_summary}, indent=2) + "\n",
        encoding="utf-8",
    )

    print("=== MATCHED BOLTZ-2.1 TERNARY PANEL (+HEM +(2S)-NARINGENIN, n=1 each, M2) ===")
    print(f"{'Enzyme':<14} {'Rxn':<11} {'CIP':>3} {'ipTM':>5} {'lig_pLDDT':>9} {'Fe-Sg':>6} {'FeOOP':>6} {'FeSh5Y':>6} {'Closest':>7} {'C2-Fe':>5} {'C3-Fe':>5} {'C2-C3':>6} {'Clash(PL/LH/PH)':>15}")
    for r in rows:
        clsh = f"{r['prot_lig_clashes_lt2A']}/{r['lig_hem_clashes_lt2A']}/{r['prot_hem_clashes_lt2A']}"
        print(
            f"{r['enzyme']:<14} {r['reaction']:<11} {r['cip_3D']:>3} {r['iptm']:5.3f} {r['lig_plddt']:9.1f} "
            f"{r['fe_sg_A']:6.3f} {r['fe_oop_A']:+6.3f} {r['fe_shift_5YLW_A']:6.3f} {r['closest_atom_to_Fe']:>7} "
            f"{r['C2_to_Fe_A']:5.2f} {r['C3_to_Fe_A']:5.2f} {r['C2_minus_C3_A']:+6.2f} {clsh:>15}"
        )
    print(f"\nBcIFS_HEM_only: fe_sg={fu04_summary['fe_sg_A']}A, fe_oop={fu04_summary['fe_oop_A']:+.3f}A, fe_shift_5YLW={fu04_summary['fe_shift_5YLW_A']}A, prot_hem_clashes={fu04_summary['prot_hem_clashes_lt2A']}")


if __name__ == "__main__":
    main()
