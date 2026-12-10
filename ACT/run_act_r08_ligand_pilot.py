# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "rdkit",
# ]
# ///
"""PR #21 (ACT-R08 Part B+C) bounded ligand-only stereochemistry, 3-seed conformer audit, and 6-substrate curation.

Executes strictly on ligand-only chemistry and committed MECH/substrate_assays.tsv (Part A docking and
Part D pose contact analysis remain proposed/gated by ACT-BENCH-R01-05 and PHASE-V/docking-run.md):
1. Extends ACT/naringenin_atom_map.tsv to stereochemically verified (2S)-naringenin, (2R)-naringenin
   (mirror control), and (2S)-liquiritigenin, recording exact canonical SMILES, RDKit version, H5,
   and marking prochiral H3_proR/H3_proS as per_conformer_3D_CIP (never static 2D graph indices).
2. Runs matched RDKit ETKDGv3 + MMFF94s conformer ensembles across 3 fixed seeds (42, 43, 44;
   numThreads=1 for cross-host determinism; 100 embeddings/substrate/seed), polar-H-inclusive
   symmetry-aware all-atom RMSD deduplication (0.25 A), per-basin relative energies & embedding
   counts, explicit axial-vs-equatorial energy gap (DeltaE_ax_eq), and explicit 5-OH rotation
   penalty (DeltaE_5OH_nonchelated vs chelated global minimum).
3. Curates the 6-substrate orthogonal perturbation table reusing MECH/substrate_assays.tsv AK-S01-08
   with full fidelity (preserving assay_context, value_type, source_location, ID-keyed detection,
   RS vs 2S/2R, ND vs zero, and exact InChIKey assertions on all 7 PubChem CIDs).
"""

import argparse
import csv
import math
from pathlib import Path

import rdkit
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign, rdMolDescriptors, rdMolTransforms

LIGANDS = [
    {
        "ligand_id": "2S_naringenin",
        "name": "(2S)-naringenin",
        "pubchem_cid": 439246,
        "expected_cip": "S",
        "has_5OH": True,
        "smiles": "O=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21",
        "expected_inchikey": "FTVWIRXFELQLPI-ZDUSSCGKSA-N",
        "charge": 0,
        "tautomer_state": "neutral_keto_flavanone_apolar_ref",
    },
    {
        "ligand_id": "2R_naringenin",
        "name": "(2R)-naringenin",
        "pubchem_cid": 667495,
        "expected_cip": "R",
        "has_5OH": True,
        "smiles": "O=C1C[C@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21",
        "expected_inchikey": "FTVWIRXFELQLPI-CYBMUJFWSA-N",
        "charge": 0,
        "tautomer_state": "neutral_keto_flavanone_apolar_ref",
    },
    {
        "ligand_id": "2S_liquiritigenin",
        "name": "(2S)-liquiritigenin",
        "pubchem_cid": 114829,
        "expected_cip": "S",
        "has_5OH": False,
        "smiles": "O=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)ccc21",
        "expected_inchikey": "FURUXTVZLHCCNA-AWEZNQCLSA-N",
        "charge": 0,
        "tautomer_state": "neutral_keto_flavanone_apolar_ref",
    },
]

# Orthogonal 6-substrate perturbation panel for Part C (all 6 canonical 2S InChIKeys verified vs PubChem HTTP 200)
ORTHOGONAL_6 = [
    ("AK-S01;AK-S02;AK-S03", "naringenin", 439246, "O=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21", "FTVWIRXFELQLPI-ZDUSSCGKSA-N", "reference_parent (5,7,4'-trihydroxyflavanone)", "5-OH=yes;7-OH=yes;3'-OH=no;4'-OH=yes"),
    ("AK-S04", "liquiritigenin", 114829, "O=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)ccc21", "FURUXTVZLHCCNA-AWEZNQCLSA-N", "remove_5-OH (7,4'-dihydroxyflavanone)", "5-OH=no;7-OH=yes;3'-OH=no;4'-OH=yes"),
    ("AK-S05", "hesperetin", 72281, "COc1ccc([C@@H]2CC(=O)c3c(O)cc(O)cc3O2)cc1O", "AIONOLUJZLIMTK-AWEZNQCLSA-N", "add_3'-OH_and_4'-O-methylation", "5-OH=yes;7-OH=yes;3'-OH=yes;4'-OMe=yes"),
    ("AK-S06", "pinocembrin", 68071, "O=C1C[C@@H](c2ccccc2)Oc2cc(O)cc(O)c21", "URFCJEUYXNAHFI-ZDUSSCGKSA-N", "remove_4'-OH (5,7-dihydroxyflavanone)", "5-OH=yes;7-OH=yes;3'-OH=no;4'-OH=no"),
    ("AK-S07", "eriodictyol", 440735, "O=C1C[C@@H](c2ccc(O)c(O)c2)Oc2cc(O)cc(O)c21", "SBHXYTNGIZCORC-ZDUSSCGKSA-N", "add_3'-OH (5,7,3',4'-tetrahydroxyflavanone)", "5-OH=yes;7-OH=yes;3'-OH=yes;4'-OH=yes"),
    ("AK-S08", "sakuranetin", 73571, "COc1cc(O)c2c(c1)O[C@H](c1ccc(O)cc1)CC2=O", "DJOJDHGQRNZXQQ-AWEZNQCLSA-N", "7-O-methylation (5,4'-dihydroxy-7-methoxyflavanone)", "5-OH=yes;7-OMe=yes;3'-OH=no;4'-OH=yes"),
]


def identify_scaffold_indices(mol_noH: Chem.Mol, mol_h: Chem.Mol, has_5oh: bool) -> dict[str, int | None]:
    """Identify heavy-atom & non-prochiral H indices (preserved by Chem.AddHs). Prochiral C3 H's are never statically indexed."""
    pat = Chem.MolFromSmarts("[O;r6]1-[C;X4;r6](-[c]2[c][c][c]([OH])[c][c]2)-[C;X4;r6;H2]-[C;r6](=[O])-[c;r6]2[c][c][c]([OH])[c][c]12")
    match = mol_noH.GetSubstructMatch(pat)
    if not match:
        raise RuntimeError("Flavanone core SMARTS did not match")
    o1, c2, c1p, c2p, _, _, o4p, _, _, c3, c4, o4, c4a, c5, _, _, o7, _, c8a = match
    o5, h5 = None, None
    for nb in mol_h.GetAtomWithIdx(c5).GetNeighbors():
        if nb.GetAtomicNum() == 8:
            o5 = nb.GetIdx()
            for hnb in nb.GetNeighbors():
                if hnb.GetAtomicNum() == 1:
                    h5 = hnb.GetIdx()
    if has_5oh and (o5 is None or h5 is None):
        raise RuntimeError("Expected 5-OH on C5 not found")
    if not has_5oh and o5 is not None:
        raise RuntimeError("Unexpected 5-OH found on liquiritigenin")
    h2 = next(nb.GetIdx() for nb in mol_h.GetAtomWithIdx(c2).GetNeighbors() if nb.GetAtomicNum() == 1)
    return {
        "O1": o1, "C2": c2, "H2": h2, "C3": c3, "C4": c4, "O4": o4,
        "C4a": c4a, "C5": c5, "O5": o5, "H5": h5, "O7": o7,
        "C1_prime": c1p, "C2_prime": c2p, "O4_prime": o4p,
    }


def circular_mean_deg(angles_deg: list[float]) -> float:
    s = sum(math.sin(math.radians(a)) for a in angles_deg)
    c = sum(math.cos(math.radians(a)) for a in angles_deg)
    return math.degrees(math.atan2(s, c))


def measure_5oh_rotation_penalty(mol_h: Chem.Mol, best_cid: int, idx_map: dict) -> tuple[float, float]:
    """Rotate 5-OH away from O4 (C4a-C5-O5-H5 = 180 deg) on global min conformer and minimize with MMFF94s."""
    m = Chem.Mol(mol_h)
    # Keep only best_cid
    conf = Chem.Conformer(m.GetConformer(best_cid))
    m.RemoveAllConformers()
    cid = m.AddConformer(conf, assignId=True)
    props = AllChem.MMFFGetMoleculeProperties(m, mmffVariant="MMFF94s")
    e_chel = AllChem.MMFFGetMoleculeForceField(m, props, confId=cid).CalcEnergy()
    # Flip H5 180 deg away from O4 (trans to C4a) and re-minimize
    rdMolTransforms.SetDihedralDeg(m.GetConformer(cid), idx_map["C4a"], idx_map["C5"], idx_map["O5"], idx_map["H5"], 180.0)
    ff = AllChem.MMFFGetMoleculeForceField(m, props, confId=cid)
    rc = ff.Minimize(maxIts=500)
    assert rc == 0
    e_nonchel = ff.CalcEnergy()
    d_oo_nonchel = rdMolTransforms.GetBondLength(m.GetConformer(cid), idx_map["O5"], idx_map["O4"])
    d_ho_nonchel = rdMolTransforms.GetBondLength(m.GetConformer(cid), idx_map["H5"], idx_map["O4"])
    assert d_ho_nonchel > 3.0, f"5-OH snapped back into chelation (H5..O4={d_ho_nonchel:.2f} A)"
    return round(e_nonchel - e_chel, 3), round(d_oo_nonchel, 3)


def run_conformer_ensemble(spec: dict, seeds: tuple[int, ...] = (42, 43, 44), n_embed: int = 100, rmsd_dedup: float = 0.25):
    mol = Chem.MolFromSmiles(spec["smiles"])
    assert mol is not None
    canon_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    # Re-parse canonical SMILES so atom indices strictly correspond to the recorded canonical SMILES!
    mol = Chem.MolFromSmiles(canon_smi)
    ik = Chem.MolToInchiKey(mol)
    assert ik == spec["expected_inchikey"], f"InChIKey mismatch for {spec['ligand_id']}: {ik} vs {spec['expected_inchikey']}"
    Chem.AssignStereochemistry(mol, force=True, cleanIt=True)
    chiral = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    assert len(chiral) == 1 and chiral[0][1] == spec["expected_cip"], f"CIP mismatch for {spec['ligand_id']}: {chiral}"

    mol_h = Chem.AddHs(mol)
    idx_map = identify_scaffold_indices(mol, mol_h, spec["has_5OH"])

    seed_rows = []
    basin_rows = []
    delta_5oh_rot = "not_applicable"
    for sd in seeds:
        m = Chem.Mol(mol_h)
        params = AllChem.ETKDGv3()
        params.randomSeed = sd
        params.numThreads = 1  # strict cross-host determinism
        cids = list(AllChem.EmbedMultipleConfs(m, numConfs=n_embed, params=params))
        props = AllChem.MMFFGetMoleculeProperties(m, mmffVariant="MMFF94s")
        assert props is not None, f"MMFF94s unavailable for {spec['ligand_id']}"

        opt_results = []
        n_mmff_fail = 0
        n_cip_fail = 0
        for cid in cids:
            ff = AllChem.MMFFGetMoleculeForceField(m, props, confId=cid)
            rc = ff.Minimize(maxIts=500)
            if rc != 0:
                n_mmff_fail += 1
                continue
            Chem.AssignStereochemistryFrom3D(m, confId=cid)
            c2_atom = m.GetAtomWithIdx(idx_map["C2"])
            if not c2_atom.HasProp("_CIPCode") or c2_atom.GetProp("_CIPCode") != spec["expected_cip"]:
                n_cip_fail += 1
                continue
            opt_results.append((ff.CalcEnergy(), cid))
        assert opt_results, f"Zero converged conformers for {spec['ligand_id']} seed {sd}"
        opt_results.sort(key=lambda x: x[0])
        e_min = opt_results[0][0]
        if sd == seeds[0] and spec["has_5OH"]:
            d5, _ = measure_5oh_rotation_penalty(m, opt_results[0][1], idx_map)
            delta_5oh_rot = d5

        # Polar-H-inclusive symmetry-aware all-atom RMSD deduplication (retains OH rotamers!)
        # Track embedding counts per deduplicated basin!
        kept = []  # list of [energy, cid, count]
        for e, cid in opt_results:
            matched_idx = None
            for ki, (_, kcid, _) in enumerate(kept):
                r = rdMolAlign.GetBestRMS(m, m, prbId=cid, refId=kcid)
                if r < rmsd_dedup:
                    matched_idx = ki
                    break
            if matched_idx is None:
                kept.append([e, cid, 1])
            else:
                kept[matched_idx][2] += 1

        within3 = [(e - e_min, cid, cnt) for e, cid, cnt in kept if (e - e_min) <= 3.0]
        assert within3
        eq_basins, ax_basins = [], []
        hbond_basins = 0
        emb_eq, emb_ax, emb_hb = 0, 0, 0
        o5_o4_eq, h5_o4_eq, ang_eq = [], [], []
        for rank, (rel_e, cid, cnt) in enumerate(within3, 1):
            conf = m.GetConformer(cid)
            pk = rdMolTransforms.GetDihedralDeg(conf, idx_map["O1"], idx_map["C2"], idx_map["C3"], idx_map["C4"])
            bt = rdMolTransforms.GetDihedralDeg(conf, idx_map["C4"], idx_map["C3"], idx_map["C2"], idx_map["C1_prime"])
            brot = rdMolTransforms.GetDihedralDeg(conf, idx_map["C3"], idx_map["C2"], idx_map["C1_prime"], idx_map["C2_prime"])
            state = "equatorial" if abs(bt) >= 140.0 else "axial"
            if state == "equatorial":
                eq_basins.append((rel_e, pk, bt, cnt))
                emb_eq += cnt
            else:
                ax_basins.append((rel_e, pk, bt, cnt))
                emb_ax += cnt
            if spec["has_5OH"]:
                d_oo = rdMolTransforms.GetBondLength(conf, idx_map["O5"], idx_map["O4"])
                d_ho = rdMolTransforms.GetBondLength(conf, idx_map["H5"], idx_map["O4"])
                ang = rdMolTransforms.GetAngleDeg(conf, idx_map["O5"], idx_map["H5"], idx_map["O4"])
                hb = int(d_oo <= 3.0 and d_ho <= 2.2 and ang >= 120.0)
                hbond_basins += hb
                emb_hb += cnt * hb
                if state == "equatorial":
                    o5_o4_eq.append(d_oo)
                    h5_o4_eq.append(d_ho)
                    ang_eq.append(ang)
            else:
                d_oo, d_ho, ang, hb = "not_applicable", "not_applicable", "not_applicable", "not_applicable"
            basin_rows.append({
                "ligand_id": spec["ligand_id"],
                "seed": sd,
                "basin_rank": rank,
                "rel_energy_kcal_mol": round(rel_e, 3),
                "embedding_count": cnt,
                "B_ring_state": state,
                "O1_C2_C3_C4_deg": round(pk, 1),
                "C4_C3_C2_C1p_deg": round(bt, 1),
                "B_ring_rot_C3_C2_C1p_C2p_deg": round(brot, 1),
                "o5_o4_dist_A": round(d_oo, 3) if spec["has_5OH"] else "not_applicable",
                "h5_o4_dist_A": round(d_ho, 3) if spec["has_5OH"] else "not_applicable",
                "o5_h5_o4_angle_deg": round(ang, 1) if spec["has_5OH"] else "not_applicable",
                "intramol_5OH_hbond": hb,
                "evidence_tier": "M2",
            })

        min_eq_e = min(x[0] for x in eq_basins)
        min_ax_e = min(x[0] for x in ax_basins) if ax_basins else float("nan")
        delta_ax_eq = round(min_ax_e - min_eq_e, 3) if ax_basins else "no_axial_within_3kcal"
        tot_emb_3 = emb_eq + emb_ax
        seed_rows.append({
            "ligand_id": spec["ligand_id"],
            "name": spec["name"],
            "pubchem_cid": spec["pubchem_cid"],
            "inchi_key": ik,
            "cip_C2": spec["expected_cip"],
            "microstate": spec["tautomer_state"],
            "formal_charge": spec["charge"],
            "rdkit_version": rdkit.__version__,
            "seed": sd,
            "n_embedded": len(cids),
            "n_mmff_failed": n_mmff_fail,
            "n_cip_failed": n_cip_fail,
            "n_unique_allatom_0.25A": len(kept),
            "n_unique_within_3kcal": len(within3),
            "n_eq_basins_3kcal": len(eq_basins),
            "n_ax_basins_3kcal": len(ax_basins),
            "eq_embedding_frac_within_3kcal": round(emb_eq / tot_emb_3, 3),
            "deltaE_ax_minus_eq_kcal_mol": delta_ax_eq,
            "eq_circ_mean_pucker_deg": round(circular_mean_deg([x[1] for x in eq_basins]), 1),
            "eq_circ_mean_B_tors_deg": round(circular_mean_deg([x[2] for x in eq_basins]), 1),
            "ax_circ_mean_pucker_deg": round(circular_mean_deg([x[1] for x in ax_basins]), 1) if ax_basins else "NA",
            "ax_circ_mean_B_tors_deg": round(circular_mean_deg([x[2] for x in ax_basins]), 1) if ax_basins else "NA",
            "deltaE_5OH_nonchelated_kcal_mol": delta_5oh_rot,
            "intramol_5OH_hbond_basin_frac_3kcal": round(hbond_basins / len(within3), 3) if spec["has_5OH"] else "not_applicable",
            "intramol_5OH_hbond_emb_frac_3kcal": round(emb_hb / tot_emb_3, 3) if spec["has_5OH"] else "not_applicable",
            "eq_o5_o4_mean_A": round(sum(o5_o4_eq) / len(o5_o4_eq), 3) if spec["has_5OH"] else "not_applicable",
            "eq_h5_o4_mean_A": round(sum(h5_o4_eq) / len(h5_o4_eq), 3) if spec["has_5OH"] else "not_applicable",
            "eq_o5_h5_o4_mean_deg": round(sum(ang_eq) / len(ang_eq), 1) if spec["has_5OH"] else "not_applicable",
            "evidence_tier": "M2",
        })

    return idx_map, seed_rows, basin_rows, canon_smi, rdMolDescriptors.CalcMolFormula(mol)


def main():
    default_root = Path(__file__).resolve().parents[1]
    ap = argparse.ArgumentParser(description="PR #21 (ACT-R08 Part B+C) ligand-only conformer audit & 6-substrate curation.")
    ap.add_argument("--repo-root", type=Path, default=default_root)
    ap.add_argument("--out-dir", type=Path, default=None)
    args = ap.parse_args()
    out_dir = args.out_dir or (args.repo_root / "ACT")
    out_dir.mkdir(parents=True, exist_ok=True)

    conformer_rows = []
    all_basin_rows = []
    maps_by_lig = {}
    for spec in LIGANDS:
        imap, srows, brows, canon_smi, formula = run_conformer_ensemble(spec, seeds=(42, 43, 44), n_embed=100, rmsd_dedup=0.25)
        maps_by_lig[spec["ligand_id"]] = (imap, canon_smi, formula)
        conformer_rows.extend(srows)
        all_basin_rows.extend(brows)
        print(
            f"[{spec['ligand_id']}] formula={formula} smi={canon_smi} | "
            f"basins_3kcal={[r['n_unique_within_3kcal'] for r in srows]} | "
            f"eq_emb_frac={[r['eq_embedding_frac_within_3kcal'] for r in srows]} | "
            f"dE_ax_eq={[r['deltaE_ax_minus_eq_kcal_mol'] for r in srows]} | "
            f"dE_5OH_rot={srows[0]['deltaE_5OH_nonchelated_kcal_mol']}"
        )

    # Shared scaffold atom map extending ACT/naringenin_atom_map.tsv (with exact canonical SMILES + H5 + dynamic prochiral C3 H!)
    nar_base = list(csv.DictReader((args.repo_root / "ACT/naringenin_atom_map.tsv").open(encoding="utf-8"), delimiter="\t"))
    atom_map_rows = []
    smi_2sn = maps_by_lig["2S_naringenin"][1]
    smi_2rn = maps_by_lig["2R_naringenin"][1]
    smi_2sl = maps_by_lig["2S_liquiritigenin"][1]
    for row in nar_base:
        lbl = row["atom_label"]
        ring_grp = "C-ring (C2 stereocenter: 2S or 2R)" if lbl == "C2" else row["ring_or_group"]
        cat_rel = (
            "B-ring migration origin; C2 stereochemistry sets distal orientation (2S substrate vs 2R mirror control)"
            if lbl == "C2"
            else row["catalytic_relevance"]
        )
        if lbl in ("H3_proR", "H3_proS"):
            idx_2sn = idx_2rn = idx_2sl = "per_conformer_3D_CIP"
            ccd_note = f"{row['ccd_nar_atom_name']} (verify in 3D per pose; 2S->2R mirror swaps cis/trans vs H2)"
        else:
            idx_2sn = maps_by_lig["2S_naringenin"][0].get(lbl)
            idx_2rn = maps_by_lig["2R_naringenin"][0].get(lbl)
            v_l = maps_by_lig["2S_liquiritigenin"][0].get(lbl)
            idx_2sl = v_l if v_l is not None else "not_applicable"
            ccd_note = row["ccd_nar_atom_name"]
        atom_map_rows.append({
            "shared_atom_id": lbl,
            "ccd_nar_atom_name": ccd_note,
            "ring_or_group": ring_grp,
            "chemical_role": row["chemical_role"],
            "2S_naringenin_rdkit_idx": idx_2sn,
            "2R_naringenin_rdkit_idx": idx_2rn,
            "2S_liquiritigenin_rdkit_idx": idx_2sl,
            "present_in_2S_liquiritigenin": row["present_in_liquiritigenin"],
            "catalytic_relevance": cat_rel,
            "rdkit_version": rdkit.__version__,
            "canonical_smiles_anchor": f"2S_NAR={smi_2sn} | 2R_NAR={smi_2rn} | 2S_LIQ={smi_2sl}",
        })
        if lbl == "O5":
            atom_map_rows.append({
                "shared_atom_id": "H5",
                "ccd_nar_atom_name": "HO5 (polar H on O5)",
                "ring_or_group": "A-ring 5-hydroxyl proton",
                "chemical_role": "intramolecular H-bond donor to O4",
                "2S_naringenin_rdkit_idx": maps_by_lig["2S_naringenin"][0]["H5"],
                "2R_naringenin_rdkit_idx": maps_by_lig["2R_naringenin"][0]["H5"],
                "2S_liquiritigenin_rdkit_idx": "not_applicable",
                "present_in_2S_liquiritigenin": "no",
                "catalytic_relevance": "forms 5-OH...O=C4 intramolecular chelate in naringenin; absent in liquiritigenin",
                "rdkit_version": rdkit.__version__,
                "canonical_smiles_anchor": f"2S_NAR={smi_2sn} | 2R_NAR={smi_2rn} | 2S_LIQ={smi_2sl}",
            })

    # Part C 6-substrate orthogonal perturbation table (full MECH/substrate_assays.tsv fidelity)
    mech_rows = list(csv.DictReader((args.repo_root / "MECH/substrate_assays.tsv").open(encoding="utf-8"), delimiter="\t"))
    mech_by_sub = {}
    for mr in mech_rows:
        mech_by_sub.setdefault(mr["substrate"].lower(), []).append(mr)

    sub_rows = []
    for ak_ids, sub, cid, smi, exp_ik, pert, groups in ORTHOGONAL_6:
        m = Chem.MolFromSmiles(smi)
        assert m is not None, f"Invalid SMILES for {sub}"
        ik = Chem.MolToInchiKey(m)
        assert ik == exp_ik, f"InChIKey mismatch for {sub}: {ik} vs {exp_ik}"
        can_smi = Chem.MolToSmiles(m, isomericSmiles=True, canonical=True)
        formula = rdMolDescriptors.CalcMolFormula(m)
        Chem.AssignStereochemistry(m, force=True, cleanIt=True)
        cip = Chem.FindMolChiralCenters(m, includeUnassigned=True)[0][1]
        if cip != "S":
            raise RuntimeError(f"SMILES for {sub} encoded CIP={cip}, expected 2S")
        m_entries = mech_by_sub.get(sub, [])
        ig_stereo = "; ".join(f"{r['id']}:{r['stereochemistry']}" for r in m_entries)
        ig_ctx = "; ".join(f"{r['id']}:{r['assay_context']}" for r in m_entries)
        ig_rel = "; ".join(
            f"{r['id']}:{r['relative_total_specific_activity_pct']}% ({r['value_type']})"
            if r["relative_total_specific_activity_pct"]
            else f"{r['id']}:{r['value_type'] or ('pure_2S_kinetics_Table3_not_pct_relative' if r['id'] == 'AK-S02' else 'chiral_depletion_not_quantified')}"
            for r in m_entries
        )
        ig_out = "; ".join(f"{r['id']}:{r['observed_outcome']}" for r in m_entries)
        ig_iso = "; ".join(f"{r['id']}:{r['isoflavonoid_detection']}" for r in m_entries)
        ig_loc = "; ".join(f"{r['id']}:{r['source_location']}" for r in m_entries)
        ig_cav = "; ".join(f"{r['id']}:{r['caveat']}" for r in m_entries)
        if sub == "naringenin":
            cyp93c_lit = "IFS aryl migration (2S-naringenin -> 2-OH-isoflavanone/genistein; Sawada 2002 DOI 10.1046/j.1365-313X.2002.01378.x; Wang 2022 DOI 10.1038/s42003-022-04222-x) [E2]"
            rice_lit = "OsCYP93G1 (Q0JFI2): FNSII -> apigenin (Lam et al. 2014 DOI 10.1104/pp.114.239723); OsCYP93G2 (Q5VRI5): F2H -> 2-OH-naringenin (Du et al. 2010 DOI 10.1104/pp.110.157800) [E2]"
        elif sub == "liquiritigenin":
            cyp93c_lit = "IFS aryl migration (2S-liquiritigenin -> 2-OH-isoflavanone/daidzein; Sawada 2002 & Sawada/Ayabe 2005 PMID 15809082; S310T/L371V/K375T switches to flavone) [E2]"
            rice_lit = "unknown (not yet curated from primary OsCYP93G1/G2 literature; verify before quoting)"
        else:
            cyp93c_lit = "unknown (not yet curated from primary CYP93C specificity literature)"
            rice_lit = "unknown (not yet curated from primary OsCYP93G1/G2 literature)"
        sub_rows.append({
            "mech_assay_ids": ak_ids,
            "substrate": sub,
            "pubchem_cid_2S": cid,
            "canonical_2S_smiles": can_smi,
            "inchi_key_2S": ik,
            "formula": formula,
            "perturbation_vs_naringenin": pert,
            "substituent_profile": groups,
            "igcyp736d1_assay_stereochem": ig_stereo,
            "igcyp736d1_assay_context": ig_ctx,
            "igcyp736d1_rel_activity_pct_vs_AK_S01": ig_rel,
            "igcyp736d1_observed_outcome": ig_out,
            "igcyp736d1_isoflavonoid_detection": ig_iso,
            "igcyp736d1_source_location": ig_loc,
            "igcyp736d1_source_caveat": ig_cav,
            "igcyp736d1_source_doi": "10.1093/pcp/pcag151 (Akashi et al. 2026; AB538229 sequence unreleased; do not transfer phenotype to BcIFS)",
            "igcyp736d1_evidence_tier": "E2",
            "cyp93c_legume_ifs_status": cyp93c_lit,
            "oscyp93g1_g2_rice_status": rice_lit,
            "tacyp71f53_note": "Distinct substrate/product (artocarpanone A -> 2'-O-demethyl-triticein, Polturak et al. 2023 DOI 10.1038/s41589-023-01407-5; not conventional IFS; flavanone panel untested here)",
            "status": "partial" if sub in ("naringenin", "liquiritigenin") else "proposed",
        })

    for fn, rows in [
        ("act_r08_shared_scaffold_atom_map.tsv", atom_map_rows),
        ("act_r08_ligand_conformer_summary.tsv", conformer_rows),
        ("act_r08_ligand_conformers_per_basin.tsv", all_basin_rows),
        ("act_r08_six_substrate_assay_curation.tsv", sub_rows),
    ]:
        with (out_dir / fn).open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    print(f"[DONE] Wrote 4 ACT-R08 TSV tables to {out_dir}")


if __name__ == "__main__":
    main()
