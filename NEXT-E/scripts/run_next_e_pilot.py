# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biopython",
#     "mini3di",
#     "numpy",
#     "pyfamsa",
#     "scipy",
# ]
# ///
"""NEXT-E Blind SRS/3Di Falsification Pilot & NEXT-D (RICE-R03) OsCYP93G1/G2 vs IFS Comparison.

Implements (post-EGM hardened):
- Full-chain Foldseek 3Di encoding (mini3di) BEFORE region masking, exported to results/full_chain_3di.fasta
- Tetrahedral virtual Cbeta (1.52 A from N, CA, C) for Glycine AND separate Calpha-Fe metrics (zero Gly CA/CB artifact)
- Reference-anchored SRS1-6, EXXR-relative SRS5, I-helix, Proximal Cys-loop, and Distal-10A pocket
  derived blindly from PDB 5YLW (CYP76AH1) heme coordinates paired to Chain A Cys SG
- Parallel sequence MSA (pyfamsa) + 3D Kabsch superposition + 3D nearest-CA agreement audit
- Family-level vs subfamily-level taxonomy + strictly source-matched (AFDB_apo-only) OLS residual null
- Proximal_Cys pairwise AA & 3Di similarity included alongside Global, SRS1-6, and Distal_10A
- Persists all summary, F6H I-helix alignment, and CYP71AZ5 QC diagnostics to results/
"""

import argparse
import csv
import json
import math
import re
from collections import defaultdict
from pathlib import Path

import mini3di
import numpy as np
import pyfamsa
from Bio.Data.IUPACData import protein_letters_3to1
from Bio.PDB import MMCIFParser
from scipy.stats import fisher_exact, pearsonr

# Standard amino acid van der Waals side-chain volumes (Zamyatnin / Richards, A^3)
AA_VOL = {
    "G": 60.1, "A": 88.6, "S": 89.0, "C": 108.5, "D": 111.1, "P": 112.7,
    "N": 114.1, "T": 116.1, "E": 138.4, "V": 140.0, "Q": 143.8, "H": 153.2,
    "M": 162.9, "I": 166.7, "L": 166.7, "K": 168.6, "R": 173.4, "F": 189.9,
    "Y": 193.6, "W": 227.8,
}
AA_3TO1 = {k.upper(): v for k, v in protein_letters_3to1.items()}
AA_3TO1["MSE"] = "M"


def family_root(subfam: str) -> str:
    m = re.match(r"^(CYP\d+)", subfam)
    return m.group(1) if m else subfam


def virtual_cbeta(n_xyz: np.ndarray, ca_xyz: np.ndarray, c_xyz: np.ndarray) -> np.ndarray:
    """Construct standard tetrahedral virtual Cbeta (~1.52 A) from backbone (N, CA, C) for Glycine."""
    b = ca_xyz - n_xyz
    c = c_xyz - ca_xyz
    a = np.cross(b, c)
    # Standard idealized geometry coefficients (Rosetta/AlphaFold convention)
    return -0.58273431 * a + 0.56802827 * b - 0.54067466 * c + ca_xyz


def find_cif(pattern_dir: Path, glob_pat: str) -> Path:
    hits = sorted(pattern_dir.glob(glob_pat))
    if not hits:
        raise FileNotFoundError(f"No CIF found for {pattern_dir / glob_pat}")
    return hits[0]


def load_panel_specs(base_dir: Path, afdb_dir: Path):
    """Return list of structure specs (id, subfamily, group, reaction, source_type, cif_path)."""
    af3_root = base_dir / "COFOLD" / "af3_panel_out"
    specs = [
        ("5YLW_CYP76AH1_xtal", "CYP76A", "ref", "ferruginol_synthase", "PDB_xtal", base_dir / "STR-R01" / "structures" / "pdb_00005ylw.cif"),
        ("8E83_MtCYP93C20_xtal", "CYP93C", "IFS", "IFS", "PDB_xtal", base_dir / "STR-R01" / "structures" / "pdb_00008e83.cif"),
        ("BcIFS_AF3", "CYP736D", "IFS", "IFS", "AF3_holo", find_cif(base_dir / "COFOLD" / "af3_server_out", "*_model_0.cif")),
        ("GeCYP93C2_AF3", "CYP93C", "IFS", "IFS", "AF3_holo", find_cif(af3_root / "fold_gecyp93c2_q9sxs3_hem", "*_model_0.cif")),
        ("MtCYP93C20_AF3", "CYP93C", "IFS", "IFS", "AF3_holo", find_cif(af3_root / "fold_mtcyp93c20_a0a072umr6_hem", "*_model_0.cif")),
        ("SaCYP736A107_AF3", "CYP736A", "CYP736_ctrl", "B4H", "AF3_holo", find_cif(af3_root / "fold_sacyp736a107_ahn09742_hem", "*_model_0.cif")),
        ("PgCYP736B6_AF3", "CYP736B", "CYP736_ctrl", "conifer_unknown", "AF3_holo", find_cif(af3_root / "fold_pgcyp736b6_a0a0g7zp13_hem", "*_model_0.cif")),
        ("AaCYP71AV1_AF3", "CYP71AV", "outgroup", "amorpha_oxidase", "AF3_holo", find_cif(af3_root / "fold_aacyp71av1_q1ps23_hem", "*_model_0.cif")),
    ]
    afdb_list = [
        ("OsCYP93G1_AFDB", "CYP93G", "RICE_ctrl", "FNSII_naringenin", "Q0JFI2"),
        ("OsCYP93G2_AFDB", "CYP93G", "RICE_ctrl", "F2H_naringenin", "Q5VRI5"),
        ("TaCYP71F53_AFDB", "CYP71F", "IFS_related", "aryl_mig_artocarpanone", "A0A3B6N0J1"),
        ("GeCYP93C2_AFDB", "CYP93C", "IFS_apo_qc", "IFS", "Q9SXS3"),
        ("MtCYP93C20_AFDB", "CYP93C", "IFS_apo_qc", "IFS", "A0A072UMR6"),
        ("MdCYP736A163_AFDB", "CYP736A", "CYP736_ctrl", "B4H_homolog", "A0A0E3SY51"),
        ("SbCYP82D1_1_AFDB", "CYP82D", "F6H_pos", "F6H", "A0A286RS91"),
        ("SbCYP82D2_AFDB", "CYP82D", "F6H_ctrl", "F8H", "A0A286RS92"),
        ("GmCYP71D9_AFDB", "CYP71D", "F6H_pos", "F6H", "O81971"),
        ("CYP71AZ1_AFDB", "CYP71AZ", "5OHXS_pos", "5OHXS", "D2CGS0"),
        ("CYP71AZ6_AFDB", "CYP71AZ", "5OHXS_pos", "5OHXS", "A0A2Z5D852"),
        ("CYP71AZ3_AFDB", "CYP71AZ", "5OHXS_neg", "non_5OHXS", "A0A2Z5D850"),
        ("CYP71AZ4_AFDB", "CYP71AZ", "5OHXS_neg_G", "non_5OHXS_P8H", "A0A2Z5D854"),
        ("CYP71AZ5_AFDB", "CYP71AZ", "5OHXS_neg", "non_5OHXS", "A0A2Z5D843"),
        ("CYP82C2_AFDB", "CYP82C", "5OHXS_pos", "5OHXS", "O49394"),
        ("CYP82C4_AFDB", "CYP82C", "5OHXS_pos", "5OHXS", "Q9SZ46"),
        ("CYP82C3_AFDB", "CYP82C", "5OHXS_neg", "non_5OHXS", "O49396"),
    ]
    for sid, subfam, grp, rxn, acc in afdb_list:
        hits = sorted(afdb_dir.glob(f"AF-{acc}-F1*.cif"))
        if not hits:
            raise FileNotFoundError(f"Missing required AFDB CIF for {sid} ({acc}) in {afdb_dir}")
        specs.append((sid, subfam, grp, rxn, "AFDB_apo", hits[0]))
    return specs


def parse_structure(sid: str, cif_path: Path, encoder: mini3di.Encoder):
    """Parse Chain A, encode full-chain 3Di BEFORE masking, build virtual Cbeta for Gly, pair Chain A HEM."""
    parser = MMCIFParser(QUIET=True)
    struct = parser.get_structure(sid, str(cif_path))
    model = next(struct.get_models())
    chain = model["A"] if "A" in model else max(model.get_chains(), key=lambda c: len(list(c.get_residues())))

    # Standard polymer residues (including MSE selenomethionine) with N, CA, C backbone
    poly_res = [
        r for r in chain.get_residues()
        if (r.id[0] == " " or r.resname.upper() == "MSE") and all(a in r for a in ("N", "CA", "C"))
    ]
    aa_res = []
    for res in poly_res:
        aa = AA_3TO1.get(res.resname.upper(), "X")
        n_xyz = res["N"].get_coord().astype(float)
        ca_xyz = res["CA"].get_coord().astype(float)
        c_xyz = res["C"].get_coord().astype(float)
        vcb_xyz = res["CB"].get_coord().astype(float) if "CB" in res else virtual_cbeta(n_xyz, ca_xyz, c_xyz)
        bf = float(res["CA"].get_bfactor())
        aa_res.append({
            "resseq": int(res.id[1]),
            "aa": aa,
            "ca": ca_xyz,
            "vcb": vcb_xyz,
            "bf": bf,
        })

    states = encoder.encode_chain(chain)
    seq_3di = encoder.build_sequence(states)
    aa_seq = "".join(r["aa"] for r in aa_res)
    if len(seq_3di) != len(aa_seq):
        # Fallback: standard-residue-only filter matching mini3di's internal chain traversal
        std_res = [r for r in chain.get_residues() if r.id[0] == " " and all(a in r for a in ("N", "CA", "C"))]
        if len(std_res) != len(seq_3di):
            raise RuntimeError(f"{sid}: 3Di len {len(seq_3di)} != AA len {len(aa_seq)} (std={len(std_res)})")
        aa_res = []
        for res in std_res:
            aa = AA_3TO1.get(res.resname.upper(), "X")
            n_xyz = res["N"].get_coord().astype(float)
            ca_xyz = res["CA"].get_coord().astype(float)
            c_xyz = res["C"].get_coord().astype(float)
            vcb_xyz = res["CB"].get_coord().astype(float) if "CB" in res else virtual_cbeta(n_xyz, ca_xyz, c_xyz)
            aa_res.append({"resseq": int(res.id[1]), "aa": aa, "ca": ca_xyz, "vcb": vcb_xyz, "bf": float(res["CA"].get_bfactor())})
        aa_seq = "".join(r["aa"] for r in aa_res)

    # Pair HEM specifically to nearest Chain A Cys SG (handles multi-chain crystal asymmetric units)
    cys_sgs = [
        r["SG"].get_coord().astype(float)
        for r in chain.get_residues()
        if r.id[0] == " " and r.resname.upper() == "CYS" and "SG" in r
    ]
    heme = None
    best_hem_d = 999.0
    for ch in model.get_chains():
        for res in ch.get_residues():
            if res.resname.upper() == "HEM" and "FE" in res:
                fe = res["FE"].get_coord().astype(float)
                ns = [res[a].get_coord().astype(float) for a in ("NA", "NB", "NC", "ND") if a in res]
                if len(ns) == 4 and cys_sgs:
                    nearest_sg = min(cys_sgs, key=lambda sg: np.linalg.norm(sg - fe))
                    d_sg = float(np.linalg.norm(nearest_sg - fe))
                    if d_sg < best_hem_d:
                        best_hem_d = d_sg
                        pts = np.array(ns) - np.mean(ns, axis=0)
                        _, _, vt = np.linalg.svd(pts)
                        normal = vt[-1]
                        if np.dot(normal, nearest_sg - fe) > 0:
                            normal = -normal
                        heme = {"fe": fe, "normal": normal / np.linalg.norm(normal)}

    return {"sid": sid, "aa_seq": aa_seq, "seq_3di": seq_3di, "residues": aa_res, "heme": heme}


def kabsch_fit(P: np.ndarray, Q: np.ndarray):
    cp, cq = P.mean(axis=0), Q.mean(axis=0)
    H = (P - cp).T @ (Q - cq)
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0]) @ U.T
    t = cq - cp @ R.T
    rmsd = float(np.sqrt(np.mean(np.sum(((P @ R.T + t) - Q) ** 2, axis=1))))
    return R, t, rmsd


def define_5ylw_regions(ref_data):
    """Define Gotoh SRS1-6, EXXR, I-helix, Proximal Cys-loop, and Distal-10A strictly from 5YLW geometry."""
    aa = ref_data["aa_seq"]
    res_list = ref_data["residues"]
    fe = ref_data["heme"]["fe"]
    normal = ref_data["heme"]["normal"]
    distal_centroid = fe + 4.2 * normal

    m_cys = re.search(r"[A-Z]F..G.R.C.G", aa)
    if not m_cys:
        raise RuntimeError("5YLW heme motif not found")
    cys_start_idx = m_cys.start()
    cys_idx = cys_start_idx + 8

    exxr_hits = [m.start() for m in re.finditer(r"E[A-Z]{2}R", aa) if 60 <= (cys_idx - m.start()) <= 105]
    if not exxr_hits:
        raise RuntimeError("5YLW EXXR not found")
    exxr_idx = exxr_hits[-1]

    ih_hits = [m.start() for m in re.finditer(r"[AGST][GAST].[DE][TS]", aa) if 120 <= (cys_idx - m.start()) <= 155]
    ih_anchor = ih_hits[-1] if ih_hits else (cys_idx - 138)

    regions = {}
    distal_10a = set()
    core_anchor = set()
    for i, r in enumerate(res_list):
        d_distal = float(np.linalg.norm(r["vcb"] - distal_centroid))
        proj = float(np.dot(r["vcb"] - fe, normal))
        if d_distal <= 10.0 and proj > 0.5:
            distal_10a.add(i)

        if (ih_anchor - 8 <= i <= ih_anchor + 14) or (exxr_idx - 6 <= i <= exxr_idx + 8) or (cys_start_idx - 2 <= i <= cys_start_idx + 12):
            core_anchor.add(i)

        rel_ih, rel_exxr, rel_cys = i - ih_anchor, i - exxr_idx, i - cys_start_idx
        reg = "other"
        if -205 <= rel_ih <= -178:
            reg = "SRS1"
        elif -102 <= rel_ih <= -86:
            reg = "SRS2"
        elif -68 <= rel_ih <= -54:
            reg = "SRS3"
        elif -12 <= rel_ih <= 10:
            reg = "SRS4"
        elif 4 <= rel_exxr <= 16:
            reg = "SRS5"
        elif 35 <= rel_cys <= 56:
            reg = "SRS6"
        elif -4 <= rel_cys <= 14:
            reg = "Proximal_Cys"
        regions[i] = reg

    by_reg = defaultdict(list)
    for i in sorted(distal_10a):
        by_reg[regions[i]].append(res_list[i]["resseq"])
    print("[5YLW Distal_10A by region]:", {k: (len(v), f"{min(v)}-{max(v)}") for k, v in sorted(by_reg.items())})

    return {
        "cys_start_idx": cys_start_idx,
        "exxr_idx": exxr_idx,
        "ih_anchor": ih_anchor,
        "regions": regions,
        "distal_10a": distal_10a,
        "core_anchor": core_anchor,
        "fe": fe,
        "normal": normal,
    }


def main():
    default_base = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser(description="Run NEXT-E blind 3Di/SRS/AA falsification pilot and RICE-R03 crosswalk.")
    ap.add_argument("--base-dir", type=Path, default=default_base, help="Root repository directory")
    ap.add_argument("--afdb-dir", type=Path, default=None, help="Directory with AlphaFold DB v6 mmCIF files")
    ap.add_argument("--seq-fetch-dir", type=Path, default=None, help="Directory with fetched NCBI JSONs (Erigeron_p450_ncbi.json)")
    ap.add_argument("--out-dir", type=Path, default=None, help="Output directory for TSV/JSON/FASTA results")
    args = ap.parse_args()

    base_dir = args.base_dir
    next_e_dir = base_dir / "NEXT-E"
    afdb_dir = args.afdb_dir or (next_e_dir / "afdb_structures")
    seq_fetch_dir = args.seq_fetch_dir or (next_e_dir / "seq_fetch")
    out_dir = args.out_dir or (next_e_dir / "results")
    out_dir.mkdir(parents=True, exist_ok=True)

    encoder = mini3di.Encoder()
    specs = load_panel_specs(base_dir, afdb_dir)
    parsed = {}
    meta = {}
    for sid, subfam, grp, rxn, src, cif_path in specs:
        parsed[sid] = parse_structure(sid, cif_path, encoder)
        meta[sid] = {
            "sid": sid,
            "family": family_root(subfam),
            "subfamily": subfam,
            "group": grp,
            "reaction": rxn,
            "source_type": src,
            "cif_name": cif_path.name,
            "length": len(parsed[sid]["aa_seq"]),
            "mean_bf_plddt": round(float(np.mean([r["bf"] for r in parsed[sid]["residues"]])), 2),
        }

    # Verify EbF6H (ANC70233.1) explicitly by accession header
    erig_path = seq_fetch_dir / "Erigeron_p450_ncbi.json"
    if not erig_path.is_file():
        raise FileNotFoundError(f"Missing {erig_path}; pass --seq-fetch-dir")
    erig = json.loads(erig_path.read_text(encoding="utf-8"))
    eb_hits = [s for s in erig.get("sequences", []) if "ANC70233" in s.get("header", "")]
    if not eb_hits:
        raise RuntimeError(f"ANC70233.1 not found in {erig_path}")
    eb_seq = eb_hits[0]["sequence"]
    meta["EbF6H_ANC70233_AAonly"] = {
        "sid": "EbF6H_ANC70233_AAonly", "family": "CYP706", "subfamily": "CYP706X", "group": "F6H_pos",
        "reaction": "F6H", "source_type": "NCBI_AA_only", "cif_name": "none",
        "length": len(eb_seq), "mean_bf_plddt": "NA",
    }

    # Export full-chain 3Di FASTA (CONV-3D-R01 deliverable)
    with (out_dir / "full_chain_3di.fasta").open("w", encoding="utf-8", newline="\n") as f:
        for sid, pdata in parsed.items():
            f.write(f">{sid}|{meta[sid]['subfamily']}|{meta[sid]['source_type']}|len={len(pdata['seq_3di'])}\n{pdata['seq_3di']}\n")

    ref_sid = "5YLW_CYP76AH1_xtal"
    ref_info = define_5ylw_regions(parsed[ref_sid])

    # Build deterministic MSA via pyfamsa
    seqs = [pyfamsa.Sequence(sid.encode("ascii"), parsed[sid]["aa_seq"].encode("ascii")) for sid in parsed]
    seqs.append(pyfamsa.Sequence(b"EbF6H_ANC70233_AAonly", eb_seq.encode("ascii")))
    msa = pyfamsa.Aligner(threads=1).align(seqs)
    aln = {s.id.decode("ascii"): s.sequence.decode("ascii") for s in msa}
    aln_len = len(next(iter(aln.values())))

    col_to_idx = {}
    for sid, gapped in aln.items():
        mapping, idx = [], 0
        for ch in gapped:
            if ch == "-":
                mapping.append(None)
            else:
                mapping.append(idx)
                idx += 1
        col_to_idx[sid] = mapping

    ref_map = col_to_idx[ref_sid]
    col_region, col_5ylw_resseq = {}, {}
    col_in_distal10, col_in_core, col_in_prox = set(), set(), set()
    exxr_col = exxr_p8_col = ih_col = cys_pos1_col = sb_a319_col = None
    for c, ridx in enumerate(ref_map):
        if ridx is not None:
            reg = ref_info["regions"][ridx]
            col_region[c] = reg
            col_5ylw_resseq[c] = parsed[ref_sid]["residues"][ridx]["resseq"]
            if ridx in ref_info["distal_10a"]:
                col_in_distal10.add(c)
            if ridx in ref_info["core_anchor"]:
                col_in_core.add(c)
            if reg == "Proximal_Cys":
                col_in_prox.add(c)
            if ridx == ref_info["exxr_idx"]:
                exxr_col = c
            if ridx == ref_info["exxr_idx"] + 8:
                exxr_p8_col = c
            if ridx == ref_info["ih_anchor"]:
                ih_col = c
            if ridx == ref_info["cys_start_idx"]:
                cys_pos1_col = c
        else:
            col_region[c] = "gap_in_5YLW"

    # Match SbCYP82D1.1 A319 by exact PDB/UniProt residue number 319 (not hardcoded 0-based index)
    sb_res = parsed["SbCYP82D1_1_AFDB"]["residues"]
    for c, ridx in enumerate(col_to_idx["SbCYP82D1_1_AFDB"]):
        if ridx is not None and sb_res[ridx]["resseq"] == 319:
            sb_a319_col = c
            break
    if sb_a319_col is None:
        raise RuntimeError("Could not locate SbCYP82D1.1 residue 319")

    # 3D Kabsch superposition onto 5YLW core_anchor (transforming BOTH CA and virtual CB!)
    ref_res = parsed[ref_sid]["residues"]
    fe_ref = ref_info["fe"]
    superposed_ca, superposed_vcb, core_rmsd_map, corresp_3d_agree = {}, {}, {}, {}
    for sid, pdata in parsed.items():
        P_pts, Q_pts = [], []
        for c in sorted(col_in_core):
            ri, rj = col_to_idx[sid][c], ref_map[c]
            if ri is not None and rj is not None:
                P_pts.append(pdata["residues"][ri]["ca"])
                Q_pts.append(ref_res[rj]["ca"])
        R, t, rmsd = kabsch_fit(np.array(P_pts), np.array(Q_pts))
        core_rmsd_map[sid] = round(rmsd, 3)
        all_ca_al = np.array([r["ca"] for r in pdata["residues"]]) @ R.T + t
        ca_map, vcb_map = {}, {}
        for c in range(aln_len):
            ri = col_to_idx[sid][c]
            if ri is not None:
                ca_map[c] = pdata["residues"][ri]["ca"] @ R.T + t
                vcb_map[c] = pdata["residues"][ri]["vcb"] @ R.T + t
        superposed_ca[sid] = ca_map
        superposed_vcb[sid] = vcb_map

        agree = total = 0
        for c in sorted(col_in_distal10):
            ri, rj = col_to_idx[sid][c], ref_map[c]
            if ri is not None and rj is not None:
                total += 1
                nn_idx = int(np.argmin(np.linalg.norm(all_ca_al - ref_res[rj]["ca"], axis=1)))
                if nn_idx == ri:
                    agree += 1
        corresp_3d_agree[sid] = {"agree": agree, "total": total}

    agree_tot = sum(v["agree"] for v in corresp_3d_agree.values())
    check_tot = sum(v["total"] for v in corresp_3d_agree.values())
    no8e83_agree = sum(v["agree"] for k, v in corresp_3d_agree.items() if k != "8E83_MtCYP93C20_xtal")
    no8e83_tot = sum(v["total"] for k, v in corresp_3d_agree.items() if k != "8E83_MtCYP93C20_xtal")
    print(f"[3D nearest-CA vs MSA on Distal_10A]: {agree_tot}/{check_tot} ({100*agree_tot/check_tot:.1f}%); excl 8E83: {no8e83_agree}/{no8e83_tot} ({100*no8e83_agree/no8e83_tot:.1f}%)")

    # Audit CYP71AZ5_AFDB Distal_10A CA/vCB distances vs CYP71AZ6_AFDB (diagnosing outlier!)
    az5_diag = {}
    for c in sorted(col_in_distal10):
        r5ylw = col_5ylw_resseq[c]
        ri5 = col_to_idx["CYP71AZ5_AFDB"][c]
        ri6 = col_to_idx["CYP71AZ6_AFDB"][c]
        d5 = round(float(np.linalg.norm(superposed_vcb["CYP71AZ5_AFDB"][c] - fe_ref)), 2) if c in superposed_vcb["CYP71AZ5_AFDB"] else None
        d6 = round(float(np.linalg.norm(superposed_vcb["CYP71AZ6_AFDB"][c] - fe_ref)), 2) if c in superposed_vcb["CYP71AZ6_AFDB"] else None
        if d5 is None or (d6 is not None and abs(d5 - d6) > 2.0):
            az5_diag[str(r5ylw)] = {
                "region": col_region[c],
                "CYP71AZ5_vCB_Fe": d5,
                "CYP71AZ6_vCB_Fe": d6,
                "CYP71AZ5_pLDDT": parsed["CYP71AZ5_AFDB"]["residues"][ri5]["bf"] if ri5 is not None else None,
            }
    print("[CYP71AZ5 Distal_10A QC diagnostic]:", az5_diag)

    # Panel manifest
    with (out_dir / "panel_manifest.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["sid", "family", "subfamily", "group", "reaction", "source_type", "length", "mean_bf_plddt", "core_rmsd_5YLW_A", "cif_name"])
        for sid, m in meta.items():
            w.writerow([m["sid"], m["family"], m["subfamily"], m["group"], m["reaction"], m["source_type"], m["length"], m["mean_bf_plddt"], core_rmsd_map.get(sid, "NA"), m["cif_name"]])

    def get_col_aa(sid, c):
        ri = col_to_idx[sid][c]
        if ri is None:
            return "-"
        return parsed[sid]["aa_seq"][ri] if sid in parsed else eb_seq[ri]

    def get_col_3di(sid, c):
        ri = col_to_idx[sid][c]
        if ri is None or sid not in parsed:
            return "-"
        return parsed[sid]["seq_3di"][ri]

    srs_cols = {c for c, reg in col_region.items() if reg.startswith("SRS")}
    valid_5ylw_cols = [c for c, ridx in enumerate(ref_map) if ridx is not None]

    def pair_metrics(s1, s2, cols):
        aa_m = aa_n = tdi_m = tdi_n = 0
        v1, v2, dv1, dv2 = [], [], [], []
        for c in cols:
            a1, a2 = get_col_aa(s1, c), get_col_aa(s2, c)
            if a1 != "-" and a2 != "-":
                aa_n += 1
                if a1 == a2:
                    aa_m += 1
                v1.append(AA_VOL.get(a1, 130.0))
                v2.append(AA_VOL.get(a2, 130.0))
            t1, t2 = get_col_3di(s1, c), get_col_3di(s2, c)
            if t1 != "-" and t2 != "-":
                tdi_n += 1
                if t1 == t2:
                    tdi_m += 1
            if s1 in superposed_vcb and s2 in superposed_vcb and c in superposed_vcb[s1] and c in superposed_vcb[s2]:
                dv1.append(float(np.linalg.norm(superposed_vcb[s1][c] - fe_ref)))
                dv2.append(float(np.linalg.norm(superposed_vcb[s2][c] - fe_ref)))
        vol_r = float(pearsonr(v1, v2)[0]) if len(v1) >= 5 and np.std(v1) > 0 and np.std(v2) > 0 else float("nan")
        geom_rmsd = float(np.sqrt(np.mean((np.array(dv1) - np.array(dv2)) ** 2))) if len(dv1) >= 5 else float("nan")
        return (
            aa_m / aa_n if aa_n else float("nan"),
            tdi_m / tdi_n if tdi_n else float("nan"),
            vol_r,
            geom_rmsd,
        )

    # Apo-AFDB vs Holo-AF3 vs Crystal sensitivity (named dicts!)
    sens_pairs = [
        ("GeCYP93C2_AF3", "GeCYP93C2_AFDB"),
        ("MtCYP93C20_AF3", "MtCYP93C20_AFDB"),
        ("MtCYP93C20_AF3", "8E83_MtCYP93C20_xtal"),
        ("MtCYP93C20_AFDB", "8E83_MtCYP93C20_xtal"),
    ]
    sens_records = []
    for s1, s2 in sens_pairs:
        gaa, g3d, _, _ = pair_metrics(s1, s2, valid_5ylw_cols)
        _, s3d, _, _ = pair_metrics(s1, s2, srs_cols)
        _, d3d, _, dgeom = pair_metrics(s1, s2, col_in_distal10)
        sens_records.append({
            "s1": s1, "s2": s2,
            "global_AA": round(gaa, 4), "global_3Di": round(g3d, 4),
            "SRS_3Di": round(s3d, 4), "Distal10_3Di": round(d3d, 4),
            "Distal10_vCBFe_RMSD_A": round(dgeom, 3),
        })

    # =========================================================================
    # BLIND BENCHMARK 1: 5OHXS (with virtual Cbeta AND separate Calpha-Fe!)
    # =========================================================================
    pos_5ohxs = ["CYP71AZ1_AFDB", "CYP71AZ6_AFDB", "CYP82C2_AFDB", "CYP82C4_AFDB"]
    neg_5ohxs = ["CYP71AZ3_AFDB", "CYP71AZ4_AFDB", "CYP71AZ5_AFDB", "CYP82C3_AFDB"]
    subfam_splits = [
        (["CYP71AZ1_AFDB", "CYP71AZ6_AFDB"], ["CYP71AZ3_AFDB", "CYP71AZ4_AFDB", "CYP71AZ5_AFDB"]),
        (["CYP82C2_AFDB", "CYP82C4_AFDB"], ["CYP82C3_AFDB"]),
    ]
    dropped_d10 = []
    blind_5ohxs_rows = []
    for c in valid_5ylw_cols:
        p_aa = [get_col_aa(s, c) for s in pos_5ohxs]
        n_aa = [get_col_aa(s, c) for s in neg_5ohxs]
        p_3d = [get_col_3di(s, c) for s in pos_5ohxs]
        n_3d = [get_col_3di(s, c) for s in neg_5ohxs]
        if "-" in p_aa or "-" in n_aa or "-" in p_3d or "-" in n_3d:
            if c in col_in_distal10:
                dropped_d10.append({"resseq_5YLW": col_5ylw_resseq[c], "region": col_region[c], "pos_AA": "".join(p_aa), "neg_AA": "".join(n_aa)})
            continue

        best_aa_score, best_aa_p = 0.0, 1.0
        for ch in set(p_aa):
            if not all(any(get_col_aa(s, c) == ch for s in ps) for ps, _ in subfam_splits):
                continue
            tp = sum(1 for x in p_aa if x == ch)
            fp = sum(1 for x in n_aa if x == ch)
            score = float(np.mean([
                sum(1 for s in ps if get_col_aa(s, c) == ch) / len(ps) - sum(1 for s in ns if get_col_aa(s, c) == ch) / len(ns)
                for ps, ns in subfam_splits
            ]))
            _, pval = fisher_exact([[tp, len(p_aa) - tp], [fp, len(n_aa) - fp]], alternative="greater")
            if score > best_aa_score or (score == best_aa_score and pval < best_aa_p):
                best_aa_score, best_aa_p = score, float(pval)

        best_3d_score, best_3d_p = 0.0, 1.0
        for ch in set(p_3d):
            if not all(any(get_col_3di(s, c) == ch for s in ps) for ps, _ in subfam_splits):
                continue
            tp = sum(1 for x in p_3d if x == ch)
            fp = sum(1 for x in n_3d if x == ch)
            score = float(np.mean([
                sum(1 for s in ps if get_col_3di(s, c) == ch) / len(ps) - sum(1 for s in ns if get_col_3di(s, c) == ch) / len(ns)
                for ps, ns in subfam_splits
            ]))
            _, pval = fisher_exact([[tp, len(p_3d) - tp], [fp, len(n_3d) - fp]], alternative="greater")
            if score > best_3d_score or (score == best_3d_score and pval < best_3d_p):
                best_3d_score, best_3d_p = score, float(pval)

        v_diffs = [np.mean([AA_VOL[get_col_aa(s, c)] for s in ps]) - np.mean([AA_VOL[get_col_aa(s, c)] for s in ns]) for ps, ns in subfam_splits]
        vol_score = float(min(abs(v_diffs[0]), abs(v_diffs[1]))) if (v_diffs[0] * v_diffs[1] > 0) else 0.0

        # Virtual-Cbeta-to-Fe shift (free of Gly CA-vs-CB bug!)
        vcb_diffs = [
            np.mean([np.linalg.norm(superposed_vcb[s][c] - fe_ref) for s in ps])
            - np.mean([np.linalg.norm(superposed_vcb[s][c] - fe_ref) for s in ns])
            for ps, ns in subfam_splits
        ]
        vcb_shift = float(min(abs(vcb_diffs[0]), abs(vcb_diffs[1]))) if (vcb_diffs[0] * vcb_diffs[1] > 0) else 0.0

        # Pure Calpha-to-Fe backbone shift
        ca_diffs = [
            np.mean([np.linalg.norm(superposed_ca[s][c] - fe_ref) for s in ps])
            - np.mean([np.linalg.norm(superposed_ca[s][c] - fe_ref) for s in ns])
            for ps, ns in subfam_splits
        ]
        ca_shift = float(min(abs(ca_diffs[0]), abs(ca_diffs[1]))) if (ca_diffs[0] * ca_diffs[1] > 0) else 0.0

        blind_5ohxs_rows.append({
            "msa_col": c,
            "resseq_5YLW": col_5ylw_resseq[c],
            "region": col_region[c],
            "in_distal10": int(c in col_in_distal10),
            "is_EXXR_p8": int(c == exxr_p8_col),
            "pos_AA": "".join(p_aa),
            "neg_AA": "".join(n_aa),
            "pos_3Di": "".join(p_3d),
            "neg_3Di": "".join(n_3d),
            "AA_score": round(best_aa_score, 4),
            "AA_fisher_p": round(best_aa_p, 5),
            "T3Di_score": round(best_3d_score, 4),
            "T3Di_fisher_p": round(best_3d_p, 5),
            "Vol_cons_shift_A3": round(vol_score, 2),
            "vCBFe_cons_shift_A": round(vcb_shift, 3),
            "CAFe_cons_shift_A": round(ca_shift, 3),
        })

    def get_rank(rows, key, target_col):
        vals = [r[key] for r in rows]
        tval = [r[key] for r in rows if r["msa_col"] == target_col][0]
        gt = sum(1 for v in vals if v > tval)
        eq = sum(1 for v in vals if v == tval)
        return {"rank_lo": gt + 1, "rank_hi": gt + eq, "value": tval, "n": len(rows)}

    blind_ranks = {}
    distal_rows = [r for r in blind_5ohxs_rows if r["in_distal10"] == 1]
    srs_rows = [r for r in blind_5ohxs_rows if r["region"].startswith("SRS")]
    print("\n=== BLIND 5OHXS DETERMINANT RECOVERY (FIXED VIRTUAL-CB & CA-FE) ===")
    for scope_name, subset in [("Full_chain", blind_5ohxs_rows), ("SRS1-6", srs_rows), ("Distal_10A", distal_rows)]:
        blind_ranks[scope_name] = {}
        print(f"  Scope: {scope_name} (n={len(subset)})")
        for metric in ["AA_score", "Vol_cons_shift_A3", "vCBFe_cons_shift_A", "CAFe_cons_shift_A", "T3Di_score"]:
            rk = get_rank(subset, metric, exxr_p8_col)
            blind_ranks[scope_name][metric] = rk
            print(f"    {metric:20s}: val={rk['value']:8.4f} | rank = {rk['rank_lo']}-{rk['rank_hi']} / {rk['n']}")

    with (out_dir / "blind_5ohxs_columns.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(blind_5ohxs_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(blind_5ohxs_rows, key=lambda r: (-r["AA_score"], -r["in_distal10"], r["msa_col"])))

    # =========================================================================
    # BLIND BENCHMARK 2: F6H I-helix alignment table (persisted to TSV!)
    # =========================================================================
    f6h_sids = ["SbCYP82D1_1_AFDB", "GmCYP71D9_AFDB", "EbF6H_ANC70233_AAonly", "SbCYP82D2_AFDB"]
    ih_window = [c for c in range(sb_a319_col - 6, sb_a319_col + 8) if ref_map[c] is not None]
    f6h_rows = []
    for s in f6h_sids:
        f6h_rows.append({
            "sid": s,
            "family": meta[s]["family"],
            "subfamily": meta[s]["subfamily"],
            "reaction": meta[s]["reaction"],
            "source_type": meta[s]["source_type"],
            "A319_col_AA": get_col_aa(s, sb_a319_col),
            "A319_col_3Di": get_col_3di(s, sb_a319_col),
            "I_helix_window_AA": "".join(get_col_aa(s, c) for c in ih_window),
            "I_helix_window_3Di": "".join(get_col_3di(s, c) for c in ih_window),
        })
    with (out_dir / "f6h_ihelix_alignment.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(f6h_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(f6h_rows)

    # =========================================================================
    # PAIRWISE SIMILARITY MATRIX: STRICTLY SOURCE-MATCHED AFDB_apo ARM + PROXIMAL_CYS!
    # =========================================================================
    # Use AFDB_apo for GeCYP93C2 & MtCYP93C20 so all 17 AFDB_apo enzymes form a clean matched-source arm,
    # while keeping BcIFS_AF3, SaCYP736A107_AF3, PgCYP736B6_AF3, AaCYP71AV1_AF3 explicitly tagged same_source=0/1!
    rep_sids = [
        "BcIFS_AF3", "GeCYP93C2_AFDB", "MtCYP93C20_AFDB",
        "OsCYP93G1_AFDB", "OsCYP93G2_AFDB", "SaCYP736A107_AF3", "MdCYP736A163_AFDB",
        "PgCYP736B6_AF3", "TaCYP71F53_AFDB", "AaCYP71AV1_AF3",
        "SbCYP82D1_1_AFDB", "SbCYP82D2_AFDB", "GmCYP71D9_AFDB",
        "CYP71AZ1_AFDB", "CYP71AZ6_AFDB", "CYP71AZ3_AFDB", "CYP71AZ4_AFDB", "CYP71AZ5_AFDB",
        "CYP82C2_AFDB", "CYP82C4_AFDB", "CYP82C3_AFDB",
    ]
    pair_rows = []
    for i in range(len(rep_sids)):
        for j in range(i + 1, len(rep_sids)):
            s1, s2 = rep_sids[i], rep_sids[j]
            gaa, g3d, _, _ = pair_metrics(s1, s2, valid_5ylw_cols)
            saa, s3d, _, _ = pair_metrics(s1, s2, srs_cols)
            paa, p3d, _, _ = pair_metrics(s1, s2, col_in_prox)
            daa, d3d, dvol, dgeom = pair_metrics(s1, s2, col_in_distal10)
            same_fam = int(meta[s1]["family"] == meta[s2]["family"])
            same_subfam = int(meta[s1]["subfamily"] == meta[s2]["subfamily"])
            same_rxn = int(meta[s1]["reaction"] == meta[s2]["reaction"] and meta[s1]["reaction"] in ("IFS", "5OHXS", "F6H"))
            if same_rxn and not same_fam:
                pair_class = f"convergent_{meta[s1]['reaction']}"
            elif same_rxn and same_fam:
                pair_class = f"homolog_same_{meta[s1]['reaction']}"
            elif (meta[s1]["reaction"] == "IFS" and meta[s2]["reaction"] in ("FNSII_naringenin", "F2H_naringenin")) or (
                meta[s2]["reaction"] == "IFS" and meta[s1]["reaction"] in ("FNSII_naringenin", "F2H_naringenin")
            ):
                pair_class = "IFS_vs_OsCYP93G"
            elif same_subfam:
                pair_class = "same_subfamily_diff_rxn"
            elif same_fam:
                pair_class = "same_family_diff_subfam"
            else:
                pair_class = "background_diff_family"

            pair_rows.append({
                "s1": s1, "s2": s2,
                "fam1": meta[s1]["family"], "fam2": meta[s2]["family"],
                "subfam1": meta[s1]["subfamily"], "subfam2": meta[s2]["subfamily"],
                "rxn1": meta[s1]["reaction"], "rxn2": meta[s2]["reaction"],
                "pair_class": pair_class,
                "source_pair": f"{meta[s1]['source_type']}_vs_{meta[s2]['source_type']}",
                "same_source": int(meta[s1]["source_type"] == meta[s2]["source_type"]),
                "global_AA": round(gaa, 4), "global_3Di": round(g3d, 4),
                "SRS_AA": round(saa, 4), "SRS_3Di": round(s3d, 4),
                "Prox_AA": round(paa, 4), "Prox_3Di": round(p3d, 4),
                "Distal10_AA": round(daa, 4), "Distal10_3Di": round(d3d, 4),
                "Distal10_Vol_r": round(dvol, 4) if not math.isnan(dvol) else "NA",
                "Distal10_vCBFe_RMSD": round(dgeom, 3) if not math.isnan(dgeom) else "NA",
            })

    # Fit OLS null STRICTLY on matched-source AFDB_apo-vs-AFDB_apo true inter-family background pairs!
    bg_afdb = [r for r in pair_rows if r["pair_class"] == "background_diff_family" and r["source_pair"] == "AFDB_apo_vs_AFDB_apo"]
    bg_x = np.array([r["global_AA"] for r in bg_afdb])
    ols_params = {}
    for metric in ["global_3Di", "SRS_AA", "SRS_3Di", "Prox_AA", "Prox_3Di", "Distal10_AA", "Distal10_3Di"]:
        bg_y = np.array([r[metric] for r in bg_afdb])
        slope, intercept = np.polyfit(bg_x, bg_y, 1)
        ols_params[metric] = {"slope": round(float(slope), 4), "intercept": round(float(intercept), 4), "n_bg_afdb": len(bg_afdb)}
        for r in pair_rows:
            r[f"{metric}_resid"] = round(r[metric] - (slope * r["global_AA"] + intercept), 4)

    with (out_dir / "pairwise_similarity_matrix.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(pair_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(pair_rows)

    print(f"\n=== PAIRWISE CONVERGENCE RESIDUALS (OLS fit on n={len(bg_afdb)} AFDB-AFDB true inter-family BG pairs) ===")
    by_cls = defaultdict(list)
    for r in pair_rows:
        by_cls[r["pair_class"]].append(r)
    cls_summary = {}
    for cls in ["convergent_IFS", "convergent_5OHXS", "convergent_F6H", "IFS_vs_OsCYP93G", "same_subfamily_diff_rxn", "same_family_diff_subfam", "background_diff_family"]:
        rs = by_cls.get(cls, [])
        if not rs:
            continue
        afdb_sub = [r for r in rs if r["source_pair"] == "AFDB_apo_vs_AFDB_apo"]
        use_rs = afdb_sub if (cls != "convergent_IFS" and afdb_sub) else rs
        fam_pairs = len({tuple(sorted((r["fam1"], r["fam2"]))) for r in use_rs})
        cls_summary[cls] = {
            "n_pairs": len(use_rs),
            "n_unique_family_pairs": fam_pairs,
            "source_scope": "AFDB_only" if (use_rs is afdb_sub) else "mixed_AF3_AFDB",
            "mean_global_AA": round(float(np.mean([r["global_AA"] for r in use_rs])), 4),
            "mean_SRS_AA_resid": round(float(np.mean([r["SRS_AA_resid"] for r in use_rs])), 4),
            "mean_SRS_3Di_resid": round(float(np.mean([r["SRS_3Di_resid"] for r in use_rs])), 4),
            "mean_Prox_3Di_resid": round(float(np.mean([r["Prox_3Di_resid"] for r in use_rs])), 4),
            "mean_Distal10_3Di_resid": round(float(np.mean([r["Distal10_3Di_resid"] for r in use_rs])), 4),
        }
        cs = cls_summary[cls]
        print(f"  {cls:24s} (n={cs['n_pairs']:3d}, fams={fam_pairs}, {cs['source_scope']:14s}): "
              f"SRS_AA_res={cs['mean_SRS_AA_resid']:+.3f} | SRS_3Di_res={cs['mean_SRS_3Di_resid']:+.3f} | "
              f"Prox_3Di_res={cs['mean_Prox_3Di_resid']:+.3f} | D10_3Di_res={cs['mean_Distal10_3Di_resid']:+.3f}")

    # Matched AFDB-only GeCYP93C2/MtCYP93C20 vs OsCYP93G1/G2 metrics (persisted in JSON!)
    matched_afdb_rice = []
    for s1 in ["GeCYP93C2_AFDB", "MtCYP93C20_AFDB"]:
        for s2 in ["OsCYP93G1_AFDB", "OsCYP93G2_AFDB"]:
            gaa, g3d, _, _ = pair_metrics(s1, s2, valid_5ylw_cols)
            saa, s3d, _, _ = pair_metrics(s1, s2, srs_cols)
            _, d3d, dvol, dgeom = pair_metrics(s1, s2, col_in_distal10)
            matched_afdb_rice.append({
                "s1": s1, "s2": s2,
                "global_AA": round(gaa, 4), "global_3Di": round(g3d, 4),
                "SRS_AA": round(saa, 4), "SRS_3Di": round(s3d, 4),
                "Distal10_3Di": round(d3d, 4), "Distal10_Vol_r": round(dvol, 4),
                "Distal10_vCBFe_RMSD_A": round(dgeom, 3),
            })

    # =========================================================================
    # RICE-R03 KEY ACTIVE-SITE CROSSWALK (using matched AFDB for Ge/Mt where available + AF3 for BcIFS/Sa)
    # =========================================================================
    rice_panel = [
        "GeCYP93C2_AF3", "MtCYP93C20_AF3", "OsCYP93G1_AFDB", "OsCYP93G2_AFDB",
        "BcIFS_AF3", "SaCYP736A107_AF3", "TaCYP71F53_AFDB",
    ]
    key_cols = sorted(col_in_distal10 | {exxr_p8_col, cys_pos1_col, sb_a319_col})
    rice_rows = []
    for c in key_cols:
        row = {
            "msa_col": c,
            "resseq_5YLW": col_5ylw_resseq[c],
            "region": col_region[c],
            "in_distal10": int(c in col_in_distal10),
            "landmark": (
                "EXXR+8_SRS5" if c == exxr_p8_col else
                "Ihelix_A319_equiv" if c == sb_a319_col else
                "Heme_motif_pos1_Cys-8" if c == cys_pos1_col else ""
            ),
        }
        for s in rice_panel:
            ri = col_to_idx[s][c]
            aa_ch = get_col_aa(s, c)
            tdi_ch = get_col_3di(s, c)
            resnum = parsed[s]["residues"][ri]["resseq"] if ri is not None else "-"
            dfe = round(float(np.linalg.norm(superposed_vcb[s][c] - fe_ref)), 2) if c in superposed_vcb[s] else "NA"
            short = s.split("_")[0]
            row[f"{short}_AA"] = f"{aa_ch}{resnum}"
            row[f"{short}_3Di"] = tdi_ch
            row[f"{short}_vCBFe"] = dfe
        rice_rows.append(row)

    with (out_dir / "rice_vs_ifs_pocket_crosswalk.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rice_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rice_rows)

    summary = {
        "n_structures": len(parsed),
        "n_sequences_msa": len(aln),
        "msa_columns": aln_len,
        "distal_10a_5ylw_count": len(col_in_distal10),
        "distal_10a_5ohxs_gapfree_count": len(distal_rows),
        "distal_10a_5ohxs_dropped_cols": dropped_d10,
        "srs1_6_5ylw_count": len(srs_cols),
        "srs1_6_5ohxs_gapfree_count": len(srs_rows),
        "correspondence_3d_vs_msa_distal10": {
            "all_25_agree": agree_tot, "all_25_total": check_tot,
            "all_25_pct": round(100.0 * agree_tot / check_tot, 2),
            "excl_8E83_agree": no8e83_agree, "excl_8E83_total": no8e83_tot,
            "excl_8E83_pct": round(100.0 * no8e83_agree / no8e83_tot, 2),
        },
        "cyp71az5_distal10_qc_diagnostic": az5_diag,
        "sensitivity_apo_holo_xtal": sens_records,
        "blind_5ohxs_ranks": blind_ranks,
        "pairwise_ols_bg_afdb_params": ols_params,
        "pairwise_class_summary": cls_summary,
        "matched_afdb_ifs_vs_rice": matched_afdb_rice,
        "core_rmsd_5YLW": core_rmsd_map,
    }
    (out_dir / "next_e_pilot_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("\nWrote hardened NEXT-E results to:", out_dir)


if __name__ == "__main__":
    main()
