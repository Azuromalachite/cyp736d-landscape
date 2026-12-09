# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biopython",
#     "numpy",
#     "pandas",
# ]
# ///
"""STR-R03: Audit 55 AF3 Server heme-bound CYP models (11 unique jobs x 5 samples)
with matched STR-R02 5YLW/8E83 alignments and all-pairs WT vs. mutant RMSD analysis."""

import argparse
import glob
import hashlib
import io
import json
import os
import re
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import MMCIFParser
from Bio.SeqUtils import seq1


MACRO_RE = re.compile(r"C[1-4][ABCD]|CH[ABCD]|N[ABCD]")
MOTIF_RE = re.compile(r"[A-Z]F..G.R.C.G")


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def kabsch_fit(target: np.ndarray, mobile: np.ndarray):
    """Return (R, t) such that mobile @ R + t approximates target."""
    xc = target - target.mean(0)
    yc = mobile - mobile.mean(0)
    u, _, vt = np.linalg.svd(yc.T @ xc)
    d = np.eye(3)
    d[-1, -1] = np.linalg.det(u @ vt)
    r = u @ d @ vt
    t = target.mean(0) - mobile.mean(0) @ r
    return r, t


def parse_heme_and_chain(structure, chain_id="A"):
    """Extract polymer CA residues, axial Cys index via unique heme motif, and 24-atom porphyrin plane."""
    rr = [r for r in structure[0][chain_id] if "CA" in r and r.id[0] == " "]
    seq = "".join(seq1(r.resname) for r in rr)
    he = None
    for ch in structure[0]:
        for r in ch:
            if r.resname == "HEM":
                if he is None or ch.id == chain_id:
                    he = r
    if he is None:
        raise RuntimeError(f"No HEM residue found for chain {chain_id}")
    fe = he["FE"].coord.astype(float)
    ns = np.array([he[x].coord for x in ("NA", "NB", "NC", "ND")], float)
    macro = np.array([a.coord for a in he if MACRO_RE.fullmatch(a.name)], float)
    centroid = macro.mean(0)
    _, _, vt = np.linalg.svd(macro - centroid)
    norm_distal = vt[-1]

    matches = list(MOTIF_RE.finditer(seq))
    assert len(matches) == 1, f"Expected 1 heme motif, found {matches}"
    cidx = matches[0].start() + 8
    cys_res = rr[cidx]
    assert cys_res.resname == "CYS", f"Expected CYS at motif+8, got {cys_res.resname}"
    sg = cys_res["SG"].coord.astype(float)
    dot_sign = float(np.dot(norm_distal, fe - sg))
    if dot_sign < 0.0:
        norm_distal = -norm_distal
    ca = np.array([r["CA"].coord for r in rr], float)
    conf = np.array([r["CA"].bfactor for r in rr], float)
    heconf = np.array([a.bfactor for a in he], float)
    core16 = ca[cidx - 2 : cidx + 14]
    prox11 = ca[cidx - 8 : cidx + 3]
    assert len(core16) == 16 and len(prox11) == 11
    return {
        "seq": seq,
        "rr": rr,
        "he": he,
        "fe": fe,
        "ns": ns,
        "macro": macro,
        "centroid": centroid,
        "norm_distal": norm_distal,
        "motif": matches[0].group(),
        "motif_start": matches[0].start(),
        "motif_end": matches[0].end(),
        "cidx": cidx,
        "sg": sg,
        "ca": ca,
        "conf": conf,
        "heconf": heconf,
        "core16": core16,
        "prox11": prox11,
    }


def extract_templates(zf: zipfile.ZipFile):
    """Extract ordered uppercase template PDB IDs from _entry.id in templates/*.cif."""
    t_names = sorted(n for n in zf.namelist() if n.startswith("templates/") and n.endswith(".cif"))
    ids = []
    for tn in t_names:
        txt = zf.read(tn).decode("utf-8", errors="replace")
        m = re.search(r"^_entry\.id\s+(\S+)", txt, flags=re.M)
        ids.append((m.group(1) if m else Path(tn).stem).upper())
    return ids


def all_pairs_531_stats(models, job_a, job_b):
    """Compute non-self all-pairs core, I-helix (326-335), proximal (456-466) RMSD and heme tilt for 531-aa BcIFS jobs."""
    same_job = (job_a == job_b)
    core_vals, ih_vals, px_vals, tilt_vals = [], [], [], []
    for ka in range(5):
        ma = models[(job_a, ka)]
        for kb in range(ka + 1 if same_job else 0, 5):
            mb = models[(job_b, kb)]
            idx = [
                i for i in range(59, 520)
                if not any(lo <= i + 1 <= hi for lo, hi in ((260, 300), (320, 340), (448, 470)))
                and min(ma["conf"][i], mb["conf"][i]) >= 70.0
            ]
            r, t = kabsch_fit(ma["ca"][idx], mb["ca"][idx])
            core_vals.append(float(np.sqrt(np.mean(np.sum((mb["ca"][idx] @ r + t - ma["ca"][idx]) ** 2, axis=1)))))
            ih_vals.append(float(np.sqrt(np.mean(np.sum((mb["ca"][325:335] @ r + t - ma["ca"][325:335]) ** 2, axis=1)))))
            px_vals.append(float(np.sqrt(np.mean(np.sum((mb["ca"][455:466] @ r + t - ma["ca"][455:466]) ** 2, axis=1)))))
            tilt_vals.append(float(np.degrees(np.arccos(np.clip(np.dot(mb["norm_distal"] @ r, ma["norm_distal"]), -1.0, 1.0)))))
    return {
        "n_pairs": len(core_vals),
        "core_median": float(np.median(core_vals)),
        "core_range": (float(np.min(core_vals)), float(np.max(core_vals))),
        "ihelix_median": float(np.median(ih_vals)),
        "ihelix_range": (float(np.min(ih_vals)), float(np.max(ih_vals))),
        "prox_median": float(np.median(px_vals)),
        "prox_range": (float(np.min(px_vals)), float(np.max(px_vals))),
        "tilt_median": float(np.median(tilt_vals)),
        "tilt_range": (float(np.min(tilt_vals)), float(np.max(tilt_vals))),
    }


def main():
    parser = argparse.ArgumentParser(description="Audit AF3 Server heme-bound CYP models with STR-R02 experimental alignments.")
    parser.add_argument("--zip-dir", required=True, help="Directory containing fold*.zip AF3 Server archives.")
    parser.add_argument("--out-csv", required=True, help="Output CSV path for per-model metrics.")
    parser.add_argument("--ref-5ylw", default=None, help="Optional path to experimental pdb_00005ylw.cif.")
    parser.add_argument("--ref-8e83", default=None, help="Optional path to experimental pdb_00008e83.cif.")
    parser.add_argument("--out-manifest", default=None, help="Optional path to write archive_manifest.tsv.")
    parser.add_argument("--out-templates", default=None, help="Optional path to write template_manifest.tsv.")
    args = parser.parse_args()

    # Sort non-' (1)' names first, then deduplicate strictly by SHA-256
    all_zips = sorted(glob.glob(os.path.join(args.zip_dir, "fold*.zip")), key=lambda x: ("(1)" in os.path.basename(x), os.path.basename(x)))
    if not all_zips:
        raise FileNotFoundError(f"No fold*.zip archives found in {args.zip_dir}")

    manifest_rows = []
    seen_hashes = set()
    files = []
    for fpath in all_zips:
        fname = os.path.basename(fpath)
        h = sha256_file(fpath)
        if h in seen_hashes:
            manifest_rows.append((fname, h, "exact_duplicate_excluded"))
        else:
            seen_hashes.add(h)
            files.append(fpath)
            manifest_rows.append((fname, h, "included"))

    p = MMCIFParser(QUIET=True)
    ref_exp = {}
    if args.ref_5ylw:
        if not os.path.isfile(args.ref_5ylw):
            raise FileNotFoundError(f"--ref-5ylw file not found: {args.ref_5ylw}")
        ref_exp["5YLW"] = parse_heme_and_chain(p.get_structure("5YLW", args.ref_5ylw), "A")
    if args.ref_8e83:
        if not os.path.isfile(args.ref_8e83):
            raise FileNotFoundError(f"--ref-8e83 file not found: {args.ref_8e83}")
        ref_exp["8E83"] = parse_heme_and_chain(p.get_structure("8E83", args.ref_8e83), "A")

    al = PairwiseAligner(mode="global")
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -10.0
    al.extend_gap_score = -0.5

    def seq_mapping(a, b):
        aln = al.align(a, b)[0]
        return {i: j for (s, t), (u, v) in zip(*aln.aligned) for i, j in zip(range(s, t), range(u, v))}

    jobs = {}
    models = {}
    template_rows = []
    rows = []

    for fpath in files:
        with zipfile.ZipFile(fpath) as z:
            j = json.loads(z.read(next(n for n in z.namelist() if n.endswith("job_request.json"))))[0]
            name = j["name"]
            seq = j["sequences"][0]["proteinChain"]["sequence"]
            jobs[name] = seq
            tids = extract_templates(z)
            template_rows.append((name, *(tids + [""] * (4 - len(tids)))[:4]))

            for k in range(5):
                d = json.loads(z.read(next(n for n in z.namelist() if n.endswith(f"summary_confidences_{k}.json"))))
                cif_txt = z.read(next(n for n in z.namelist() if n.endswith(f"model_{k}.cif"))).decode("utf-8")
                s = p.get_structure("x", io.StringIO(cif_txt))
                parsed = parse_heme_and_chain(s, "A")
                assert seq == parsed["seq"], f"Sequence mismatch in {name} model {k}"
                models[(name, k)] = parsed

                fe = parsed["fe"]
                sg = parsed["sg"]
                ns = parsed["ns"]
                macro = parsed["macro"]
                centroid = parsed["centroid"]
                norm_distal = parsed["norm_distal"]
                fe_plane_distal = float(np.dot(fe - centroid, norm_distal))

                row = dict(
                    job=name,
                    model=k,
                    length=len(seq),
                    seed=j["modelSeeds"][0],
                    motif=parsed["motif"],
                    cys_construct=parsed["cidx"] + 1,
                    ptm=d["ptm"],
                    iptm=d["iptm"],
                    ranking_score=d["ranking_score"],
                    fraction_disordered=d.get("fraction_disordered", np.nan),
                    clash=d["has_clash"],
                    mean_ca_plddt=float(parsed["conf"].mean()),
                    heme_mean_plddt=float(parsed["heconf"].mean()),
                    fe_s_A=float(np.linalg.norm(fe - sg)),
                    fe_n_mean_A=float(np.linalg.norm(ns - fe, axis=1).mean()),
                    fe_plane_distal_A=fe_plane_distal,
                    fe_plane_proximal_A=-fe_plane_distal,
                    macrocycle_plane_rms_A=float(np.sqrt(np.mean(((macro - centroid) @ norm_distal) ** 2))),
                    axial_deviation_deg=float(
                        np.degrees(np.arccos(np.clip(np.dot((fe - sg) / np.linalg.norm(fe - sg), norm_distal), -1.0, 1.0)))
                    ),
                    loop_plddt=float(parsed["conf"][parsed["motif_start"] : parsed["motif_end"]].mean()),
                )

                for ref_tag, rdata in ref_exp.items():
                    r_mat, t_vec = kabsch_fit(rdata["core16"], parsed["core16"])
                    c16_rmsd = float(np.sqrt(np.mean(np.sum((parsed["core16"] @ r_mat + t_vec - rdata["core16"]) ** 2, axis=1))))
                    p11_rmsd = float(np.sqrt(np.mean(np.sum((parsed["prox11"] @ r_mat + t_vec - rdata["prox11"]) ** 2, axis=1))))
                    tilt_exp = float(np.degrees(np.arccos(np.clip(np.dot(norm_distal @ r_mat, rdata["norm_distal"]), -1.0, 1.0))))
                    fe_shift_exp = float(np.linalg.norm(fe @ r_mat + t_vec - rdata["fe"]))
                    row[f"str02_core16_rmsd_{ref_tag}_A"] = c16_rmsd
                    row[f"str02_prox11_rmsd_{ref_tag}_A"] = p11_rmsd
                    row[f"str02_heme_tilt_{ref_tag}_deg"] = tilt_exp
                    row[f"str02_fe_shift_{ref_tag}_A"] = fe_shift_exp

                rows.append(row)

    wt = "BcIFS_43_525_HEM"
    ref_seq = jobs[wt]
    ref_m = models[(wt, 0)]
    x0, cf0, he0, n0, fe0 = ref_m["ca"], ref_m["conf"], ref_m["centroid"], ref_m["norm_distal"], ref_m["fe"]

    for row in rows:
        name, k = row["job"], row["model"]
        pm = models[(name, k)]
        ca, conf, cent, norm, fe = pm["ca"], pm["conf"], pm["centroid"], pm["norm_distal"], pm["fe"]
        m = seq_mapping(ref_seq, jobs[name])
        ii = [
            i for i, j_idx in m.items()
            if 60 <= i + 43 <= 520
            and not any(lo <= i + 43 <= hi for lo, hi in ((260, 300), (320, 340), (448, 470)))
            and min(cf0[i], conf[j_idx]) >= 70.0
        ]
        jj = [m[i] for i in ii]
        r, t = kabsch_fit(x0[ii], ca[jj])
        row["core_n"] = len(ii)
        row["core_rmsd_A"] = float(np.sqrt(np.mean(np.sum((ca[jj] @ r + t - x0[ii]) ** 2, axis=1))))
        row["heme_tilt_deg"] = float(np.degrees(np.arccos(np.clip(np.dot(norm @ r, n0), -1.0, 1.0))))
        row["heme_centroid_shift_A"] = float(np.linalg.norm(cent @ r + t - he0))
        row["fe_shift_A"] = float(np.linalg.norm(fe @ r + t - fe0))

        for tag, lo, hi in (("ihelix", 326, 335), ("proximal", 456, 466), ("acidic", 271, 288)):
            ids = [i for i in m if lo <= i + 43 <= hi]
            jds = [m[i] for i in ids]
            row[f"{tag}_mapped_n"] = len(ids)
            row[f"{tag}_plddt"] = float(conf[jds].mean()) if ids else np.nan
            row[f"{tag}_rmsd_A"] = float(np.sqrt(np.mean(np.sum((ca[jds] @ r + t - x0[ids]) ** 2, axis=1)))) if ids else np.nan
        row["mapped_cys_construct_idx"] = m.get(464 - 43, -1) + 1

    os.makedirs(os.path.dirname(os.path.abspath(args.out_csv)), exist_ok=True)
    out = pd.DataFrame(rows).sort_values(["job", "model"]).reset_index(drop=True)
    out.to_csv(args.out_csv, index=False, float_format="%.5f")

    if args.out_manifest:
        os.makedirs(os.path.dirname(os.path.abspath(args.out_manifest)), exist_ok=True)
        with open(args.out_manifest, "w", encoding="utf-8", newline="\n") as f:
            f.write("archive\tsha256\tstatus\n")
            for a, h, st in sorted(manifest_rows):
                f.write(f"{a}\t{h}\t{st}\n")

    if args.out_templates:
        os.makedirs(os.path.dirname(os.path.abspath(args.out_templates)), exist_ok=True)
        with open(args.out_templates, "w", encoding="utf-8", newline="\n") as f:
            f.write("job\ttemplate_1\ttemplate_2\ttemplate_3\ttemplate_4\n")
            for tr in sorted(template_rows):
                f.write("\t".join(tr) + "\n")

    # Summary printouts including non-self all-pairs F04 stats & per-unique-WT-enzyme Fe-S count
    print(f"Audited {len(out)} models across {out['job'].nunique()} unique jobs -> {args.out_csv}")
    wt_jobs = [j for j in sorted(jobs) if j not in ("BcIFS_43_525_HEM", "BcIFS_43_525_deltaLoop279_289_HEM", "BcIFS_S456P_I465P_HEM")]
    wt_meds = out[out["job"].isin(wt_jobs)].groupby("job")["fe_s_A"].median()
    print(f"Pooled Fe-S (n=55): median={out['fe_s_A'].median():.5f} (<p05: {(out['fe_s_A']<2.215).sum()}/55, >p95: {(out['fe_s_A']>2.511).sum()}/55)")
    print(f"Unique WT enzymes (n={len(wt_meds)}): <p05(2.215)={(wt_meds<2.215).sum()}/{len(wt_meds)} -> {wt_meds[wt_meds<2.215].round(4).to_dict()}")

    # Non-self 4-model median for BcIFS_43_525_HEM vs model_0
    b43_nonself = out[(out["job"] == wt) & (out["model"] > 0)]
    print(f"BcIFS_43_525 non-self (models 1-4 vs m0): tilt median={b43_nonself['heme_tilt_deg'].median():.3f}, core_rmsd median={b43_nonself['core_rmsd_A'].median():.3f}")

    if "BcIFS_WYV92565_HEM" in jobs and "BcIFS_S456P_I465P_HEM" in jobs:
        print("\n=== ALL-PAIRS 531-AA F04 ANALYSIS (STRICTLY EXCLUDING SELF-PAIRS) ===")
        for lbl, ja, jb in [
            ("WT vs WT (10 pairs)", "BcIFS_WYV92565_HEM", "BcIFS_WYV92565_HEM"),
            ("Mut vs Mut (10 pairs)", "BcIFS_S456P_I465P_HEM", "BcIFS_S456P_I465P_HEM"),
            ("WT vs Mut (25 cross-pairs)", "BcIFS_WYV92565_HEM", "BcIFS_S456P_I465P_HEM"),
        ]:
            st = all_pairs_531_stats(models, ja, jb)
            print(
                f"{lbl:<28} | core={st['core_median']:.3f} ({st['core_range'][0]:.3f}-{st['core_range'][1]:.3f}) | "
                f"ihelix={st['ihelix_median']:.3f} ({st['ihelix_range'][0]:.3f}-{st['ihelix_range'][1]:.3f}) | "
                f"prox={st['prox_median']:.3f} ({st['prox_range'][0]:.3f}-{st['prox_range'][1]:.3f}) | "
                f"tilt={st['tilt_median']:.2f} ({st['tilt_range'][0]:.2f}-{st['tilt_range'][1]:.2f})"
            )


if __name__ == "__main__":
    main()
