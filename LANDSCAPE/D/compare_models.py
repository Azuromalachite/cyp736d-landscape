#!/usr/bin/env python3
"""Core-fit CA comparison supporting anchor-indexed or direct pairwise alignment (pure-Python mmCIF/PDB + numpy)."""

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from typing import Dict, List, Tuple
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("scan", ROOT / "LANDSCAPE/B2/scan_features.py")
scan = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(scan)

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEC": "C",
}


def safe_float(val: str, default: float = 0.0) -> float:
    s = (val or "").strip().strip("'\"")
    if not s or s in (".", "?"):
        return default
    try:
        return float(s)
    except ValueError:
        return default


def tokenize_mmcif_line(line: str) -> List[str]:
    tokens: List[str] = []
    n = len(line)
    i = 0
    while i < n:
        while i < n and line[i] in (" ", "\t", "\r", "\n"):
            i += 1
        if i >= n:
            break
        if line[i] in ("'", '"'):
            q = line[i]
            i += 1
            start = i
            while i < n and not (line[i] == q and (i + 1 == n or line[i + 1] in (" ", "\t", "\r", "\n"))):
                i += 1
            tokens.append(line[start:i])
            if i < n and line[i] == q:
                i += 1
        else:
            start = i
            while i < n and line[i] not in (" ", "\t", "\r", "\n"):
                i += 1
            tokens.append(line[start:i])
    return tokens


def load_ca(path: Path, chain: str) -> Tuple[str, List[Dict]]:
    residues: List[Dict] = []
    seen = set()
    if path.suffix.lower() in (".cif", ".mmcif"):
        cols: List[str] = []
        in_atom = False
        with path.open("r", encoding="utf-8", errors="replace") as fh:
            for raw in fh:
                s = raw.strip()
                if not s:
                    continue
                if s == "loop_":
                    in_atom = False
                    cols = []
                elif s.startswith("_atom_site."):
                    in_atom = True
                    cols.append(s.split(".", 1)[1].split()[0])
                elif in_atom and cols:
                    if s.startswith("#") or s.startswith("_"):
                        in_atom = False
                        cols = []
                    elif s.startswith("ATOM ") or s.startswith("HETATM "):
                        parts = tokenize_mmcif_line(s) if ("'" in s or '"' in s) else s.split()
                        if len(parts) < len(cols):
                            continue
                        row = dict(zip(cols, parts[: len(cols)]))
                        if row.get("pdbx_PDB_model_num", "1") not in ("1", ".", "?"):
                            continue
                        comp = row.get("auth_comp_id") or row.get("label_comp_id") or ""
                        if row.get("group_PDB") == "HETATM" and comp.upper() != "MSE":
                            continue
                        asym = row.get("auth_asym_id") or row.get("label_asym_id") or ""
                        atom = row.get("auth_atom_id") or row.get("label_atom_id") or ""
                        if asym != chain or atom != "CA":
                            continue
                        if row.get("label_alt_id", ".") not in (".", "A", "?"):
                            continue
                        seq_id = row.get("auth_seq_id") or row.get("label_seq_id") or ""
                        ins = row.get("pdbx_PDB_ins_code", ".")
                        rkey = (seq_id, ins)
                        if rkey in seen:
                            continue
                        seen.add(rkey)
                        residues.append({
                            "res_id": seq_id + ("" if ins in (".", "?", "") else ins),
                            "resname": comp,
                            "coord": np.array([safe_float(row["Cartn_x"]), safe_float(row["Cartn_y"]), safe_float(row["Cartn_z"])]),
                            "bfactor": safe_float(row.get("B_iso_or_equiv", "0"), 0.0),
                        })
    else:
        with path.open("r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("ENDMDL"):
                    break
                if not (line.startswith("ATOM  ") or (line.startswith("HETATM") and line[17:20].strip() == "MSE")):
                    continue
                if line[12:16].strip() != "CA" or line[21].strip() != chain:
                    continue
                if line[16] not in (" ", "A"):
                    continue
                rkey = (line[22:26].strip(), line[26].strip())
                if rkey in seen:
                    continue
                seen.add(rkey)
                residues.append({
                    "res_id": rkey[0] + rkey[1],
                    "resname": line[17:20].strip(),
                    "coord": np.array([safe_float(line[30:38]), safe_float(line[38:46]), safe_float(line[46:54])]),
                    "bfactor": safe_float(line[60:66], 0.0),
                })
    if not residues:
        raise ValueError(f"no protein CA residues for chain {chain} in {path}")
    seq = "".join(AA3_TO_1.get(r["resname"].upper(), "X") for r in residues)
    return seq, residues


def rms(x: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.sum(x * x, axis=1))))


def fit(x: np.ndarray, y: np.ndarray):
    xc = x - x.mean(0)
    yc = y - y.mean(0)
    u, _, vt = np.linalg.svd(yc.T @ xc)
    d = np.eye(3)
    d[-1, -1] = 1.0 if np.linalg.det(u @ vt) >= 0 else -1.0
    rot = u @ d @ vt
    return rot, x.mean(0) - y.mean(0) @ rot


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("ref", "target", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--alignment-mode", choices=["anchor", "direct"], default="anchor")
    p.add_argument("--anchor", type=Path, default=scan.ANCHOR)
    p.add_argument("--ref-chain", default="A")
    p.add_argument("--target-chain", default="A")
    p.add_argument("--predicted", action="store_true", help="shorthand for --ref-predicted and --target-predicted")
    p.add_argument("--ref-predicted", action="store_true", help="filter reference residues by pLDDT >= --min-confidence")
    p.add_argument("--target-predicted", action="store_true", help="filter target residues by pLDDT >= --min-confidence")
    p.add_argument("--min-confidence", type=float, default=70.0)
    a = p.parse_args()

    ref_pred = a.predicted or a.ref_predicted
    tgt_pred = a.predicted or a.target_predicted
    s1, r1 = load_ca(a.ref, a.ref_chain)
    s2, r2 = load_ca(a.target, a.target_chain)

    def is_usable_pair(i1: int, i2: int) -> bool:
        if ref_pred and r1[i1 - 1]["bfactor"] < a.min_confidence:
            return False
        if tgt_pred and r2[i2 - 1]["bfactor"] < a.min_confidence:
            return False
        return True

    if a.alignment_mode == "anchor":
        anchor = scan.read_fasta(a.anchor)[0][1]
        m1, _, _ = scan.align_map(anchor, s1)
        m2, _, _ = scan.align_map(anchor, s2)
        common = sorted(set(m1) & set(m2))
        usable = [i for i in common if is_usable_pair(m1[i], m2[i])]
        regions = {"insertion_candidate": (271, 288), "I_helix": (326, 335), "proximal_loop": (456, 466)}
        core = [i for i in usable if 60 <= i <= 520 and not any(lo <= i <= hi for lo, hi in [(260, 300), (320, 340), (448, 470)])]
        pair_id_pct = None
        if len(core) < 50:
            raise ValueError(f"too few mapped core residues ({len(core)})")
        x = np.array([r1[m1[i] - 1]["coord"] for i in core])
        y = np.array([r2[m2[i] - 1]["coord"] for i in core])
        rot, t = fit(x, y)

        def eval_region(lo: int, hi: int) -> Dict:
            ids = [i for i in usable if lo <= i <= hi]
            dif = np.array([r2[m2[i] - 1]["coord"] for i in ids]) @ rot + t - np.array([r1[m1[i] - 1]["coord"] for i in ids]) if ids else None
            return dict(
                span=[lo, hi], paired_usable=len(ids),
                reference_mapped=sum(i in m1 for i in range(lo, hi + 1)),
                target_mapped=sum(i in m2 for i in range(lo, hi + 1)),
                rmsd_A=round(rms(dif), 3) if ids else None,
            )

        reg_out = {k: eval_region(*v) for k, v in regions.items()}
        mapped_rows = [
            dict(
                index=i, anchor_aa=anchor[i - 1], ref_id=r1[m1[i] - 1]["res_id"], target_id=r2[m2[i] - 1]["res_id"],
                ref_aa=s1[m1[i] - 1], target_aa=s2[m2[i] - 1], usable=i in usable,
                ref_confidence=round(r1[m1[i] - 1]["bfactor"], 2) if ref_pred else None,
                target_confidence=round(r2[m2[i] - 1]["bfactor"], 2) if tgt_pred else None,
                displacement_A=round(float(np.linalg.norm(r2[m2[i] - 1]["coord"] @ rot + t - r1[m1[i] - 1]["coord"])), 3),
            )
            for i in common
        ]
    else:
        # Direct pairwise sequence alignment (avoids cross-family anchor bridge distortion)
        m, ident, _ = scan.align_map(s1, s2)
        pair_id_pct = round(100.0 * ident / len(m), 1) if m else 0.0
        common = sorted(m)
        usable = [i for i in common if is_usable_pair(i, m[i])]
        # Anchor proximal heme-binding loop directly on ref motif [A-Z]F..G.R.C.G
        m_heme = scan.MOTIF.search(s1)
        if not m_heme:
            raise ValueError(f"heme motif not found in reference {a.ref}")
        h_start = m_heme.start() + 1  # 1-based ref index
        regions = {
            "I_K_core": (max(1, h_start - 161), h_start - 31),
            "I_helix": (max(1, h_start - 141), h_start - 106),
            "proximal_loop": (h_start, h_start + 10),
            "L_helix": (h_start + 11, min(len(s1), h_start + 29)),
            "C_term": (h_start + 30, min(len(s1), h_start + 69)),
        }
        ik_lo, ik_hi = regions["I_K_core"]
        core = [i for i in usable if ik_lo <= i <= ik_hi]
        if len(core) < 50:
            raise ValueError(f"too few mapped direct I-K core residues ({len(core)})")
        x = np.array([r1[i - 1]["coord"] for i in core])
        y = np.array([r2[m[i] - 1]["coord"] for i in core])
        rot, t = fit(x, y)

        def eval_region(lo: int, hi: int) -> Dict:
            ids = [i for i in usable if lo <= i <= hi]
            dif = np.array([r2[m[i] - 1]["coord"] for i in ids]) @ rot + t - np.array([r1[i - 1]["coord"] for i in ids]) if ids else None
            return dict(
                span=[lo, hi], paired_usable=len(ids),
                reference_mapped=hi - lo + 1,
                target_mapped=sum(i in m for i in range(lo, hi + 1)),
                rmsd_A=round(rms(dif), 3) if ids else None,
            )

        reg_out = {k: eval_region(*v) for k, v in regions.items()}
        mapped_rows = [
            dict(
                index=i, ref_id=r1[i - 1]["res_id"], target_id=r2[m[i] - 1]["res_id"],
                ref_aa=s1[i - 1], target_aa=s2[m[i] - 1], usable=i in usable,
                ref_confidence=round(r1[i - 1]["bfactor"], 2) if ref_pred else None,
                target_confidence=round(r2[m[i] - 1]["bfactor"], 2) if tgt_pred else None,
                displacement_A=round(float(np.linalg.norm(r2[m[i] - 1]["coord"] @ rot + t - r1[i - 1]["coord"])), 3),
            )
            for i in common
        ]

    result = dict(
        alignment_mode=a.alignment_mode,
        ref_file=a.ref.name,
        target_file=a.target.name,
        ref_sha256=hashlib.sha256(a.ref.read_bytes()).hexdigest(),
        target_sha256=hashlib.sha256(a.target.read_bytes()).hexdigest(),
        ref_chain=a.ref_chain,
        target_chain=a.target_chain,
        ref_predicted_filter=a.min_confidence if ref_pred else None,
        target_predicted_filter=a.min_confidence if tgt_pred else None,
        direct_seq_identity_pct=pair_id_pct,
        core_n=len(core),
        core_rmsd_A=round(rms(y @ rot + t - x), 3),
        regions=reg_out,
        mapped_rows=mapped_rows,
    )
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"[{a.alignment_mode}] {a.ref.name}:{a.ref_chain} vs {a.target.name}:{a.target_chain} | core_n={result['core_n']} | core_RMSD={result['core_rmsd_A']} A | prox_loop={reg_out['proximal_loop']['rmsd_A']} A")


if __name__ == "__main__":
    main()
