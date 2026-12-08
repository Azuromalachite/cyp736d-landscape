"""MIN-R02: Pre-heme motif audit and BLOSUM62 affine-gap pairwise alignment of BcIFS (WYV92565.1).

Pure-Python (stdlib only). Replaces difflib.SequenceMatcher with exact
Needleman-Wunsch affine-gap global alignment using the NCBI BLOSUM62 matrix
(gap_open=-11, gap_extend=-1) to quantify true pairwise sequence identity and
exact insertion coordinates relative to CYP736A paralogs.
"""

import argparse
import json
import pathlib
import re
from typing import Dict, List, Tuple

HERE = pathlib.Path(__file__).resolve().parent
HEME_RE = re.compile(r"(.)F..G.R.C.G")
I_HELIX_RE = re.compile(r"[AG][AGVILM][VILMASTF][DE][TS][TSALIVM]")

# Standard NCBI BLOSUM62 substitution matrix (20 standard amino acids + fallback)
_BLOSUM62_AA = "ARNDCQEGHILKMFPSTWYV"
_BLOSUM62_ROWS = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0],
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3],
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3],
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3],
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2],
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2],
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3],
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3],
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1],
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2],
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1],
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2],
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2],
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0],
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3],
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1],
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4],
]
_AA_IDX = {ch: i for i, ch in enumerate(_BLOSUM62_AA)}


def blosum62_score(a: str, b: str) -> int:
    ia = _AA_IDX.get(a)
    ib = _AA_IDX.get(b)
    if ia is None or ib is None:
        return -1
    return _BLOSUM62_ROWS[ia][ib]


def read_fasta_first(path: pathlib.Path) -> Tuple[str, str]:
    header = ""
    parts: List[str] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith(">"):
            if header:
                break
            header = s[1:]
        else:
            parts.append(s)
    seq = "".join(parts)
    if not seq:
        raise ValueError(f"No sequence parsed from {path}")
    return header, seq


def read_fasta_all(path: pathlib.Path) -> Dict[str, str]:
    seqs: Dict[str, str] = {}
    cur_id = None
    buf: List[str] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_id is not None:
                seqs[cur_id] = "".join(buf)
            cur_id = s[1:].split()[0]
            buf = []
        else:
            buf.append(s)
    if cur_id is not None:
        seqs[cur_id] = "".join(buf)
    return seqs


def nw_blosum62(seq1: str, seq2: str, gap_open: int = -11, gap_extend: int = -1) -> Dict:
    """Needleman-Wunsch global alignment with affine gap penalties and BLOSUM62."""
    n, m = len(seq1), len(seq2)
    NEG = -10**9

    # M[i][j]: aligned; X[i][j]: gap in seq2 (seq1[i-1] vs '-'); Y[i][j]: gap in seq1 ('-' vs seq2[j-1])
    M = [[NEG] * (m + 1) for _ in range(n + 1)]
    X = [[NEG] * (m + 1) for _ in range(n + 1)]
    Y = [[NEG] * (m + 1) for _ in range(n + 1)]
    tM = [[0] * (m + 1) for _ in range(n + 1)]
    tX = [[0] * (m + 1) for _ in range(n + 1)]
    tY = [[0] * (m + 1) for _ in range(n + 1)]

    M[0][0] = 0
    for i in range(1, n + 1):
        X[i][0] = gap_open + (i - 1) * gap_extend
        tX[i][0] = 1
    for j in range(1, m + 1):
        Y[0][j] = gap_open + (j - 1) * gap_extend
        tY[0][j] = 2

    s1_idx = [_AA_IDX.get(c, -1) for c in seq1]
    s2_idx = [_AA_IDX.get(c, -1) for c in seq2]

    for i in range(1, n + 1):
        c1 = s1_idx[i - 1]
        row_b = _BLOSUM62_ROWS[c1] if c1 >= 0 else None
        Mi, Mi1 = M[i], M[i - 1]
        Xi, Xi1 = X[i], X[i - 1]
        Yi, Yi1 = Y[i], Y[i - 1]
        tMi, tXi, tYi = tM[i], tX[i], tY[i]
        for j in range(1, m + 1):
            c2 = s2_idx[j - 1]
            sc = row_b[c2] if (row_b is not None and c2 >= 0) else -1

            # M[i][j]
            v0, v1, v2 = Mi1[j - 1], Xi1[j - 1], Yi1[j - 1]
            if v0 >= v1 and v0 >= v2:
                Mi[j] = v0 + sc
                tMi[j] = 0
            elif v1 >= v2:
                Mi[j] = v1 + sc
                tMi[j] = 1
            else:
                Mi[j] = v2 + sc
                tMi[j] = 2

            # X[i][j] (gap in seq2)
            o_x = Mi1[j] + gap_open
            e_x = Xi1[j] + gap_extend
            if o_x >= e_x:
                Xi[j] = o_x
                tXi[j] = 0
            else:
                Xi[j] = e_x
                tXi[j] = 1

            # Y[i][j] (gap in seq1)
            o_y = Mi[j - 1] + gap_open
            e_y = Yi[j - 1] + gap_extend
            if o_y >= e_y:
                Yi[j] = o_y
                tYi[j] = 0
            else:
                Yi[j] = e_y
                tYi[j] = 2

    # Traceback
    end_vals = (M[n][m], X[n][m], Y[n][m])
    state = end_vals.index(max(end_vals))
    best_score = end_vals[state]
    aln1: List[str] = []
    aln2: List[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        if state == 0:
            prev = tM[i][j]
            aln1.append(seq1[i - 1])
            aln2.append(seq2[j - 1])
            i -= 1
            j -= 1
            state = prev
        elif state == 1:
            prev = tX[i][j]
            aln1.append(seq1[i - 1])
            aln2.append("-")
            i -= 1
            state = prev
        else:
            prev = tY[i][j]
            aln1.append("-")
            aln2.append(seq2[j - 1])
            j -= 1
            state = prev

    a1 = "".join(reversed(aln1))
    a2 = "".join(reversed(aln2))
    aligned_cols = sum(1 for x, y in zip(a1, a2) if x != "-" and y != "-")
    matches = sum(1 for x, y in zip(a1, a2) if x == y and x != "-")
    aln_len = len(a1)
    return {
        "score": best_score,
        "aligned_cols": aligned_cols,
        "alignment_len": aln_len,
        "matches": matches,
        "col_identity_pct": round(100.0 * matches / aligned_cols, 1) if aligned_cols else 0.0,
        "global_identity_pct": round(100.0 * matches / aln_len, 1) if aln_len else 0.0,
        "aln1": a1,
        "aln2": a2,
    }


def extract_insertions_in_seq1(aln1: str, aln2: str, min_len: int = 4) -> List[Dict]:
    """Identify contiguous blocks of >= min_len residues present in seq1 and gapped in seq2."""
    inserts = []
    pos1 = 0
    pos2 = 0
    in_gap = False
    start1 = 0
    anchor2 = 0
    buf: List[str] = []
    for c1, c2 in zip(aln1, aln2):
        if c1 != "-":
            pos1 += 1
        if c2 != "-":
            pos2 += 1
        if c1 != "-" and c2 == "-":
            if not in_gap:
                in_gap = True
                start1 = pos1
                anchor2 = pos2
                buf = [c1]
            else:
                buf.append(c1)
        else:
            if in_gap:
                if len(buf) >= min_len:
                    inserts.append({
                        "seq1_start": start1,
                        "seq1_end": start1 + len(buf) - 1,
                        "length": len(buf),
                        "after_seq2_pos": anchor2,
                        "sequence": "".join(buf),
                    })
                in_gap = False
                buf = []
    if in_gap and len(buf) >= min_len:
        inserts.append({
            "seq1_start": start1,
            "seq1_end": start1 + len(buf) - 1,
            "length": len(buf),
            "after_seq2_pos": anchor2,
            "sequence": "".join(buf),
        })
    return inserts


def extract_aligned_slice(aln1: str, aln2: str, start1_1based: int, end1_1based: int) -> Tuple[str, int]:
    """Extract the target sequence segment aligned to 1-based [start1, end1] of seq1 (BcIFS)."""
    pos1 = 0
    pos2 = 0
    out_chars: List[str] = []
    first_pos2 = -1
    for c1, c2 in zip(aln1, aln2):
        if c1 != "-":
            pos1 += 1
        if c2 != "-":
            pos2 += 1
        if start1_1based <= pos1 <= end1_1based:
            if c2 != "-":
                if first_pos2 < 0:
                    first_pos2 = pos2
                out_chars.append(c2)
            else:
                out_chars.append("-")
    return ("".join(out_chars), first_pos2)


# BcIFS (WYV92565.1) I-helix catalytic window: residues 325..333 (EVFMDTLRT; Asp329-Thr330)
BCIFS_I_HELIX_START = 325
BCIFS_I_HELIX_END = 333


def main():
    parser = argparse.ArgumentParser(description="Analyze pre-heme motif rarity and BcIFS BLOSUM62 insertions.")
    parser.add_argument("--bcifs-fasta", type=pathlib.Path, default=HERE / "bcifs_wyv92565.fasta")
    parser.add_argument("--cyp736-json", type=pathlib.Path, default=HERE.parent / "MIN-R01" / "uniprot_cyp736_250.json")
    parser.add_argument("--out-json", type=pathlib.Path, default=HERE / "cyp736_boundary_audit.json")
    args = parser.parse_args()

    _, bc_seq = read_fasta_first(args.bcifs_fasta)
    up_data = json.loads(args.cyp736_json.read_text(encoding="utf-8"))
    entries = up_data["results"] if isinstance(up_data, dict) else up_data

    pre_heme_counts: Dict[str, int] = {}
    motif_matched = 0
    non_pro_outliers = []

    for r in entries:
        seq = r.get("sequence")
        if isinstance(seq, dict):
            seq = seq.get("value", "")
        if not seq:
            continue
        m = HEME_RE.search(seq)
        if not m:
            continue
        motif_matched += 1
        aa = m.group(1)
        pre_heme_counts[aa] = pre_heme_counts.get(aa, 0) + 1
        if aa != "P":
            aln = nw_blosum62(bc_seq, seq)
            acc = r.get("accession") or r.get("primaryAccession")
            org = r.get("organism")
            if isinstance(org, dict):
                org = org.get("scientificName")
            non_pro_outliers.append({
                "accession": acc,
                "pre_heme_res": aa,
                "heme_motif": m.group(0),
                "length": len(seq),
                "blosum62_col_id_pct": aln["col_identity_pct"],
                "blosum62_global_id_pct": aln["global_identity_pct"],
                "organism": org,
                "name": r.get("name", ""),
            })

    # Exact hinge coordinate in BcIFS (1-based)
    plppg_idx = bc_seq.find("PLPPG")
    bc_leader_len = plppg_idx  # residues 1..plppg_idx precede PLPPG (42 aa when PLPPG starts at residue 43)

    # BLOSUM62 pairwise comparison vs. CYP736A12 (A0A371G8U6)
    cyp736a_rec = next((r for r in entries if (r.get("accession") or r.get("primaryAccession")) == "A0A371G8U6"), None)
    if cyp736a_rec is None:
        raise ValueError("Reference CYP736A12 (A0A371G8U6) not found in uniprot_cyp736_250.json")
    cyp736a_seq = cyp736a_rec["sequence"]["value"] if isinstance(cyp736a_rec["sequence"], dict) else cyp736a_rec["sequence"]
    aln_736a = nw_blosum62(bc_seq, cyp736a_seq)
    inserts_736a = extract_insertions_in_seq1(aln_736a["aln1"], aln_736a["aln2"], min_len=4)

    bc_i = bc_seq[BCIFS_I_HELIX_START - 1 : BCIFS_I_HELIX_END]
    bc_i_pos = BCIFS_I_HELIX_START
    a12_i, a12_i_pos = extract_aligned_slice(aln_736a["aln1"], aln_736a["aln2"], BCIFS_I_HELIX_START, BCIFS_I_HELIX_END)

    audit = {
        "bcifs_accession": "WYV92565.1",
        "bcifs_length": len(bc_seq),
        "bcifs_heme_motif": HEME_RE.search(bc_seq).group(0),
        "bcifs_i_helix": {"motif": bc_i, "start_pos": bc_i_pos},
        "bcifs_plppg_start_1based": plppg_idx + 1,
        "bcifs_n_terminal_leader_len": bc_leader_len,
        "uniprot_cyp736_total": len(entries),
        "uniprot_cyp736_motif_matched": motif_matched,
        "pre_heme_residue_counts": dict(sorted(pre_heme_counts.items(), key=lambda x: -x[1])),
        "non_pro_outliers": non_pro_outliers,
        "vs_cyp736a12_A0A371G8U6": {
            "target_length": len(cyp736a_seq),
            "target_i_helix": {"motif": a12_i, "start_pos": a12_i_pos},
            "blosum62_score": aln_736a["score"],
            "blosum62_col_id_pct": aln_736a["col_identity_pct"],
            "blosum62_global_id_pct": aln_736a["global_identity_pct"],
            "bcifs_insertions_ge_4aa": inserts_736a,
        },
    }
    args.out_json.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8", newline="\n")

    print(f"Total UniProt CYP736 entries: {len(entries)} | Motif-matched: {motif_matched}")
    print("Pre-heme residue counts:", audit["pre_heme_residue_counts"])
    for o in non_pro_outliers:
        print(
            f"  Non-Pro: {o['accession']} | aa={o['pre_heme_res']} | {o['heme_motif']} | "
            f"col_id={o['blosum62_col_id_pct']}% | global_id={o['blosum62_global_id_pct']}% | {o['organism']}"
        )
    print(f"BcIFS PLPPG starts at residue {plppg_idx + 1} -> N-terminal leader = {bc_leader_len} aa")
    print(f"BcIFS vs CYP736A12 (A0A371G8U6): col_id={aln_736a['col_identity_pct']}%, global_id={aln_736a['global_identity_pct']}%")
    for ins in inserts_736a:
        print(f"  Insertion BcIFS[{ins['seq1_start']}..{ins['seq1_end']}] (len={ins['length']}): {ins['sequence']}")
    print("Saved:", args.out_json)


if __name__ == "__main__":
    main()
