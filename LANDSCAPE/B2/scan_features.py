#!/usr/bin/env python3
"""Anchor-mapped feature atlas using pure-Python Gotoh BLOSUM62 global alignment; retain all hits, no activity assignments."""

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parents[2]
ANCHOR = ROOT / "MIN-R02/bcifs_wyv92565.fasta"
MOTIF = re.compile(r"[A-Z]F..G.R.C.G")

_BLOSUM62_20 = "ARNDCQEGHILKMFPSTWYV"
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
_AA_IDX = {ch: i for i, ch in enumerate(_BLOSUM62_20)}
VALID_ALPHABET = set(_BLOSUM62_20) | {"X", "B", "Z", "U", "O", "J"}


def read_fasta(path: Path) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    cur_id = None
    parts: List[str] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_id is not None:
                seq = "".join(parts).upper().rstrip("*")
                if not seq:
                    raise ValueError(f"empty sequence for record: {cur_id}")
                records.append((cur_id, seq))
            cur_id = s[1:].split()[0]
            parts = []
        else:
            if cur_id is None:
                raise ValueError(f"sequence before FASTA header in {path}")
            parts.append(s)
    if cur_id is not None:
        seq = "".join(parts).upper().rstrip("*")
        if not seq:
            raise ValueError(f"empty sequence for record: {cur_id}")
        records.append((cur_id, seq))
    return records


def align_map(a: str, b: str, gap_open: float = -10.0, gap_extend: float = -0.5) -> Tuple[Dict[int, int], int, int]:
    """Full Gotoh affine-gap Needleman-Wunsch global alignment with BLOSUM62."""
    if not a or not b:
        raise ValueError("cannot align empty sequence")
    if (set(a) | set(b)) - VALID_ALPHABET:
        raise ValueError("sequence contains unsupported residues")
    n, m = len(a), len(b)
    NEG = -1e12
    M = [[NEG] * (m + 1) for _ in range(n + 1)]
    X = [[NEG] * (m + 1) for _ in range(n + 1)]
    Y = [[NEG] * (m + 1) for _ in range(n + 1)]
    tM = [[0] * (m + 1) for _ in range(n + 1)]
    tX = [[0] * (m + 1) for _ in range(n + 1)]
    tY = [[0] * (m + 1) for _ in range(n + 1)]

    M[0][0] = 0.0
    for i in range(1, n + 1):
        X[i][0] = gap_open + (i - 1) * gap_extend
        tX[i][0] = 1
    for j in range(1, m + 1):
        Y[0][j] = gap_open + (j - 1) * gap_extend
        tY[0][j] = 2

    a_idx = [_AA_IDX.get(c, -1) for c in a]
    b_idx = [_AA_IDX.get(c, -1) for c in b]

    for i in range(1, n + 1):
        ia = a_idx[i - 1]
        row = _BLOSUM62_ROWS[ia] if ia >= 0 else None
        Mi, Mi1 = M[i], M[i - 1]
        Xi, Xi1 = X[i], X[i - 1]
        Yi, Yi1 = Y[i], Y[i - 1]
        tMi, tXi, tYi = tM[i], tX[i], tY[i]
        for j in range(1, m + 1):
            ib = b_idx[j - 1]
            sc = row[ib] if (row is not None and ib >= 0) else -1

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

            # Gap in b (advance i): from M, X, or Y (full Gotoh)
            x0, x1, x2 = Mi1[j] + gap_open, Xi1[j] + gap_extend, Yi1[j] + gap_open
            if x0 >= x1 and x0 >= x2:
                Xi[j] = x0
                tXi[j] = 0
            elif x1 >= x2:
                Xi[j] = x1
                tXi[j] = 1
            else:
                Xi[j] = x2
                tXi[j] = 2

            # Gap in a (advance j): from M, X, or Y (full Gotoh)
            y0, y1, y2 = Mi[j - 1] + gap_open, Xi[j - 1] + gap_open, Yi[j - 1] + gap_extend
            if y0 >= y1 and y0 >= y2:
                Yi[j] = y0
                tYi[j] = 0
            elif y1 >= y2:
                Yi[j] = y1
                tYi[j] = 1
            else:
                Yi[j] = y2
                tYi[j] = 2

    end_vals = (M[n][m], X[n][m], Y[n][m])
    state = end_vals.index(max(end_vals))
    mapping: Dict[int, int] = {}
    i, j = n, m
    cols = 0
    while i > 0 or j > 0:
        cols += 1
        if state == 0:
            prev = tM[i][j]
            mapping[i] = j
            i -= 1
            j -= 1
            state = prev
        elif state == 1:
            prev = tX[i][j]
            i -= 1
            state = prev
        else:
            prev = tY[i][j]
            j -= 1
            state = prev

    matches = sum(1 for ii, jj in mapping.items() if a[ii - 1] == b[jj - 1])
    return mapping, matches, cols


def mapped_window(seq: str, mapping: Dict[int, int], lo: int, hi: int) -> str:
    return "".join(seq[mapping[i] - 1] if i in mapping else "-" for i in range(lo, hi + 1))


def nearest_mapped_flanks(mapping: Dict[int, int], left_max: int = 270, right_min: int = 289) -> Tuple[int, int]:
    left_cands = [k for k in mapping if k <= left_max]
    right_cands = [k for k in mapping if k >= right_min]
    l_anc = max(left_cands) if left_cands else -1
    r_anc = min(right_cands) if right_cands else -1
    return l_anc, r_anc


def scan(a: str, b: str) -> Dict:
    m, ident, cols = align_map(a, b, -10.0, -0.5)
    m2, _, _ = align_map(a, b, -12.0, -1.0)
    motifs = list(MOTIF.finditer(b))

    l_anc, r_anc = nearest_mapped_flanks(m, 270, 289)
    span = None
    if l_anc > 0 and r_anc > 0 and m[r_anc] > m[l_anc]:
        span = b[m[l_anc] : m[r_anc] - 1]

    landmarks = [222, 330, 456, 464]
    stable = all(m.get(i) is not None and m.get(i) == m2.get(i) for i in landmarks)
    flanks_exact = (m.get(270) is not None and m.get(289) is not None)
    return dict(
        length=len(b),
        identity_columns=round(ident / cols, 4),
        identity_aligned=round(ident / len(m), 4) if m else 0.0,
        identity_shorter=round(ident / min(len(a), len(b)), 4),
        identity_longer=round(ident / max(len(a), len(b)), 4),
        paired_residues=len(m),
        anchor_coverage=round(len(m) / len(a), 4),
        target_coverage=round(len(m) / len(b), 4),
        motif_count=len(motifs),
        motif_hits=";".join(f"{x.start() + 1}:{x.group()}" for x in motifs),
        anchor_222=mapped_window(b, m, 222, 222),
        anchor_330=mapped_window(b, m, 330, 330),
        anchor_456=mapped_window(b, m, 456, 456),
        mapped_326_331=mapped_window(b, m, 326, 331),
        mapped_456_466=mapped_window(b, m, 456, 466),
        mapped_271_288=mapped_window(b, m, 271, 288),
        flank_left_anchor=l_anc if l_anc > 0 else "",
        flank_right_anchor=r_anc if r_anc > 0 else "",
        flanks_exact_270_289=flanks_exact,
        segment_between_flanks=span if span is not None else "",
        segment_length=len(span) if span is not None else "",
        landmark_mapping_stable=stable,
        alignment_method="Gotoh_BLOSUM62_global_open10_extend0.5_vs_open12_extend1",
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--targets", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--anchor", type=Path, default=ANCHOR)
    args = p.parse_args()

    anchor_recs = read_fasta(args.anchor)
    if len(anchor_recs) != 1:
        raise ValueError(f"expected single anchor sequence in {args.anchor}")
    a = anchor_recs[0][1]
    if not (len(a) == 531 and a[221] == "L" and a[329] == "T" and a[455] == "S"):
        raise ValueError("unexpected anchor sequence coordinates (expected 531 aa with L222, T330, S456)")

    seen: Dict[str, Dict] = {}
    rows = []
    ids = set()
    for rid, b in read_fasta(args.targets):
        if rid in ids:
            raise ValueError("duplicate target identifier: " + rid)
        ids.add(rid)
        h = hashlib.sha256(b.encode()).hexdigest()
        if h not in seen:
            try:
                seen[h] = scan(a, b)
            except ValueError as e:
                seen[h] = {"length": len(b), "error": str(e)}
        rows.append(dict(id=rid, sha256=h, **seen[h]))

    if not rows:
        raise ValueError("empty FASTA")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with args.out.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, keys, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    summary_path = args.out.with_name(args.out.stem + ".summary.json") if args.out.suffix.lower() == ".json" else args.out.with_suffix(".json")
    summary_path.write_text(
        json.dumps(
            {
                "target_sha256": hashlib.sha256(args.targets.read_bytes()).hexdigest(),
                "anchor_sha256": hashlib.sha256(a.encode()).hexdigest(),
                "records": len(rows),
                "unique_sequences": len(seen),
                "errors": sum("error" in r for r in rows),
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
        newline="\n",
    )
    print(f"Scanned {len(rows)} records ({len(seen)} unique) -> {args.out}")


if __name__ == "__main__":
    main()
