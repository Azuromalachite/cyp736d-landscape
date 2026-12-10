"""Sequence IO and explicit alignment policies; stdlib-only.

The PROFILE-R01 FASTA policy (first header token, upper-case, trailing stop
stripping, strict ungapped protein alphabet) is preserved. MIN-R02 Gotoh
scoring, traceback ties and legacy output fields are preserved separately.
"""
import hashlib
import re
from dataclasses import dataclass
from typing import Dict, List


def sequence_sha256(sequence: str) -> str:
    """Hash exact sequence bytes; no implicit normalization."""
    return hashlib.sha256(sequence.encode("utf-8")).hexdigest()


def read_fasta(path):
    records = []
    name, parts = None, []
    def save():
        if name is None:
            return
        seq = "".join(parts).upper().rstrip("*")
        if not seq or not re.fullmatch("[ACDEFGHIKLMNPQRSTVWYBXZJUO]+", seq):
            raise ValueError(f"invalid ungapped protein sequence: {name}")
        records.append((name, seq))
    with path.open(encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                save()
                name = line[1:].split()[0]
                parts = []
            elif line:
                if name is None:
                    raise ValueError(f"sequence before header: {path}")
                parts.append(line)
    save()
    if not records or len({r[0] for r in records}) != len(records):
        raise ValueError(f"empty FASTA or duplicate IDs: {path}")
    return records

def write_fasta(path, records):
    with path.open("w", encoding="utf-8", newline="\n") as f:
        for name, seq in records:
            f.write(f">{name}\n{seq}\n")

def file_sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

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



@dataclass(frozen=True)
class AlignmentPolicy:
    backend: str
    matrix: str
    gap_open: float
    gap_extend: float
    terminal_gaps: str
    denominator: str


MIN_R02_RESIDUES = AlignmentPolicy(
    "stdlib_gotoh_legacy", "BLOSUM62_20aa_fallback_minus1", -11, -1,
    "penalized", "ungapped_pairs")
MIN_R02_COLUMNS = AlignmentPolicy(
    "stdlib_gotoh_legacy", "BLOSUM62_20aa_fallback_minus1", -11, -1,
    "penalized", "alignment_columns")


def aligned_metrics(aln1: str, aln2: str) -> dict:
    """Counts and fractions with unambiguous denominators for an existing alignment.

    Empty denominators are None, unlike the historical rounded MIN-R02 output.
    This function does not establish structural or MSA landmark correspondence.
    """
    if len(aln1) != len(aln2):
        raise ValueError("alignment rows have unequal lengths")
    if any(x == y == "-" for x, y in zip(aln1, aln2)):
        raise ValueError("double-gap column")
    pairs = sum(x != "-" and y != "-" for x, y in zip(aln1, aln2))
    matches = sum(x == y and x != "-" for x, y in zip(aln1, aln2))
    n1, n2 = len(aln1.replace("-", "")), len(aln2.replace("-", ""))
    return {
        "matches": matches, "ungapped_pairs": pairs,
        "alignment_columns": len(aln1), "length1": n1, "length2": n2,
        "identity_residues": matches / pairs if pairs else None,
        "identity_columns": matches / len(aln1) if aln1 else None,
        "coverage1": pairs / n1 if n1 else None,
        "coverage2": pairs / n2 if n2 else None,
    }


def align_global(seq1: str, seq2: str, *, policy: AlignmentPolicy) -> dict:
    """Explicit policy interface for the migrated MIN-R02 implementation only."""
    if policy not in (MIN_R02_RESIDUES, MIN_R02_COLUMNS):
        raise ValueError("unsupported policy; Biopython and other policies not migrated")
    if not seq1 or not seq2 or "-" in seq1 or "-" in seq2:
        raise ValueError("nonempty ungapped input sequences required")
    legacy = nw_blosum62(seq1, seq2, policy.gap_open, policy.gap_extend)
    metrics = aligned_metrics(legacy["aln1"], legacy["aln2"])
    key = "identity_residues" if policy.denominator == "ungapped_pairs" else "identity_columns"
    return {"policy": policy, "score": legacy["score"],
            "aln1": legacy["aln1"], "aln2": legacy["aln2"],
            **metrics, "identity": metrics[key]}


def map_aligned_position(reference: str, target: str, position: int):
    """Map a 1-based reference residue through an existing fixed alignment.

    Return (target_position, target_residue), or None for a target deletion.
    Does not choose an alignment or infer an EXXR anchor from a regex.
    """
    aligned_metrics(reference, target)
    if position < 1 or position > len(reference.replace("-", "")):
        raise ValueError("reference position outside sequence")
    i = j = 0
    for x, y in zip(reference, target):
        i += x != "-"
        j += y != "-"
        if x != "-" and i == position:
            return None if y == "-" else (j, y)
    raise AssertionError("unreachable reference position")
