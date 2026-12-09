# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biopython",
#     "numpy",
#     "pyfamsa",
# ]
# ///
"""Package XIII + XVI: Crosswalk rice CYP84 paralogs (SHA-256 + BLOSUM62 + indel audit) and build an exploratory rooted Kimura-distance NJ placement tree."""

import argparse
import csv
import hashlib
import time
import urllib.request
from collections import Counter
from pathlib import Path

import numpy as np
import pyfamsa
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Phylo import NewickIO
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor


def sha12(s: str) -> str:
    return hashlib.sha256(s.encode("ascii")).hexdigest()[:12]


def align_blosum62(aligner: PairwiseAligner, s1: str, s2: str) -> tuple[float, int, int, int]:
    """Return (pct_id_on_aligned_cols, aligned_cols, s1_only_cols, s2_only_cols) using BLOSUM62's native X row."""
    al = aligner.align(s1, s2)[0]
    a1, a2 = al[0], al[1]
    ac = mt = g1 = g2 = 0
    for c1, c2 in zip(a1, a2):
        if c1 != "-" and c2 != "-":
            ac += 1
            if c1 == c2 and c1 != "X":
                mt += 1
        elif c1 != "-" and c2 == "-":
            g1 += 1
        elif c1 == "-" and c2 != "-":
            g2 += 1
    pct = round(100.0 * mt / ac, 2) if ac else 0.0
    return pct, ac, g1, g2


def fetch_single_fasta(url: str, cache_path: Path) -> tuple[str, str]:
    if not cache_path.is_file():
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            raw = resp.read().decode("utf-8").replace("\r\n", "\n")
        h, *ls = raw.strip().splitlines()
        if not h.startswith(">") or any(x.startswith(">") for x in ls):
            raise ValueError(f"Expected single FASTA record from {url}")
        cache_path.write_text(raw, encoding="utf-8", newline="\n")
        time.sleep(0.35)
    h, *ls = cache_path.read_text(encoding="utf-8").strip().splitlines()
    return h, "".join(ls).upper().rstrip("*")


def bootstrap_nj(aln_dict: dict[str, str], outgroup_tips: list[str], n_boot: int = 100, seed: int = 42):
    names = list(aln_dict.keys())
    mat = np.array([list(aln_dict[n]) for n in names])
    n_seq, n_col = mat.shape
    rng = np.random.default_rng(seed)
    ctor = DistanceTreeConstructor()

    sat_pairs = 0

    def build_tree(col_idx, count_sat: bool = False):
        nonlocal sat_pairs
        sub = mat[:, col_idx]
        lower = []
        for i in range(n_seq):
            row = []
            for j in range(i + 1):
                if i == j:
                    row.append(0.0)
                else:
                    valid = (sub[i] != "-") & (sub[j] != "-")
                    nv = int(valid.sum())
                    pdist = float((sub[i][valid] != sub[j][valid]).sum() / nv) if nv > 0 else 1.0
                    raw_arg = 1.0 - pdist - 0.2 * pdist * pdist
                    if count_sat and raw_arg <= 0.05:
                        sat_pairs += 1
                    kdist = -np.log(max(raw_arg, 0.05))
                    row.append(round(float(kdist), 6))
            lower.append(row)
        return ctor.nj(DistanceMatrix(names, lower))

    ref_tree = build_tree(np.arange(n_col), count_sat=True)
    ref_tree.root_with_outgroup(*outgroup_tips)

    def clade_splits(tree):
        all_tips = frozenset(t.name for t in tree.get_terminals())
        splits = {}
        for cl in tree.get_nonterminals():
            tips = frozenset(t.name for t in cl.get_terminals())
            if 1 < len(tips) < len(all_tips):
                canon = min(tips, all_tips - tips, key=lambda s: (len(s), sorted(s)))
                splits[cl] = canon
        return splits

    ref_splits = clade_splits(ref_tree)
    boot_counts = Counter()
    for _ in range(n_boot):
        cols = rng.integers(0, n_col, size=n_col)
        bt = build_tree(cols)
        for sp in set(clade_splits(bt).values()):
            boot_counts[sp] += 1

    for cl in ref_tree.get_nonterminals():
        cl.name = None
        cl.confidence = int(round(100.0 * boot_counts[ref_splits[cl]] / n_boot)) if cl in ref_splits else None
    return ref_tree, sat_pairs


def main():
    p = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description="Crosswalk rice CYP84 paralogs and run exploratory Kimura-NJ placement.")
    ap.add_argument("--ref-dir", type=Path, required=True, help="Directory with fetch_reference.py outputs (uses verified_reference.fasta)")
    ap.add_argument("--out-dir", type=Path, default=p)
    ap.add_argument("--n-boot", type=int, default=100)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5

    # Gate strictly on verified_reference.fasta (never auto-promote unverified candidates)
    ver_fa = args.ref_dir / "verified_reference.fasta"
    if not ver_fa.is_file():
        raise FileNotFoundError(f"Missing {ver_fa}; run fetch_reference.py first")
    ref_seqs = {rec.id: str(rec.seq).upper().rstrip("*") for rec in SeqIO.parse(str(ver_fa), "fasta")}

    # 1. Exact rice CYP84 crosswalk (A0A0N7KM29 vs A1IGU8 & XP_015642625.2; Q8GZY1 vs A1IGU9; Q109F2 vs XP_015614553.1)
    extra_cache = args.ref_dir / "extra_crosswalk"
    _, xp_km29 = fetch_single_fasta(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=XP_015642625.2&rettype=fasta&retmode=text",
        extra_cache / "XP_015642625.2.fasta",
    )
    _, a1igu9 = fetch_single_fasta("https://rest.uniprot.org/uniprotkb/A1IGU9.fasta", extra_cache / "A1IGU9.fasta")
    _, xp_109f2 = fetch_single_fasta(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=XP_015614553.1&rettype=fasta&retmode=text",
        extra_cache / "XP_015614553.1.fasta",
    )

    at84 = ref_seqs["Q42600"]
    km29 = ref_seqs["A0A0N7KM29"]
    igu8 = ref_seqs["A1IGU8"]
    gzy1 = ref_seqs["Q8GZY1"]
    q109 = ref_seqs["Q109F2"]
    bcifs = ref_seqs["WYV92565.1"]

    pairs = [
        ("Os06g0349700 / OsF5HL", "A0A0N7KM29", km29, "A1IGU8", igu8,
         "Exact SHA-256 match to Kim et al. 2006 OsF5HL cDNA A1IGU8; both lack the 37-aa K-helix EXXR + SRS5 segment"),
        ("Os06g0349700 / OsF5HL", "A0A0N7KM29", km29, "XP_015642625.2", xp_km29,
         "RefSeq LOW QUALITY PROTEIN (1 internal X) restores the 37-aa K-helix/SRS5 segment (EVLR, +8=L, +11=R -> LRT, not LVT) while omitting the N-terminal extension"),
        ("Os03g0112900 / OsF5HL2", "Q8GZY1", gzy1, "A1IGU9", a1igu9,
         "Exact SHA-256 match between UniProt Q8GZY1 (Os03g0112900) and Kim et al. 2006 OsF5HL2 cDNA A1IGU9"),
        ("Os10g0512400 / CYP84A-like", "Q109F2", q109, "XP_015614553.1", xp_109f2,
         "Exact SHA-256 match to RefSeq XP_015614553.1; global BLOSUM62 vs A0A0N7KM29 consistent with 56.58% ATTED-II local citation"),
    ]
    cw_rows = []
    for loc_name, u_acc, u_seq, c_acc, c_seq, base_note in pairs:
        pct_pair, ac, u_only, c_only = align_blosum62(aligner, u_seq, c_seq)
        id_at, _, _, _ = align_blosum62(aligner, u_seq, at84)
        id_109, _, _, _ = align_blosum62(aligner, u_seq, q109)
        id_bc, _, _, _ = align_blosum62(aligner, u_seq, bcifs)
        exact = int(u_seq == c_seq)
        note = f"{base_note} (uniprot_only_aa={u_only}, compared_only_aa={c_only})"
        cw_rows.append({
            "locus_or_name": loc_name,
            "uniprot_acc": u_acc,
            "uniprot_len": len(u_seq),
            "uniprot_sha256_12": sha12(u_seq),
            "compared_acc": c_acc,
            "compared_len": len(c_seq),
            "compared_sha256_12": sha12(c_seq),
            "exact_sequence_match": exact,
            "aligned_cols": ac,
            "uniprot_only_aa": u_only,
            "compared_only_aa": c_only,
            "blosum62_id_pair_pct": f"{pct_pair:.2f}",
            "id_AtCYP84A1_Q42600_pct": f"{id_at:.2f}",
            "id_Os10g0512400_Q109F2_pct": f"{id_109:.2f}",
            "id_BcIFS_WYV92565_pct": f"{id_bc:.2f}",
            "notes": note,
        })
        print(f"[CYP84 CW] {loc_name:26s} {u_acc} vs {c_acc}: exact={exact} ac={ac} (+{u_only}/-{c_only}) pair={pct_pair:.2f}% | At84A1={id_at:.2f}%")

    with (args.out_dir / "rice_cyp84_crosswalk.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(cw_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(cw_rows)

    # 2. Exploratory rooted Kimura-NJ placement tree (30 tips: 25 verified non-redundant references + 5 CYP736A/B/C/E representatives)
    neigh = {rec.id: str(rec.seq).upper().rstrip("*") for rec in SeqIO.parse(str(p / "cyp736_neighborhood.fasta"), "fasta")}
    phylo = {
        "CYP736D_E2_BcIFS_WYV92565": ref_seqs["WYV92565.1"],
        "CYP736D_H_Ip_A0AAX6DNM9": ref_seqs["A0AAX6DNM9"],
        "CYP736D_H_Ip_A0AAX6DNI0": ref_seqs["A0AAX6DNI0"],
        "CYP736A107_E2_Sa_AHN09742": neigh["AHN09742.1"],
        "CYP736A167_E2_Salb_A0A142I6X1": neigh["A0A142I6X1"],
        "CYP736B_H_Pg_A0A0G7ZNR6": neigh["A0A0G7ZNR6"],
        "CYP736C_H_Pg_A0A0G7ZNT1": neigh["A0A0G7ZNT1"],
        "CYP736E_H_Tc_A0A291FAV4": neigh["A0A291FAV4"],
        "CYP93C2_E2_Ge_Q9SXS3": ref_seqs["Q9SXS3"],
        "CYP93C20_E2_Mt_A0A072UMR6": ref_seqs["A0A072UMR6"],
        "CYP93G1_E2_Os_Q0JFI2": ref_seqs["Q0JFI2"],
        "CYP93G2_E2_Os_Q5VRI5": ref_seqs["Q5VRI5"],
        "CYP71F53_E2_Ta_A0A3B6N0J1": ref_seqs["A0A3B6N0J1"],
        "CYP84A1_E2_At_Q42600": ref_seqs["Q42600"],
        "CYP84A_H_OsF5HL_A0A0N7KM29": ref_seqs["A0A0N7KM29"],
        "CYP84A_H_OsF5HL2_Q8GZY1": ref_seqs["Q8GZY1"],
        "CYP84A_H_Os10g_Q109F2": ref_seqs["Q109F2"],
        "Os_H_anchor_Q0E225": ref_seqs["Q0E225"],
        "Os_H_anchor_A0A5S6R7H5": ref_seqs["A0A5S6R7H5"],
        "Os_H_anchor_Q69WX6": ref_seqs["Q69WX6"],
        "Os_H_anchor_Q69P73": ref_seqs["Q69P73"],
        "CYP92A6_H_Psat_AAG44132": ref_seqs["AAG44132.1"],
        "CYP71AZ1_E2_Am_D2CGS0": ref_seqs["D2CGS0"],
        "CYP71AZ6_E2_Past_A0A2Z5D852": ref_seqs["A0A2Z5D852"],
        "CYP82C2_E2_At_O49394": ref_seqs["O49394"],
        "CYP82C4_E2_At_Q9SZ46": ref_seqs["Q9SZ46"],
        "CYP82D1_E2_Sb_A0A286RS91": ref_seqs["A0A286RS91"],
        "CYP706X_E2_Eb_ANC70233": ref_seqs["ANC70233.1"],
        "OUT_CYP85A1_E2_Sl_Q43147": ref_seqs["Q43147"],
        "OUT_CYP72A1_E2_Cr_Q05047": ref_seqs["Q05047"],
    }
    pseqs = [pyfamsa.Sequence(k.encode("ascii"), v.encode("ascii")) for k, v in phylo.items()]
    msa_out = pyfamsa.Aligner(threads=1).align(pseqs)
    aln = {s.id.decode("ascii"): s.sequence.decode("ascii") for s in msa_out}
    with (args.out_dir / "rice_cyp84_placement_msa.fasta").open("w", encoding="utf-8", newline="\n") as f:
        for k, v in aln.items():
            f.write(f">{k}\n{v}\n")

    outgroups = ["OUT_CYP85A1_E2_Sl_Q43147", "OUT_CYP72A1_E2_Cr_Q05047"]
    tree, sat_pairs = bootstrap_nj(aln, outgroup_tips=outgroups, n_boot=args.n_boot, seed=42)
    nwk_name = f"rice_cyp84_placement_nj_boot{args.n_boot}.nwk"
    with (args.out_dir / nwk_name).open("w", encoding="utf-8", newline="\n") as f:
        NewickIO.write([tree], f)

    clades = []
    for cl in tree.get_nonterminals():
        tips = sorted(t.name for t in cl.get_terminals())
        if 2 <= len(tips) <= len(phylo) - 2 and cl.confidence is not None:
            clades.append({
                "rooting": "rooted_on_CYP85A1_CYP72A1_nonCYP71_outgroups",
                "algorithm": "Kimura_distance_NJ_exploratory",
                "bootstrap_pct": cl.confidence,
                "n_tips": len(tips),
                "contains_A0A0N7KM29": int("CYP84A_H_OsF5HL_A0A0N7KM29" in tips),
                "contains_BcIFS": int("CYP736D_E2_BcIFS_WYV92565" in tips),
                "tips": ";".join(tips),
            })
    clades.sort(key=lambda r: (-r["contains_A0A0N7KM29"], r["n_tips"]))
    with (args.out_dir / "rice_cyp84_placement_clades.tsv").open("w", encoding="utf-8", newline="\n") as f:
        w = csv.DictWriter(f, fieldnames=list(clades[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(clades)

    print(f"[NJ PLACEMENT] Built {len(phylo)}-tip {args.n_boot}-bootstrap rooted Kimura-NJ ({nwk_name}, MSA {len(next(iter(aln.values())))} cols, Kimura_saturated_pairs={sat_pairs})")


if __name__ == "__main__":
    main()
