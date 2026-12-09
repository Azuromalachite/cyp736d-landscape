# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biopython",
# ]
# ///
"""RICE-R02 / RICE-R04: Screen ALL full-length Oryza sativa subsp. japonica (UP000059680) PF00067 CYPs against BcIFS, GeCYP93C2, and TaCYP71F53 using BLOSUM62."""

import argparse
import csv
import json
import re
import subprocess
from pathlib import Path

from Bio.Align import PairwiseAligner, substitution_matrices

DEFAULT_BASE = Path(__file__).resolve().parents[2]


def load_fasta_dict(path: Path):
    seqs, cur = {}, None
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.startswith(">"):
            cur = ln[1:].split()[0]
            seqs[cur] = []
        elif cur:
            seqs[cur].append(ln.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def blosum_pct_id(aligner: PairwiseAligner, s1: str, s2: str) -> float:
    al = aligner.align(s1, s2)[0]
    a1, a2 = al[0], al[1]
    aligned_cols = sum(1 for x, y in zip(a1, a2) if x != "-" and y != "-")
    matches = sum(1 for x, y in zip(a1, a2) if x == y and x != "-")
    return round(100.0 * matches / aligned_cols, 2) if aligned_cols else 0.0


def extract_srs6_5ylw480(aligner: PairwiseAligner, bc_seq: str, target_seq: str) -> str:
    """Align target to BcIFS (T507 = 5YLW 480) via BLOSUM62 and return residue aligned to BcIFS 507."""
    al = aligner.align(bc_seq, target_seq)[0]
    bc_i = 0
    for x, y in zip(al[0], al[1]):
        if x != "-":
            bc_i += 1
            if bc_i == 507:
                return y
    return "-"


def clean_protein_name(name: str, max_len: int = 80) -> str:
    name = " ".join(name.split())
    if len(name) <= max_len:
        return name
    # Trim cleanly before first '(' if main name fits, else word boundary
    main_part = name.split(" (")[0].strip()
    if 10 <= len(main_part) <= max_len:
        return main_part
    return name[:max_len].rsplit(" ", 1)[0]


def main():
    ap = argparse.ArgumentParser(description="Screen all full-length Oryza sativa UP000059680 CYPs against IFS/TaCYP71F53 anchors.")
    ap.add_argument("--base-dir", type=Path, default=DEFAULT_BASE, help="Root repository directory")
    ap.add_argument("--uniprot-tsv", type=Path, default=None, help="Pre-fetched UP000059680 PF00067 TSV")
    ap.add_argument("--ta-json", type=Path, default=None, help="Path to TaCYP71F53.json")
    ap.add_argument("--out-dir", type=Path, default=None, help="Output directory for TSV/JSON results")
    ap.add_argument("--uniprot-tool", type=str, default=None, help="Path to uniprot_tools.py if fetching live")
    args = ap.parse_args()

    base = args.base_dir
    rice_dir = base / "NEXT-E" / "rice_cypome"
    out_dir = args.out_dir or (base / "NEXT-E" / "results")
    rice_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    q = "proteome:UP000059680 AND xref:pfam-PF00067"
    tsv_path = args.uniprot_tsv or (rice_dir / "rice_up000059680_pf00067.tsv")
    if not tsv_path.is_file():
        if not args.uniprot_tool:
            raise FileNotFoundError(f"Missing {tsv_path}; pass --uniprot-tool to stream from UniProt")
        cnt = subprocess.run(["uv", "run", args.uniprot_tool, "count", q], capture_output=True, text=True, encoding="utf-8")
        if cnt.returncode != 0:
            raise RuntimeError(f"UniProt count failed: {cnt.stderr}")
        res = subprocess.run(
            ["uv", "run", args.uniprot_tool, "stream", q, "--format", "tsv", "--fields", "accession,reviewed,gene_names,protein_name,length,sequence"],
            capture_output=True, text=True, encoding="utf-8",
        )
        if res.returncode != 0:
            raise RuntimeError(f"UniProt stream failed: {res.stderr}")
        tsv_path.write_text(res.stdout.replace("\r\n", "\n"), encoding="utf-8")

    rows = list(csv.DictReader(tsv_path.read_text(encoding="utf-8").splitlines(), delimiter="\t"))
    seeds = load_fasta_dict(base / "MIN-R01" / "min_r01_curated_seeds.fasta")
    bc_seq = [v for k, v in seeds.items() if "WYV92565" in k][0]
    ge_seq = [v for k, v in seeds.items() if "Q9SXS3" in k][0]
    ta_path = args.ta_json or (base / "NEXT-E" / "seq_fetch" / "TaCYP71F53.json")
    if not ta_path.is_file():
        raise FileNotFoundError(f"Missing {ta_path}; pass --ta-json")
    ta_seq = json.loads(ta_path.read_text(encoding="utf-8"))[0]["sequence"]

    # Partition all 385 PF00067 records transparently
    full = []
    excl_counts = {"lt450aa": 0, "gt600aa": 0, "full_len_no_heme_regex": 0, "bad_length": 0}
    cyp736_annotated = 0
    for r in rows:
        if re.search(r"(?:CYP|P450)\s*736", (r.get("Gene Names", "") + " " + r.get("Protein names", "")), re.I):
            cyp736_annotated += 1
        try:
            L = int(r["Length"])
        except (ValueError, KeyError):
            excl_counts["bad_length"] += 1
            continue
        if L < 450:
            excl_counts["lt450aa"] += 1
            continue
        if L > 600:
            excl_counts["gt600aa"] += 1
            continue
        if not re.search(r"[A-Z]F..G.R.C.G", r["Sequence"]):
            excl_counts["full_len_no_heme_regex"] += 1
            continue
        full.append(r)

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5

    # Align ALL 204 full-length heme-motif rice CYPs against all 3 anchors (no 4-mer prefilter!)
    exxr_p8_counts, heme_pos1_counts = {}, {}
    all_scored = []
    l_p8_hits = []
    for r in full:
        seq = r["Sequence"]
        mc = re.search(r"([A-Z])F..G.R.C.G", seq)
        p1 = mc.group(1)
        heme_pos1_counts[p1] = heme_pos1_counts.get(p1, 0) + 1
        cys_i = mc.start() + 8
        ex = [m.start() for m in re.finditer(r"E[A-Z]{2}R", seq) if 60 <= (cys_i - m.start()) <= 105]
        e8 = seq[ex[-1] + 8] if (ex and ex[-1] + 8 < len(seq)) else "-"
        e11 = seq[ex[-1] + 11] if (ex and ex[-1] + 11 < len(seq)) else "-"
        exxr_p8_counts[e8] = exxr_p8_counts.get(e8, 0) + 1
        srs6_480 = extract_srs6_5ylw480(aligner, bc_seq, seq)
        rec = {
            "accession": r["Entry"],
            "reviewed": r["Reviewed"],
            "genes": r["Gene Names"],
            "protein_name": clean_protein_name(r["Protein names"]),
            "length": int(r["Length"]),
            "id_BcIFS": blosum_pct_id(aligner, bc_seq, seq),
            "id_GeCYP93C2": blosum_pct_id(aligner, ge_seq, seq),
            "id_TaCYP71F53": blosum_pct_id(aligner, ta_seq, seq),
            "EXXR_p8": e8,
            "EXXR_p11": e11,
            "SRS6_5YLW480": srs6_480,
            "heme_motif_pos1": p1,
        }
        all_scored.append(rec)
        if e8 == "L":
            l_p8_hits.append(rec)

    if not all_scored:
        raise RuntimeError("No full-length rice CYPs scored")

    all_scored.sort(key=lambda x: -max(x["id_BcIFS"], x["id_GeCYP93C2"], x["id_TaCYP71F53"]))
    with (out_dir / "rice_cypome_anchor_screen.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_scored[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(all_scored)

    lvt_hits = [r for r in all_scored if r["EXXR_p8"] == "L" and r["EXXR_p11"] == "V" and r["SRS6_5YLW480"] == "T"]
    lv_hits = [r for r in all_scored if r["EXXR_p8"] == "L" and r["EXXR_p11"] == "V"]

    summary = {
        "proteome": "UP000059680",
        "pf00067_total": len(rows),
        "cyp736_annotated_count": cyp736_annotated,
        "full_length_450_600_heme_motif": len(full),
        "excluded_breakdown": excl_counts,
        "heme_motif_pos1_counts": dict(sorted(heme_pos1_counts.items(), key=lambda x: -x[1])),
        "exxr_p8_counts": dict(sorted(exxr_p8_counts.items(), key=lambda x: -x[1])),
        "exxr_p8_L_count": len(l_p8_hits),
        "exxr_p8_L_hits": l_p8_hits,
        "srs5_L_V_hits": lv_hits,
        "triad_L_V_T_hits": lvt_hits,
        "top5_BcIFS": sorted(all_scored, key=lambda x: -x["id_BcIFS"])[:5],
        "top5_GeCYP93C2": sorted(all_scored, key=lambda x: -x["id_GeCYP93C2"])[:5],
        "top5_TaCYP71F53": sorted(all_scored, key=lambda x: -x["id_TaCYP71F53"])[:5],
    }
    (out_dir / "rice_cypome_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    print(f"Rice UP000059680 PF00067: {len(rows)} total, {len(full)} full-length heme-motif, excluded={excl_counts}, CYP736-annotated={cyp736_annotated}")
    print(f"EXXR+8=L hits: {len(l_p8_hits)} | SRS5 L+V hits: {len(lv_hits)} | Full L-V-T triad hits: {len(lvt_hits)}")
    for h in l_p8_hits:
        print("  EXXR+8=L:", h["accession"], h["genes"][:22], f"Bc={h['id_BcIFS']}% Ge={h['id_GeCYP93C2']}% Ta={h['id_TaCYP71F53']}%",
              f"EXXR+8={h['EXXR_p8']} +11={h['EXXR_p11']} SRS6={h['SRS6_5YLW480']} Heme1={h['heme_motif_pos1']}")
    for aname, col in [("BcIFS", "id_BcIFS"), ("GeCYP93C2", "id_GeCYP93C2"), ("TaCYP71F53", "id_TaCYP71F53")]:
        print(f"Top-3 {aname}:", [(r["accession"], r[col], r["EXXR_p8"], r["EXXR_p11"], r["SRS6_5YLW480"]) for r in summary[f"top5_{aname}"][:3]])


if __name__ == "__main__":
    main()
