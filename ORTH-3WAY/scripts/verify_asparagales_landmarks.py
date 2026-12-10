# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biopython",
# ]
# ///
"""ORTH-3WAY: Verify 12 BcIFS landmarks across Iridaceae (Iris domestica + 2 distinct Iris pallida sequences across 3 GenBank records), Asparagus officinalis hits, and GeCYP93C2 baseline."""

import argparse
import csv
import hashlib
import time
import urllib.request
from pathlib import Path

from Bio.Align import PairwiseAligner, substitution_matrices

BCIFS_LANDMARKS = [
    (222, "L"), (322, "D"), (326, "V"), (327, "F"), (329, "D"), (330, "T"),
    (391, "L"), (394, "V"), (395, "I"), (456, "S"), (464, "C"), (507, "T"),
]

TARGETS = [
    ("BcIFS_WYV92565.1", "WYV92565.1", "NCBI", "Iris domestica", "Iridaceae (Asparagales)", "E2"),
    ("Ip_KAJ6813203.1", "KAJ6813203.1", "NCBI", "Iris pallida", "Iridaceae (Asparagales)", "H"),
    ("Ip_KAJ6793392.1", "KAJ6793392.1", "NCBI", "Iris pallida", "Iridaceae (Asparagales)", "H"),
    ("Ip_KAJ6793393.1", "KAJ6793393.1", "NCBI", "Iris pallida", "Iridaceae (Asparagales)", "H"),
    ("Ao_ONK66679.1", "ONK66679.1", "NCBI", "Asparagus officinalis", "Asparagaceae (Asparagales)", "H"),
    ("Ao_A0A5P1EPE4", "A0A5P1EPE4", "UniProt", "Asparagus officinalis", "Asparagaceae (Asparagales)", "H"),
    ("Ao_XP_020270790.1", "XP_020270790.1", "NCBI", "Asparagus officinalis", "Asparagaceae (Asparagales)", "H"),
    ("GeCYP93C2_Q9SXS3", "Q9SXS3", "UniProt", "Glycyrrhiza echinata", "Fabaceae (Fabales)", "E2"),
]


def load_local_seeds(base_dir: Path) -> dict[str, str]:
    seed_fa = base_dir / "MIN-R01" / "min_r01_curated_seeds.fasta"
    if not seed_fa.is_file():
        return {}
    cur, records = None, {}
    for ln in seed_fa.read_text(encoding="utf-8").splitlines():
        if ln.startswith(">"):
            cur = ln[1:].strip()
            records[cur] = []
        elif cur:
            records[cur].append(ln.strip())
    seqs = {k: "".join(v).upper().rstrip("*") for k, v in records.items()}
    out = {}
    for acc in ("WYV92565.1", "Q9SXS3"):
        key = acc.split(".")[0]
        hit = next((v for k, v in seqs.items() if key in k), None)
        if hit:
            out[acc] = hit
    return out


def fetch_seq(acc: str, db: str, cache_dir: Path, local_seeds: dict[str, str]) -> str:
    if acc in local_seeds:
        return local_seeds[acc]
    cpath = cache_dir / f"{acc}.fasta"
    if not (cpath.is_file() and cpath.stat().st_size > 20):
        cache_dir.mkdir(parents=True, exist_ok=True)
        url = (
            f"https://rest.uniprot.org/uniprotkb/{acc}.fasta"
            if db == "UniProt"
            else f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id={acc}&rettype=fasta&retmode=text"
        )
        req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            txt = resp.read().decode("utf-8").replace("\r\n", "\n")
        if not txt.lstrip().startswith(">"):
            raise RuntimeError(f"Expected FASTA payload for {acc} from {db}, got: {txt[:120]!r}")
        cpath.write_text(txt, encoding="utf-8", newline="\n")
        time.sleep(0.35)
    lines = cpath.read_text(encoding="utf-8").strip().splitlines()
    if not lines or not lines[0].startswith(">"):
        raise RuntimeError(f"Corrupt cached FASTA at {cpath}")
    seq_parts = []
    for ln in lines[1:]:
        if ln.startswith(">"):
            break
        seq_parts.append(ln.strip())
    return "".join(seq_parts).upper().rstrip("*")


def main():
    default_base = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser(description="Verify 12 BcIFS landmarks across Iridaceae, Asparagus officinalis, and GeCYP93C2 baseline.")
    ap.add_argument("--base-dir", type=Path, default=default_base)
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--cache-dir", type=Path, default=None)
    args = ap.parse_args()
    out_dir = args.out_dir or (args.base_dir / "ORTH-3WAY" / "results")
    cache_dir = args.cache_dir or (args.base_dir / "results" / "orth-3way" / "landmark_fastas")
    out_dir.mkdir(parents=True, exist_ok=True)

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5

    local_seeds = load_local_seeds(args.base_dir)
    seqs = {acc: fetch_seq(acc, db, cache_dir, local_seeds) for _, acc, db, _, _, _ in TARGETS}
    bcifs = seqs["WYV92565.1"]

    rows = []
    for label, acc, db, org, clade, tier in TARGETS:
        s = seqs[acc]
        al = aligner.align(bcifs, s)[0]
        a1, a2 = al[0], al[1]
        p1 = p2 = ac = mt = 0
        mp = {}
        for c1, c2 in zip(a1, a2):
            if c1 != "-":
                p1 += 1
            if c2 != "-":
                p2 += 1
            if c1 != "-" and c2 != "-":
                ac += 1
                if c1 == c2:
                    mt += 1
            if c1 != "-":
                mp[p1] = (c1, p2 if c2 != "-" else None, c2)
        pct_id = round(100.0 * mt / ac, 2) if ac else 0.0
        row = {
            "label": label,
            "accession": acc,
            "organism": org,
            "clade": clade,
            "evidence_tier": tier,
            "length": len(s),
            "sha256_12": hashlib.sha256(s.encode("ascii")).hexdigest()[:12],
            "blosum62_id_BcIFS_pct": f"{pct_id:.2f}",
            "aligned_cols": ac,
            "landmarks_conserved_of_12": 0,
        }
        cons = 0
        for pos, expected in BCIFS_LANDMARKS:
            c1, p2v, c2 = mp[pos]
            assert c1 == expected, f"Sanity check failed at BcIFS {pos}: {c1} != {expected}"
            if c2 == expected:
                cons += 1
            row[f"Bc_{expected}{pos}"] = f"{c2}{p2v}" if p2v is not None else "-"
        row["landmarks_conserved_of_12"] = cons
        rows.append(row)
        print(f"[LM] {label:18s} len={len(s):3d} id={pct_id:6.2f}% sha={row['sha256_12']} cons={cons:2d}/12 S456->{row['Bc_S456']} L391->{row['Bc_L391']} V394->{row['Bc_V394']} I395->{row['Bc_I395']}")

    with (out_dir / "asparagales_cyp736d_landmarks.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
