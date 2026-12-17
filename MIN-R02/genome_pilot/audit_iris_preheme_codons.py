"""Reproducible NCBI E-utilities nucleotide pre-heme codon and header audit for
Iris CYP736D TSA transcripts (including Iris pseudacorus GKZS01012359.1 / GKZS01012360.1).
Stdlib-only; logs retrieval UTC, HTTP status, nucleotide SHA-256, FASTA header, and exact
33-nt heme-motif coding window across all 5 sampled Iris species.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import re
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
REVCOMP = str.maketrans("ACGTURYSWKMBDHVNacgturyswkmbdhvn", "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn")
HEME_RE = re.compile(r"[A-Z]FG[A-Z]GRR[A-Z]C[A-Z]G")

TARGETS = [
    ("GGPC01011939.1", "Iris domestica", "BcIFS WYV92565.1 exact TSA control"),
    ("GKDR01011500.1", "Iris pallida", "IpCYP736D KAJ6813203.1 exact TSA control"),
    ("GKDS01005134.1", "Iris pallida", "IpCYP736D KAJ6793392.1 exact TSA control"),
    ("GJFB01046870.1", "Iris dichotoma", "Unannotated Iris dichotoma CYP736D (99.81% BcIFS)"),
    ("GIQU01046142.1", "Iris germanica", "Unannotated Iris germanica CYP736D (91.89% BcIFS)"),
    ("GKZS01012359.1", "Iris pseudacorus", "N-term partial (121 aa), same Trinity component DN21936_c0_g1"),
    ("GKZS01012360.1", "Iris pseudacorus", "C-term partial (398 aa), same Trinity component DN21936_c0_g2"),
]


def translate_frame(seq: str) -> str:
    n = len(seq) - (len(seq) % 3)
    return "".join(CODON_TABLE.get(seq[i : i + 3], "X") for i in range(0, n, 3))


def extract_heme_codon_window(nt_seq: str) -> dict[str, str]:
    rc = nt_seq.translate(REVCOMP)[::-1]
    for strand, s in (("+", nt_seq), ("-", rc)):
        for fr in (0, 1, 2):
            aa = translate_frame(s[fr:])
            m = HEME_RE.search(aa)
            if m:
                nt_pos = fr + m.start() * 3
                nt_win = s[nt_pos : nt_pos + 33]
                return {
                    "strand_frame": f"{strand}{fr + 1}",
                    "heme_motif_aa": m.group(0),
                    "heme_motif_nt_33": nt_win,
                    "preheme_codon": nt_win[:3],
                    "preheme_aa": m.group(0)[0],
                }
    return {
        "strand_frame": "NA",
        "heme_motif_aa": "NA",
        "heme_motif_nt_33": "NA",
        "preheme_codon": "NA",
        "preheme_aa": "NA",
    }


def fetch_nuccore_fasta(acc: str) -> tuple[str, str, str, str]:
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text"
    req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        status = str(resp.status)
        raw = resp.read().decode("utf-8").replace("\r\n", "\n")
    lines = [ln.strip() for ln in raw.splitlines() if ln.strip()]
    if not lines or not lines[0].startswith(">"):
        raise ValueError(f"Expected FASTA for {acc}")
    header = lines[0][1:].strip()
    seq = "".join(lines[1:]).upper()
    return status, url, header, seq


def main():
    ap = argparse.ArgumentParser(description="Audit exact pre-heme nucleotide codons across Iris CYP736D TSA transcripts.")
    ap.add_argument("--out-tsv", type=Path, default=REPO / "MIN-R02" / "genome_pilot" / "iris_preheme_codon_audit.tsv")
    args = ap.parse_args()

    utc_now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    rows = []
    for idx, (acc, sp, role) in enumerate(TARGETS):
        if idx > 0:
            time.sleep(0.4)
        status, url, header, seq = fetch_nuccore_fasta(acc)
        win = extract_heme_codon_window(seq)
        rows.append({
            "accession": acc,
            "species": sp,
            "role": role,
            "fetched_utc": utc_now,
            "http_status": status,
            "nt_len": len(seq),
            "nt_sha256_12": hashlib.sha256(seq.encode("ascii")).hexdigest()[:12],
            "fasta_header": header.replace("\t", " "),
            **win,
            "evidence_tier": "H",
        })

    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with args.out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"[DONE] wrote {len(rows)} rows to {args.out_tsv}")
    for r in rows:
        print(f"  {r['accession']} ({r['species']}): len={r['nt_len']} codon={r['preheme_codon']} ({r['preheme_aa']}) motif={r['heme_motif_aa']} hdr={r['fasta_header'][:70]}")


if __name__ == "__main__":
    main()
