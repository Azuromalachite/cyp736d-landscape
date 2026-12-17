# /// script
# requires-python = ">=3.10"
# dependencies = [
#   "biopython>=1.83",
#   "pyfamsa>=0.5.3",
# ]
# ///
"""Wave 2 Iridaceae unannotated WGS miniprot + pyfamsa CYP736 landmark scanner."""

from __future__ import annotations

import argparse
import csv
import pathlib
import re
import subprocess
import tempfile
import time
from Bio import SeqIO
import pyfamsa

# All 8 direct NCBI GenBank genomic FASTA URLs verified HTTP 200 on 2026-12-17 UTC
PANEL = [
    ("GCA_056904815.1", "Tigridia tuitensis",    "Iridoideae:Tigridieae", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/056/904/815/GCA_056904815.1_ASM5690481v1/GCA_056904815.1_ASM5690481v1_genomic.fna.gz"),
    ("GCA_025631175.1", "Iris virginica",        "Iridoideae:Irideae",    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/025/631/175/GCA_025631175.1_ASM2563117v1/GCA_025631175.1_ASM2563117v1_genomic.fna.gz"),
    ("GCA_056593135.1", "Trimezia candida",      "Iridoideae:Trimezieae", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/056/593/135/GCA_056593135.1_ASM5659313v1/GCA_056593135.1_ASM5659313v1_genomic.fna.gz"),
    ("GCA_051016665.1", "Eleutherine latifolia", "Iridoideae:Tigridieae", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/051/016/665/GCA_051016665.1_ASM5101666v1/GCA_051016665.1_ASM5101666v1_genomic.fna.gz"),
    ("GCA_051253715.1", "Nemastylis tenuis",     "Iridoideae:Tigridieae", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/051/253/715/GCA_051253715.1_ASM5125371v1/GCA_051253715.1_ASM5125371v1_genomic.fna.gz"),
    ("GCA_056523705.1", "Herbertia lahue",       "Iridoideae:Tigridieae", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/056/523/705/GCA_056523705.1_ASM5652370v1/GCA_056523705.1_ASM5652370v1_genomic.fna.gz"),
    ("GCA_966184185.1", "Crocus tommasinianus",  "Crocoideae",            "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/966/184/185/GCA_966184185.1_lsCroTomm1.hap1.1/GCA_966184185.1_lsCroTomm1.hap1.1_genomic.fna.gz"),
    ("GCA_036927545.1", "Iris macrosiphon",      "Iridoideae:Irideae",    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/036/927/545/GCA_036927545.1_lsIriMacr1.0.hap2/GCA_036927545.1_lsIriMacr1.0.hap2_genomic.fna.gz"),
]

QUERY_IDS = [
    "WYV92565.1",          # BcIFS (Step-2 Iris CYP736D)
    "TSA_GGPC01006300.1",  # Iris Step-1 S-L-F paralog
    "ONK66679.1",          # Asparagus Step-1 S456
    "A0A0E3SY51",          # Canonical CYP736 P456 reference
    "Q9SXS3",              # GeCYP93C2 outgroup control
]


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--query-source-fasta", type=pathlib.Path,
                    default=pathlib.Path("MIN-R02/genome_pilot/wave2_iridaceae_wgs/miniprot_queries.faa"),
                    help="FASTA containing the 5 reference query proteins.")
    ap.add_argument("--out-dir", type=pathlib.Path,
                    default=pathlib.Path("MIN-R02/genome_pilot/wave2_iridaceae_wgs"),
                    help="Output directory for manifests, candidate TSVs, and FASTAs.")
    ap.add_argument("--cache-dir", type=pathlib.Path,
                    default=pathlib.Path(tempfile.gettempdir()) / "iridaceae_wgs_cache",
                    help="Temporary scratch directory for downloaded .fna.gz genomes (deleted per genome).")
    ap.add_argument("--threads", type=int, default=20, help="CPU threads for miniprot.")
    return ap.parse_args()


def msa_score_and_landmarks(cand_seq: str, bc_seq: str, onk_seq: str, slf_seq: str, c93_seq: str) -> dict | None:
    clean = re.sub(r"[^A-Za-z]", "", cand_seq.upper())
    if len(clean) < 120:
        return None
    seqs = [
        pyfamsa.Sequence(b"BcIFS", bc_seq.encode()),
        pyfamsa.Sequence(b"ONK", onk_seq.encode()),
        pyfamsa.Sequence(b"IrisSLF", slf_seq.encode()),
        pyfamsa.Sequence(b"GeCYP93C2", c93_seq.encode()),
        pyfamsa.Sequence(b"CAND", clean.encode()),
    ]
    aln = pyfamsa.Aligner(threads=4).align(seqs)
    amap = {s.id.decode(): s.sequence.decode() for s in aln}

    def pid(ref_k: str) -> float:
        a, b = amap[ref_k], amap["CAND"]
        both = sum(1 for x, y in zip(a, b) if x != "-" and y != "-")
        return round(100.0 * sum(1 for x, y in zip(a, b) if x != "-" and y != "-" and x == y) / both, 2) if both else 0.0

    pos_to_col, p = {}, 0
    for idx, ch in enumerate(amap["BcIFS"]):
        if ch != "-":
            p += 1
            pos_to_col[p] = idx
    c_aln = amap["CAND"]
    lm = {k: c_aln[pos_to_col[pos]] for k, pos in [
        ("V326", 326), ("F327", 327), ("D329", 329), ("T330", 330),
        ("L391", 391), ("V394", 394), ("I395", 395),
        ("S456", 456), ("C464", 464), ("T507", 507),
    ]}
    return {
        "bc_pid": pid("BcIFS"),
        "onk_pid": pid("ONK"),
        "slf_pid": pid("IrisSLF"),
        "c93_pid": pid("GeCYP93C2"),
        "clean_len": len(clean),
        **lm,
    }


def main() -> None:
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.cache_dir.mkdir(parents=True, exist_ok=True)

    recs = {r.id: str(r.seq).replace("-", "").replace("*", "") for r in SeqIO.parse(str(args.query_source_fasta), "fasta")}
    query_faa = args.out_dir / "miniprot_queries.faa"
    with query_faa.open("w", encoding="utf-8", newline="\n") as fh:
        for qid in QUERY_IDS:
            fh.write(f">{qid}\n{recs[qid]}\n")

    bc_seq, onk_seq, slf_seq, c93_seq = recs["WYV92565.1"], recs["ONK66679.1"], recs["TSA_GGPC01006300.1"], recs["Q9SXS3"]
    manifest_rows, cand_rows, fasta_entries = [], [], []

    for acc, org, clade, url in PANEL:
        t0 = time.time()
        fna_path = args.cache_dir / f"{acc}_genomic.fna.gz"
        gff_path = args.cache_dir / f"{acc}.miniprot.gff"
        try:
            print(f"[START] {acc} ({org}, {clade})", flush=True)
            subprocess.run(["curl", "-fsSL", "--retry", "3", "-o", str(fna_path), url], check=True)
            dl_s = time.time() - t0
            t1 = time.time()
            cmd = ["miniprot", "-t", str(args.threads), "--gff", "--trans", "--outs=0.7", "-N", "40", str(fna_path), str(query_faa)]
            with gff_path.open("w", encoding="utf-8", newline="\n") as out_fh:
                subprocess.run(cmd, stdout=out_fh, stderr=subprocess.DEVNULL, check=True)
            mp_s = time.time() - t1

            hits, cur_paf, cur_sta = [], None, None
            with gff_path.open("r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if line.startswith("##PAF\t"):
                        cur_paf = line.rstrip("\n").split("\t")[1:]
                        cur_sta = None
                    elif line.startswith("##STA\t"):
                        cur_sta = line.rstrip("\n").split("\t", 1)[1].strip()
                    elif not line.startswith("#") and "\tmRNA\t" in line and cur_sta:
                        cols = line.rstrip("\n").split("\t")
                        attrs = cols[8]
                        m_id = re.search(r"Identity=([0-9.]+)", attrs)
                        m_fs = re.search(r"Frameshift=(\d+)", attrs)
                        m_st = re.search(r"StopCodon=(\d+)", attrs)
                        internal_stops = cur_sta.rstrip("*").count("*")
                        hits.append({
                            "ctg": cols[0], "start": int(cols[3]), "end": int(cols[4]), "strand": cols[6],
                            "query": cur_paf[0] if cur_paf else "?",
                            "mp_id": float(m_id.group(1)) if m_id else 0.0,
                            "frameshifts": int(m_fs.group(1)) if m_fs else cur_sta.count("!"),
                            "stops": int(m_st.group(1)) if m_st else internal_stops,
                            "internal_stops": internal_stops,
                            "sta": cur_sta,
                        })

            hits.sort(key=lambda h: (h["ctg"], h["strand"], h["start"]))
            loci = []
            for h in hits:
                if (
                    loci
                    and loci[-1]["ctg"] == h["ctg"]
                    and loci[-1]["strand"] == h["strand"]
                    and h["start"] <= loci[-1]["end"] + 200
                ):
                    if h["mp_id"] * len(h["sta"]) > loci[-1]["mp_id"] * len(loci[-1]["sta"]):
                        loci[-1] = h
                else:
                    loci.append(h)

            n_cyp736 = n_s456 = n_vf = n_lvi = 0
            best_line, best_score = "none", -1.0
            for idx, h in enumerate(loci, 1):
                sc = msa_score_and_landmarks(h["sta"], bc_seq, onk_seq, slf_seq, c93_seq)
                if not sc:
                    continue
                max_736 = max(sc["bc_pid"], sc["onk_pid"], sc["slf_pid"])
                if max_736 < 48.0 or max_736 <= sc["c93_pid"]:
                    continue
                n_cyp736 += 1
                if sc["S456"] == "S":
                    n_s456 += 1
                if sc["V326"] == "V" and sc["F327"] == "F":
                    n_vf += 1
                if sc["L391"] == "L" and sc["V394"] == "V" and sc["I395"] == "I":
                    n_lvi += 1
                locus_id = f"WGS_{acc}_{idx:02d}"
                motif = f"{sc['V326']}{sc['F327']}|{sc['D329']}{sc['T330']}|{sc['L391']}{sc['V394']}{sc['I395']}|{sc['S456']}{sc['C464']}{sc['T507']}"
                cand_rows.append({
                    "locus_id": locus_id, "accession": acc, "organism": org, "clade": clade,
                    "contig": h["ctg"], "start": h["start"], "end": h["end"], "strand": h["strand"],
                    "best_query": h["query"], "aa_len": sc["clean_len"],
                    "stops": h["stops"], "frameshifts": h["frameshifts"],
                    "bc_pid": sc["bc_pid"], "onk_pid": sc["onk_pid"], "slf_pid": sc["slf_pid"], "c93_pid": sc["c93_pid"],
                    "motif": motif,
                    "V326": sc["V326"], "F327": sc["F327"], "D329": sc["D329"], "T330": sc["T330"],
                    "L391": sc["L391"], "V394": sc["V394"], "I395": sc["I395"],
                    "S456": sc["S456"], "C464": sc["C464"], "T507": sc["T507"],
                    "evidence_tier": "H",
                })
                clean_seq = re.sub(r"[^A-Za-z]", "", h["sta"].upper())
                fasta_entries.append((locus_id, f"{org} ({clade}) {h['ctg']}:{h['start']}-{h['end']}({h['strand']}) bc={sc['bc_pid']}% onk={sc['onk_pid']}% motif={motif}", clean_seq))
                if max_736 > best_score:
                    best_score = max_736
                    best_line = f"{locus_id} (bc={sc['bc_pid']}%, onk={sc['onk_pid']}%, slf={sc['slf_pid']}%, {motif}, len={sc['clean_len']}, stop={h['stops']}, fs={h['frameshifts']})"

            manifest_rows.append({
                "accession": acc, "organism": org, "clade": clade,
                "dl_s": round(dl_s, 1), "mp_s": round(mp_s, 1),
                "raw_loci": len(loci), "cyp736_loci": n_cyp736, "s456_loci": n_s456, "vf_loci": n_vf, "lvi_loci": n_lvi,
                "top_hit": best_line,
            })
            print(f"[DONE dl={dl_s:.1f}s mp={mp_s:.1f}s] {acc} ({org}): raw={len(loci)} cyp736={n_cyp736} S456=S={n_s456} VF={n_vf} LVI={n_lvi}", flush=True)
        finally:
            if fna_path.exists():
                fna_path.unlink()

    if manifest_rows:
        with (args.out_dir / "iridaceae_wgs_manifest.tsv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(manifest_rows[0].keys()), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(manifest_rows)
    if cand_rows:
        with (args.out_dir / "iridaceae_wgs_cyp736_candidates.tsv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(cand_rows[0].keys()), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(cand_rows)
    with (args.out_dir / "iridaceae_wgs_cyp736_candidates.faa").open("w", encoding="utf-8", newline="\n") as fh:
        for lid, desc, seq in fasta_entries:
            fh.write(f">{lid} {desc}\n{seq}\n")


if __name__ == "__main__":
    main()
