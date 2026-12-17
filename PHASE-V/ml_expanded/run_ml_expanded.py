# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Build the 261-taxon expanded MAFFT + IQ-TREE 3.1.4 ML/ASR phylogeny (Q.PLANT+I+R7)."""

from __future__ import annotations

import argparse
import csv
import pathlib
import re
import subprocess


def read_fasta(path: pathlib.Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    cur: str | None = None
    buf: list[str] = []
    with path.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                cur = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
        if cur is not None:
            seqs[cur] = "".join(buf)
    return seqs


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--base-fasta", type=pathlib.Path, required=True,
                    help="250-taxon base CYP736 + reference FASTA.")
    ap.add_argument("--wave2-dir", type=pathlib.Path,
                    default=pathlib.Path("MIN-R02/genome_pilot/wave2_iridaceae_wgs"),
                    help="Wave 2 Iridaceae WGS output directory.")
    ap.add_argument("--out-dir", type=pathlib.Path,
                    default=pathlib.Path("PHASE-V/ml_expanded"),
                    help="Output directory for alignment and IQ-TREE2 outputs.")
    ap.add_argument("--iqtree-bin", default="iqtree3", help="IQ-TREE 3 binary name or path (executed with IQ-TREE 3.1.4).")
    ap.add_argument("--threads", type=int, default=24, help="CPU threads for MAFFT and IQ-TREE.")
    ap.add_argument("--seed", type=int, default=20261217, help="Random seed for IQ-TREE.")
    return ap.parse_args()


def main() -> None:
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    seqs = {k: re.sub(r"[^A-Za-z]", "", v.upper()) for k, v in read_fasta(args.base_fasta).items()}
    n_base = len(seqs)

    w2_faa = read_fasta(args.wave2_dir / "iridaceae_wgs_cyp736_candidates.faa")
    w2_meta: dict[str, dict[str, str]] = {}
    with (args.wave2_dir / "iridaceae_wgs_cyp736_candidates.tsv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            w2_meta[row["locus_id"]] = row

    added_w2 = []
    seen_w2_seqs: set[tuple[str, str]] = set()
    for lid, raw_s in w2_faa.items():
        m = w2_meta.get(lid, {})
        s = re.sub(r"[^A-Za-z]", "", raw_s.upper())
        org = m.get("organism", "").replace(" ", "_")
        if len(s) >= 200 and (org, s) not in seen_w2_seqs:
            seen_w2_seqs.add((org, s))
            tag = f"{lid}_{org}"
            seqs[tag] = s
            added_w2.append(tag)

    comb_faa = args.out_dir / "expanded_combined.fasta"
    with comb_faa.open("w", encoding="utf-8", newline="\n") as fh:
        for k, v in seqs.items():
            fh.write(f">{k}\n{v}\n")

    print(f"[INFO] Combined panel: base={n_base} + wave2={len(added_w2)} = {len(seqs)} taxa", flush=True)
    aln_faa = args.out_dir / "expanded_full.aln.fasta"
    with aln_faa.open("w", encoding="utf-8", newline="\n") as out_fh:
        subprocess.run(["mafft", "--auto", "--thread", str(args.threads), str(comb_faa)], stdout=out_fh, check=True)

    prefix = args.out_dir / "ml_expanded"
    subprocess.run([
        args.iqtree_bin, "-s", str(aln_faa),
        "-m", "Q.PLANT+I+R7",
        "-bb", "1000", "-alrt", "1000", "-asr",
        "-nt", str(args.threads), "-seed", str(args.seed),
        "-pre", str(prefix), "-redo",
    ], check=True)


if __name__ == "__main__":
    main()
