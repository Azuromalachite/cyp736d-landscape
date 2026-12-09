# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biopython",
#     "pyfamsa",
# ]
# ///
"""Package XIII + XVI: Reproducibly build CYP736 neighborhood FASTA/manifests and rice competition/MSA-verified EXXR tables from MIN-R01 and NEXT-E inputs."""

import argparse
import csv
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

import pyfamsa
from Bio import SeqIO


def sha12(s: str) -> str:
    return hashlib.sha256(s.encode("ascii")).hexdigest()[:12]


def infer_subfamily_group(label: str) -> str:
    for p in ("CYP736A", "CYP736B", "CYP736C", "CYP736D", "CYP736E", "CYP93C"):
        if label.startswith(p):
            return p
    return label


def main():
    default_base = Path(__file__).resolve().parents[1]
    ap = argparse.ArgumentParser(description="Build PHASE-V CYP736 neighborhood and rice audit tables.")
    ap.add_argument("--base-dir", type=Path, default=default_base, help="Repo root containing MIN-R01/ and NEXT-E/")
    ap.add_argument("--out-dir", type=Path, default=Path(__file__).resolve().parent)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    # =========================================================================
    # 1. Package XIII: CYP736 neighborhood FASTA + manifest + panel_counts
    # =========================================================================
    min_dir = args.base_dir / "MIN-R01"
    seed_fa = min_dir / "min_r01_curated_seeds.fasta"
    seed_csv = min_dir / "min_r01_seed_manifest.csv"
    snap_json = min_dir / "uniprot_cyp736_250.json"

    seed_meta = {}
    if seed_csv.is_file():
        for r in csv.DictReader(seed_csv.open(encoding="utf-8")):
            if r.get("accession"):
                seed_meta[r["accession"]] = r

    manifest_rows = []
    retained_seqs = {}  # sha -> (acc, seq)
    seen_order = []

    for rec in SeqIO.parse(str(seed_fa), "fasta"):
        seq = str(rec.seq).upper().rstrip("*")
        # Extract accession token cleanly
        parts = rec.id.split("|")
        acc = parts[2] if len(parts) >= 3 and parts[1] in ("sp", "tr") else (parts[1] if len(parts) >= 2 else parts[0])
        meta = seed_meta.get(acc, {})
        org = meta.get("species", "")
        if not org:
            m_org = re.search(r"OS=([^=]+?)\s+OX=", rec.description)
            org = m_org.group(1).strip() if m_org else "unknown"
        lbl = meta.get("cyp_family", parts[0].split("_")[0])
        sh = sha12(seq)
        if sh not in retained_seqs:
            retained_seqs[sh] = (acc, seq)
            seen_order.append(acc)
            manifest_rows.append({
                "accession": acc, "organism": org, "source_label": lbl, "length": len(seq),
                "source": "MIN-R01/min_r01_curated_seeds.fasta", "qc": "curated_seed",
                "representative": acc, "status": "retained",
            })
        else:
            rep = retained_seqs[sh][0]
            manifest_rows.append({
                "accession": acc, "organism": org, "source_label": lbl, "length": len(seq),
                "source": "MIN-R01/min_r01_curated_seeds.fasta", "qc": "curated_seed",
                "representative": rep, "status": "exact_alias",
            })

    snap = json.loads(snap_json.read_text(encoding="utf-8"))["results"]
    heme_re = re.compile(r"[A-Z]F..G.R.C.G")
    exxr_re = re.compile(r"E[A-Z]{2}R")
    for r in snap:
        seq = r["sequence"].upper().rstrip("*")
        if not (450 <= len(seq) <= 600 and re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", seq)):
            continue
        hm = list(heme_re.finditer(seq))
        if len(hm) != 1 or not exxr_re.search(seq):
            continue
        acc = r["accession"]
        org = r.get("organism", "unknown")
        # Extract CYP736 subfamily label from protein_name/gene_names
        txt = f"{r.get('gene_names', '')} {r.get('protein_name', '')}"
        m_sub = re.search(r"CYP736([A-E])", txt, re.I)
        lbl = f"CYP736{m_sub.group(1).upper()}" if m_sub else "CYP736A"
        sh = sha12(seq)
        if sh not in retained_seqs:
            retained_seqs[sh] = (acc, seq)
            seen_order.append(acc)
            manifest_rows.append({
                "accession": acc, "organism": org, "source_label": lbl, "length": len(seq),
                "source": "MIN-R01/uniprot_cyp736_250.json", "qc": "operational_full_length_single_motif",
                "representative": acc, "status": "retained",
            })
        else:
            rep = retained_seqs[sh][0]
            manifest_rows.append({
                "accession": acc, "organism": org, "source_label": lbl, "length": len(seq),
                "source": "MIN-R01/uniprot_cyp736_250.json", "qc": "operational_full_length_single_motif",
                "representative": rep, "status": "exact_alias",
            })

    # Write neighborhood FASTA, manifest, and panel_counts
    by_acc = {acc: seq for acc, seq in retained_seqs.values()}
    with (args.out_dir / "cyp736_neighborhood.fasta").open("w", encoding="utf-8", newline="\n") as f:
        for acc in seen_order:
            seq = by_acc[acc]
            f.write(f">{acc}\n")
            for i in range(0, len(seq), 60):
                f.write(seq[i:i + 60] + "\n")

    with (args.out_dir / "neighborhood_manifest.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(manifest_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(manifest_rows)

    ret_rows = [r for r in manifest_rows if r["status"] == "retained"]
    grp_counts = Counter(infer_subfamily_group(r["source_label"]) for r in ret_rows)
    count_rows = []
    for g in sorted(grp_counts):
        sp_n = len({r["organism"] for r in ret_rows if infer_subfamily_group(r["source_label"]) == g})
        count_rows.append({"source_subfamily_or_label": g, "unique_sequences": grp_counts[g], "species_strings": sp_n})
    with (args.out_dir / "panel_counts.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(count_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(count_rows)

    print(
        f"[XIII] neighborhood: manifest={len(manifest_rows)}, retained={len(ret_rows)}, "
        f"aliases={len(manifest_rows) - len(ret_rows)}, retained_species={len({r['organism'] for r in ret_rows})}"
    )

    # =========================================================================
    # 2. Package XVI: Recompute rice competition ranks & MSA-verify K-helix EXXR across all 9 regex EXXR+8=L hits
    # =========================================================================
    rice_screen_p = args.base_dir / "NEXT-E" / "results" / "rice_cypome_anchor_screen.tsv"
    rice_tsv_p = args.base_dir / "NEXT-E" / "rice_cypome" / "rice_up000059680_pf00067.tsv"
    rrows = list(csv.DictReader(rice_screen_p.open(encoding="utf-8"), delimiter="\t"))
    seq_by_acc = {r["Entry"]: r["Sequence"].upper().rstrip("*") for r in csv.DictReader(rice_tsv_p.open(encoding="utf-8"), delimiter="\t")}

    def comp_rank(col: str, val: float) -> tuple[int, int]:
        hi = sum(1 for r in rrows if float(r[col]) > val)
        ties = sum(1 for r in rrows if float(r[col]) == val)
        return 1 + hi, ties

    # 2a. rice-anchor-ranks.tsv (now explicitly identifies accession A0A0N7KM29)
    tgt = [r for r in rrows if r["accession"] == "A0A0N7KM29"][0]
    rank_rows = []
    for anchor_lbl, col in [("BcIFS", "id_BcIFS"), ("GeCYP93C2", "id_GeCYP93C2"), ("TaCYP71F53", "id_TaCYP71F53")]:
        tv = float(tgt[col])
        rk, ti = comp_rank(col, tv)
        rank_rows.append({
            "accession": "A0A0N7KM29",
            "anchor": anchor_lbl,
            "identity_pct": f"{tv:.2f}",
            "competition_rank_of_204": rk,
            "ties_at_identity": ti,
        })
    with (args.out_dir / "rice-anchor-ranks.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rank_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rank_rows)

    # 2b. MSA-verify K-helix EXXR on all 9 regex EXXR+8=L hits (using GeCYP93C2 & BcIFS as reference frame)
    l_hits = [r for r in rrows if r["EXXR_p8"] == "L"]
    ge_seq = next(seq for acc, seq in retained_seqs.values() if acc == "Q9SXS3")
    bc_seq = next(seq for acc, seq in retained_seqs.values() if acc == "WYV92565.1")

    msa_in = [pyfamsa.Sequence(b"GeCYP93C2", ge_seq.encode("ascii")), pyfamsa.Sequence(b"BcIFS", bc_seq.encode("ascii"))]
    for r in l_hits:
        msa_in.append(pyfamsa.Sequence(r["accession"].encode("ascii"), seq_by_acc[r["accession"]].encode("ascii")))
    aln = {s.id.decode("ascii"): s.sequence.decode("ascii") for s in pyfamsa.Aligner(threads=1).align(msa_in)}
    ge_k = aln["GeCYP93C2"].find("ETFR")
    # Locate exact MSA columns of GeCYP93C2 EXXR+8 (L371) and EXXR+11 (V374)
    ge_ungapped = 0
    col_e = col_p8 = col_p11 = None
    for idx, ch in enumerate(aln["GeCYP93C2"]):
        if idx >= ge_k and ch != "-":
            if ge_ungapped == 0:
                col_e = idx
            elif ge_ungapped == 8:
                col_p8 = idx
            elif ge_ungapped == 11:
                col_p11 = idx
            ge_ungapped += 1

    # Extract Os locus ID to flag duplicate UniProt accessions per locus (e.g. Os04g0180400)
    def os_locus(genes: str) -> str:
        m = re.search(r"Os\d{2}g\d{7}", genes)
        return m.group(0) if m else "unassigned"

    locus_counts = Counter(os_locus(r["genes"]) for r in l_hits)
    lvt_rows = []
    for r in l_hits:
        acc = r["accession"]
        a_seq = aln[acc]
        k_seg = a_seq[col_e:col_e + 4]
        p8_msa = a_seq[col_p8]
        p11_msa = a_seq[col_p11]
        srs6 = r["SRS6_5YLW480"]
        loc = os_locus(r["genes"])
        if k_seg.count("-") >= 3:
            msa_status = "K_helix_EXXR_SRS5_deleted_regex_false_positive_on_Jhelix_ELKR"
            msa_triad = f"--{srs6}"
        else:
            msa_status = "canonical_K_helix_EXXR_verified"
            msa_triad = f"{p8_msa}{p11_msa}{srs6}"

        rk_bc, _ = comp_rank("id_BcIFS", float(r["id_BcIFS"]))
        rk_ge, _ = comp_rank("id_GeCYP93C2", float(r["id_GeCYP93C2"]))
        rk_ta, _ = comp_rank("id_TaCYP71F53", float(r["id_TaCYP71F53"]))
        lvt_rows.append({
            "accession": acc,
            "locus_id": loc,
            "locus_duplicate_in_204": int(locus_counts[loc] > 1),
            "genes": r["genes"],
            "protein_name": r["protein_name"],
            "regex_triad": f"{r['EXXR_p8']}{r['EXXR_p11']}{srs6}",
            "msa_khelix_exxr": k_seg,
            "msa_verified_triad": msa_triad,
            "msa_exxr_status": msa_status,
            "id_BcIFS_pct": f"{float(r['id_BcIFS']):.2f}",
            "rank_BcIFS_of_204": rk_bc,
            "id_GeCYP93C2_pct": f"{float(r['id_GeCYP93C2']):.2f}",
            "rank_GeCYP93C2_of_204": rk_ge,
            "id_TaCYP71F53_pct": f"{float(r['id_TaCYP71F53']):.2f}",
            "rank_TaCYP71F53_of_204": rk_ta,
        })
    with (args.out_dir / "rice-lvt-audit.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(lvt_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(lvt_rows)

    # 2c. rice-candidates.tsv (including Q8GZY1 OsF5HL2 if present in screen)
    cand_accs = ["Q109F2", "A0A0N7KM29", "Q8GZY1", "Q0E225", "A0A5S6R7H5", "Q69WX6", "Q69P73", "Q0JFI2", "Q5VRI5"]
    by_racc = {r["accession"]: r for r in rrows}
    msa_triad_map = {r["accession"]: (r["msa_verified_triad"], r["msa_exxr_status"]) for r in lvt_rows}
    cand_rows = []
    for acc in cand_accs:
        if acc not in by_racc:
            continue
        r = by_racc[acc]
        raw_triad = f"{r['EXXR_p8']}{r['EXXR_p11']}{r['SRS6_5YLW480']}"
        mtriad, mstat = msa_triad_map.get(acc, (raw_triad, "canonical_K_helix_not_L_at_p8"))
        cand_rows.append({
            "accession": acc,
            "locus_id": os_locus(r["genes"]),
            "genes": r["genes"],
            "protein_name": r["protein_name"],
            "regex_triad": raw_triad,
            "msa_verified_triad": mtriad,
            "msa_exxr_status": mstat,
            "id_BcIFS_pct": f"{float(r['id_BcIFS']):.2f}",
            "id_GeCYP93C2_pct": f"{float(r['id_GeCYP93C2']):.2f}",
            "id_TaCYP71F53_pct": f"{float(r['id_TaCYP71F53']):.2f}",
        })
    with (args.out_dir / "rice-candidates.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(cand_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(cand_rows)

    n_true_lvt = sum(1 for r in lvt_rows if r["msa_verified_triad"] == "LVT")
    n_true_l = sum(1 for r in lvt_rows if r["msa_exxr_status"] == "canonical_K_helix_EXXR_verified")
    n_loci_l = len({r["locus_id"] for r in lvt_rows if r["msa_exxr_status"] == "canonical_K_helix_EXXR_verified"})
    print(f"[XVI] MSA-verified rice audit: true_LVT={n_true_lvt}/204, true_EXXR+8=L={n_true_l} accessions ({n_loci_l} unique loci), regex_false_positives={len(lvt_rows) - n_true_l}")


if __name__ == "__main__":
    main()
