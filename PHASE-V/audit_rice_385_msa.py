# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "pyfamsa",
# ]
# ///
"""RICE-R02 denominator closure: pyfamsa MSA audit of ALL 385 Oryza sativa subsp. japonica
(UP000059680) PF00067 CYPs at true K-helix EXXR + SRS5 (EXXR+8, +11, +12) + pre-heme S456 +
axial C464 + SRS6 (BcIFS T507 / 5YLW A480), reconciling the 204 NEXT-E screened entries and
181 previously length/motif-excluded entries, plus a 204-only MSA stability check and a dated
retrieval manifest.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import pyfamsa

REPO = Path(__file__).resolve().parents[1]

UNIPROT_QUERY = "proteome:UP000059680 AND xref:pfam-PF00067"
UNIPROT_URL = (
    "https://rest.uniprot.org/uniprotkb/stream?format=tsv"
    "&fields=accession,reviewed,gene_names,protein_name,length,sequence"
    f"&query={urllib.parse.quote(UNIPROT_QUERY)}"
)
RCSB_5YLW_URL = "https://www.rcsb.org/fasta/entry/5YLW"


def load_fasta_dict(path: Path) -> dict[str, str]:
    seqs, cur = {}, None
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.startswith(">"):
            cur = ln[1:].split()[0]
            seqs[cur] = []
        elif cur:
            seqs[cur].append(ln.strip())
    return {k: "".join(v).upper().rstrip("*") for k, v in seqs.items()}


def fetch_text_cached(url: str, dst: Path, *, force_download: bool = False, expect_prefix: str | None = None) -> tuple[str, str, str, str]:
    """Return (text, http_status, fetch_source, sha256_hex). Logs 'NA' when read from local cache."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    if (not force_download) and dst.is_file():
        raw = dst.read_bytes()
        txt = raw.decode("utf-8").replace("\r\n", "\n")
        if expect_prefix and not txt.lstrip().startswith(expect_prefix):
            raise ValueError(f"Cached file {dst} failed prefix check {expect_prefix!r}")
        return txt, "NA", "local_cache", hashlib.sha256(raw).hexdigest()
    req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
    with urllib.request.urlopen(req, timeout=120) as resp:
        status = str(resp.status)
        raw = resp.read()
    txt = raw.decode("utf-8").replace("\r\n", "\n")
    if expect_prefix and not txt.lstrip().startswith(expect_prefix):
        raise ValueError(f"Response from {url} failed prefix check {expect_prefix!r}")
    out_bytes = txt.encode("utf-8")
    dst.write_bytes(out_bytes)
    return txt, status, "live_download", hashlib.sha256(out_bytes).hexdigest()


def run_pyfamsa_alignment(bc_seq: str, ge_seq: str, seq_5ylw: str, entries: list[tuple[str, str]], threads: int = 4) -> dict[str, str]:
    msa_seqs = [
        pyfamsa.Sequence(b"REF_BcIFS", bc_seq.encode("ascii")),
        pyfamsa.Sequence(b"REF_GeCYP93C2", ge_seq.encode("ascii")),
        pyfamsa.Sequence(b"REF_5YLW", seq_5ylw.encode("ascii")),
    ]
    for acc, seq in entries:
        msa_seqs.append(pyfamsa.Sequence(acc.encode("ascii"), seq.encode("ascii")))
    msa = pyfamsa.Aligner(threads=threads).align(msa_seqs)
    return {s.id.decode("ascii"): s.sequence.decode("ascii") for s in msa}


def residue_columns(aligned_seq: str) -> dict[int, int]:
    col = {}
    pos = 0
    for c, ch in enumerate(aligned_seq):
        if ch != "-":
            pos += 1
            col[pos] = c
    return col


def main():
    ap = argparse.ArgumentParser(description="Audit all 385 Oryza sativa UP000059680 PF00067 CYPs by pyfamsa MSA.")
    ap.add_argument("--repo-root", type=Path, default=REPO)
    ap.add_argument("--uniprot-tsv", type=Path, required=True, help="Local UP000059680 PF00067 TSV (downloaded if --download or --force-download)")
    ap.add_argument("--fasta-5ylw", type=Path, default=None, help="Cache path for RCSB 5YLW FASTA (defaults next to --uniprot-tsv)")
    ap.add_argument("--download", action="store_true", help="Download UniProt TSV / 5YLW FASTA if missing")
    ap.add_argument("--force-download", action="store_true", help="Re-download UniProt TSV and 5YLW FASTA live to log fresh HTTP 200 provenance")
    ap.add_argument("--out-tsv", type=Path, default=REPO / "PHASE-V" / "rice_385_msa_audit.tsv")
    ap.add_argument("--manifest-out", type=Path, default=REPO / "PHASE-V" / "rice_385_retrieval_manifest.tsv")
    args = ap.parse_args()

    utc_now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    if (not args.uniprot_tsv.is_file()) and not (args.download or args.force_download):
        raise FileNotFoundError(f"Missing {args.uniprot_tsv}; pass --download to stream from UniProt")
    uni_txt, uni_http, uni_src, uni_sha = fetch_text_cached(
        UNIPROT_URL, args.uniprot_tsv, force_download=args.force_download, expect_prefix="Entry\t"
    )
    fasta_5ylw_path = args.fasta_5ylw or (args.uniprot_tsv.parent / "5YLW_rcsb.fasta")
    if (not fasta_5ylw_path.is_file()) and not (args.download or args.force_download):
        raise FileNotFoundError(f"Missing {fasta_5ylw_path}; pass --download to fetch 5YLW FASTA from RCSB")
    fa5_txt, fa5_http, fa5_src, fa5_sha = fetch_text_cached(
        RCSB_5YLW_URL, fasta_5ylw_path, force_download=args.force_download, expect_prefix=">"
    )
    seq_5ylw = "".join(ln.strip() for ln in fa5_txt.splitlines() if ln and not ln.startswith(">")).upper().rstrip("*")

    rice_rows = list(csv.DictReader(uni_txt.splitlines(), delimiter="\t"))
    screen_rows = list(csv.DictReader(
        (args.repo_root / "NEXT-E" / "results" / "rice_cypome_anchor_screen.tsv").read_text(encoding="utf-8").splitlines(),
        delimiter="\t",
    ))
    in_screen = {r["accession"] for r in screen_rows}

    seeds = load_fasta_dict(args.repo_root / "MIN-R01" / "min_r01_curated_seeds.fasta")
    bc_seq = [v for k, v in seeds.items() if "WYV92565" in k][0]
    ge_seq = [v for k, v in seeds.items() if "Q9SXS3" in k][0]

    canonical_entries: list[tuple[str, str, dict]] = []
    for r in rice_rows:
        acc = r["Entry"].strip()
        seq = re.sub(r"[^A-Za-z]", "", r["Sequence"].strip().upper())
        length = int(r["Length"])
        if len(seq) != length:
            raise ValueError(f"{acc}: canonicalized sequence length {len(seq)} != UniProt Length {length}")
        canonical_entries.append((acc, seq, r))

    # Full 385-sequence MSA with BcIFS, GeCYP93C2, and 5YLW (CYP76AH1)
    aln_385 = run_pyfamsa_alignment(bc_seq, ge_seq, seq_5ylw, [(a, s) for a, s, _ in canonical_entries])
    bc_col = residue_columns(aln_385["REF_BcIFS"])
    s5_col = residue_columns(aln_385["REF_5YLW"])
    if bc_col[507] != s5_col[480]:
        raise ValueError(
            f"BcIFS T507 col ({bc_col[507]}) != 5YLW A480 col ({s5_col[480]}) in 385-sequence MSA"
        )

    # 204-only MSA stability check (ensure short fragments do not perturb 204-entry calls)
    entries_204 = [(a, s) for a, s, _ in canonical_entries if a in in_screen]
    aln_204 = run_pyfamsa_alignment(bc_seq, ge_seq, seq_5ylw, entries_204)
    bc_col_204 = residue_columns(aln_204["REF_BcIFS"])
    s5_col_204 = residue_columns(aln_204["REF_5YLW"])
    if bc_col_204[507] != s5_col_204[480]:
        raise ValueError(
            f"BcIFS T507 col ({bc_col_204[507]}) != 5YLW A480 col ({s5_col_204[480]}) in 204-sequence MSA"
        )

    exxr_e_pos = 391 - 8  # BcIFS E383-S384-L385-R386
    heme_re = re.compile(r"[A-Z]F[A-Z]{2}G[A-Z]R[A-Z]C[A-Z]G")
    exxr_re = re.compile(r"E[A-Z]{2}R")

    out_rows = []
    n_204_exxr8_match = 0
    n_204_srs6_match = 0
    for acc, seq, r in canonical_entries:
        length = len(seq)
        was_in_204 = int(acc in in_screen)
        n_heme = len(heme_re.findall(seq))
        n_exxr = len(exxr_re.findall(seq))
        nonstd = bool(re.search(r"[^ACDEFGHIKLMNPQRSTVWY]", seq))
        reasons = []
        if length < 450:
            reasons.append("len_lt_450")
        elif length > 600:
            reasons.append("len_gt_600")
        if nonstd:
            reasons.append("nonstandard_aa")
        if n_heme != 1:
            reasons.append(f"heme_regex_{n_heme}")
        if n_exxr == 0:
            reasons.append("no_exxr_regex")
        if bool(reasons) != (not was_in_204):
            raise ValueError(f"Partition mismatch on {acc}: was_in_204={was_in_204} reasons={reasons}")

        q_aln = aln_385[acc]
        exxr_msa = "".join(q_aln[bc_col[exxr_e_pos + d]] for d in range(4))
        exxr_ok = int(exxr_msa[0] == "E" and exxr_msa[3] == "R")
        k_region = "".join(q_aln[bc_col[p]] for p in range(exxr_e_pos, 396))
        k_gap_frac = round(k_region.count("-") / len(k_region), 3)

        r391 = q_aln[bc_col[391]]
        r394 = q_aln[bc_col[394]]
        r395 = q_aln[bc_col[395]]
        r456 = q_aln[bc_col[456]]
        r464 = q_aln[bc_col[464]]
        r507 = q_aln[bc_col[507]]
        triad_eval = int(exxr_ok == 1 and r391 != "-" and r394 != "-" and r507 != "-")
        l_at_8 = int(exxr_ok == 1 and r391 == "L")
        lvt_exact = int(triad_eval == 1 and r391 == "L" and r394 == "V" and r507 == "T")
        # Require verified K-helix EXXR + axial C464=C (matching MIN-R02/genome_pilot convention)
        s_at_456 = int(exxr_ok == 1 and r464 == "C" and r456 == "S")
        c464_s456_any = int(r464 == "C" and r456 == "S")

        if was_in_204:
            q204 = aln_204[acc]
            if q204[bc_col_204[391]] == r391:
                n_204_exxr8_match += 1
            if q204[bc_col_204[507]] == r507:
                n_204_srs6_match += 1

        out_rows.append({
            "accession": acc,
            "reviewed": r["Reviewed"],
            "gene_names": r["Gene Names"].replace("\t", " "),
            "length": length,
            "in_next_e_204": was_in_204,
            "exclusion_reason": "" if was_in_204 else "+".join(reasons),
            "seq_sha256_12": hashlib.sha256(seq.encode("ascii")).hexdigest()[:12],
            "msa_k_exxr": exxr_msa,
            "msa_exxr_verified": exxr_ok,
            "k_to_srs5_gap_frac": k_gap_frac,
            "triad_evaluable": triad_eval,
            "msa_exxr_plus8_L391": r391,
            "msa_exxr_plus11_V394": r394,
            "msa_exxr_plus12_I395": r395,
            "msa_preheme_S456": r456,
            "msa_axial_C464": r464,
            "msa_srs6_T507": r507,
            "verified_exxr_plus8_L": l_at_8,
            "verified_LVT_triad": lvt_exact,
            "verified_preheme_S456": s_at_456,
            "c464_preheme_S456_any": c464_s456_any,
            "evidence_tier": "H",
        })

    out_rows.sort(key=lambda x: (-x["verified_LVT_triad"], -x["verified_exxr_plus8_L"], -x["in_next_e_204"], x["accession"]))
    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with args.out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out_rows)
    out_sha = hashlib.sha256(args.out_tsv.read_bytes()).hexdigest()

    man_row = {
        "fetched_utc": utc_now,
        "uniprot_query": UNIPROT_QUERY,
        "uniprot_url": UNIPROT_URL,
        "uniprot_http_status": uni_http,
        "uniprot_fetch_source": uni_src,
        "uniprot_rows": len(out_rows),
        "uniprot_tsv_sha256_12": uni_sha[:12],
        "rcsb_5ylw_url": RCSB_5YLW_URL,
        "rcsb_5ylw_http_status": fa5_http,
        "rcsb_5ylw_sha256_12": fa5_sha[:12],
        "bcifs_T507_equals_5ylw_A480": 1,
        "stability_204_exxr8_matches": f"{n_204_exxr8_match}/{len(entries_204)}",
        "stability_204_srs6_matches": f"{n_204_srs6_match}/{len(entries_204)}",
        "n_triad_evaluable": sum(r["triad_evaluable"] for r in out_rows),
        "n_verified_LVT_triad": sum(r["verified_LVT_triad"] for r in out_rows),
        "n_verified_exxr_plus8_L": sum(r["verified_exxr_plus8_L"] for r in out_rows),
        "n_verified_preheme_S456_exxr_c464": sum(r["verified_preheme_S456"] for r in out_rows),
        "n_c464_preheme_S456_any": sum(r["c464_preheme_S456_any"] for r in out_rows),
        "output_tsv_sha256_12": out_sha[:12],
    }
    args.manifest_out.parent.mkdir(parents=True, exist_ok=True)
    with args.manifest_out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(man_row.keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerow(man_row)

    print(
        f"[DONE] rice_385_msa_audit.tsv: n={len(out_rows)} "
        f"(in_204={sum(r['in_next_e_204'] for r in out_rows)}, excl_181={sum(not r['in_next_e_204'] for r in out_rows)}) | "
        f"EXXR={sum(r['msa_exxr_verified'] for r in out_rows)} | "
        f"evaluable={man_row['n_triad_evaluable']} | "
        f"EXXR+8=L={man_row['n_verified_exxr_plus8_L']} | "
        f"LVT={man_row['n_verified_LVT_triad']} | "
        f"S456(EXXR+C464)={man_row['n_verified_preheme_S456_exxr_c464']} (any_C464={man_row['n_c464_preheme_S456_any']}) | "
        f"204_stability: exxr8={man_row['stability_204_exxr8_matches']} srs6={man_row['stability_204_srs6_matches']}"
    )


if __name__ == "__main__":
    main()
