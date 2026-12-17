# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biopython",
#     "pyfamsa",
#     "pyhmmer",
# ]
# ///
"""GENOME-R02 Stage 2 pilot: Freesia hybrid cultivar (GIYA01, Crocoideae, Iridaceae) TSA scan
and 4-seed pyfamsa MSA landmark audit.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import pyfamsa
import pyhmmer
from Bio.Align import PairwiseAligner, substitution_matrices

REPO = Path(__file__).resolve().parents[2]

GIYA_ENTRY = (
    "GIYA01",
    "Freesia hybrid cultivar",
    "867926",
    "PRJNA656641",
    "Trinity NOV-2018",
    "Illumina HiSeq",
    "https://sra-download.ncbi.nlm.nih.gov/traces/wgs01/wgs_aux/GI/YA/GIYA01/GIYA01.1.fsa_nt.gz",
)

ORTH3WAY_12_LABELS = {"L222", "D322", "V326", "F327", "D329", "T330", "L391", "V394", "I395", "S456", "C464", "T507"}
LANDMARKS_14 = [
    (117, "F117"), (129, "F129"), (222, "L222"), (322, "D322"),
    (326, "V326"), (327, "F327"), (329, "D329"), (330, "T330"),
    (391, "L391"), (394, "V394"), (395, "I395"), (456, "S456"),
    (464, "C464"), (507, "T507"),
]

CANDIDATE_FIELDS = [
    "tsa_project", "species", "transcript_acc", "frame", "nt_len", "aa_len",
    "starts_M", "met_trimmed", "seq_sha256_12",
    "phmmer_BcIFS_bits", "phmmer_ONK_bits", "phmmer_A12_bits",
    "blosum62_pct_id_BcIFS", "aligned_pairs_BcIFS", "qcov_BcIFS_pct",
    "blosum62_pct_id_ONK66679", "qcov_ONK66679_pct",
    "blosum62_pct_id_CYP736A12", "qcov_CYP736A12_pct",
    "msa_exxr", "msa_exxr_verified", "msa_s456_verified",
    *[f"msa_{lbl}" for _, lbl in LANDMARKS_14],
    "msa_orth12_matched", "msa_orth12_observed",
    "msa_landmarks14_matched", "msa_landmarks14_observed",
    "alignment_policy", "evidence_tier",
]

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


def translate_frame(seq: str) -> str:
    n = len(seq) - (len(seq) % 3)
    ct = CODON_TABLE
    return "".join(ct.get(seq[i : i + 3], "X") for i in range(0, n, 3))


def extract_orfs_from_gz(gz_path: Path, min_aa: int = 120):
    n_tx, orfs, cur_id, chunks = 0, [], None, []
    min_nt = min_aa * 3

    def _emit(tid: str, nt: str):
        if len(nt) < min_nt:
            return
        rc = nt.translate(REVCOMP)[::-1]
        for strand, s in (("+", nt), ("-", rc)):
            for fr in (0, 1, 2):
                aa = translate_frame(s[fr:])
                if len(aa) < min_aa:
                    continue
                for seg in aa.split("*"):
                    if len(seg) >= min_aa:
                        clean = seg.strip("X")
                        if len(clean) >= min_aa:
                            orfs.append((tid, f"{strand}{fr+1}", len(nt), clean))

    with gzip.open(gz_path, "rt", encoding="ascii", errors="replace") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur_id is not None:
                    n_tx += 1
                    _emit(cur_id, "".join(chunks).upper())
                cur_id = ln[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(ln.strip())
        if cur_id is not None:
            n_tx += 1
            _emit(cur_id, "".join(chunks).upper())
    return n_tx, orfs


def fetch_url_bytes(url: str, dst: Path, *, force_download: bool = False) -> tuple[str, str, str, int]:
    """Return (http_status_str, fetch_source, sha256_hex, n_bytes). Logs 'NA' when no live HTTP request occurs."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    if (not force_download) and dst.is_file() and dst.stat().st_size > 1000:
        data = dst.read_bytes()
        if data[:2] != b"\x1f\x8b":
            raise ValueError(f"Cached file {dst} does not start with gzip magic bytes")
        return "NA", "local_gzip_cache", hashlib.sha256(data).hexdigest(), len(data)
    req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
    with urllib.request.urlopen(req, timeout=120) as resp:
        status = str(resp.status)
        data = resp.read()
    if data[:2] != b"\x1f\x8b":
        raise ValueError(f"Downloaded payload from {url} does not start with gzip magic bytes")
    dst.write_bytes(data)
    return status, "live_download", hashlib.sha256(data).hexdigest(), len(data)


def fetch_protein_fasta(url: str, cache_path: Path) -> str:
    if not cache_path.is_file():
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            txt = resp.read().decode("utf-8")
        if not txt.lstrip().startswith(">"):
            raise ValueError(f"Expected FASTA response from {url}")
        cache_path.write_text(txt.replace("\r\n", "\n"), encoding="utf-8", newline="\n")
    lines = cache_path.read_text(encoding="utf-8").splitlines()
    if not any(ln.startswith(">") for ln in lines):
        raise ValueError(f"Invalid cached FASTA {cache_path}")
    return "".join(ln.strip() for ln in lines if ln and not ln.startswith(">")).upper().rstrip("*")


def load_seeds(repo_root: Path, cache_dir: Path) -> dict[str, str]:
    fa = (repo_root / "MIN-R01" / "min_r01_curated_seeds.fasta").read_text(encoding="utf-8")
    cur, recs = None, {}
    for ln in fa.splitlines():
        if ln.startswith(">"):
            cur = ln[1:].strip()
            recs[cur] = []
        elif cur:
            recs[cur].append(ln.strip())
    bcifs = "".join([v for k, v in recs.items() if "WYV92565" in k][0]).upper().rstrip("*")
    return {
        "BcIFS_WYV92565.1": bcifs,
        "IpCYP736D_KAJ6813203.1": fetch_protein_fasta(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=KAJ6813203.1&rettype=fasta&retmode=text",
            cache_dir / "KAJ6813203.1.fasta",
        ),
        "AoCYP736_ONK66679.1": fetch_protein_fasta(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=ONK66679.1&rettype=fasta&retmode=text",
            cache_dir / "ONK66679.1.fasta",
        ),
        "CYP736A12_A0A371G8U6": fetch_protein_fasta(
            "https://rest.uniprot.org/uniprotkb/A0A371G8U6.fasta",
            cache_dir / "A0A371G8U6.fasta",
        ),
    }


def make_global_aligner() -> PairwiseAligner:
    al = PairwiseAligner()
    al.mode = "global"
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -10.0
    al.extend_gap_score = -0.5
    return al


def make_semiglobal_aligner() -> PairwiseAligner:
    al = make_global_aligner()
    al.end_gap_score = 0.0
    return al


def semiglobal_trim_start_met(sg: PairwiseAligner, ref_seq: str, raw_orf: str) -> tuple[str, int, int]:
    """Match run_iris_tsa_local_pilot.py 0-based [-10, +25] start-Met trim window.

    Returns (trimmed_seq, starts_M_flag, met_trimmed_flag).
    """
    aln = sg.align(ref_seq, raw_orf)[0]
    ri, qi = 0, 0
    first_ref, first_q = None, None
    for x, y in zip(aln[0], aln[1]):
        if x != "-" and y != "-":
            first_ref, first_q = ri, qi
            break
        if x != "-":
            ri += 1
        if y != "-":
            qi += 1
    if first_ref is not None and first_ref <= 20 and first_q is not None:
        win_start = max(0, first_q - 10)
        win_end = min(len(raw_orf), first_q + 25)
        m_pos = raw_orf.find("M", win_start, win_end)
        if m_pos != -1:
            return raw_orf[m_pos:], 1, int(m_pos > 0)
    return raw_orf, int(raw_orf.startswith("M")), 0


def global_metrics(aligner: PairwiseAligner, s1: str, s2: str) -> tuple[float, int, float]:
    aln = aligner.align(s1, s2)[0]
    pairs = sum(1 for x, y in zip(aln[0], aln[1]) if x != "-" and y != "-")
    matches = sum(1 for x, y in zip(aln[0], aln[1]) if x == y and x != "-")
    pct_id = round(100.0 * matches / pairs, 2) if pairs else 0.0
    qcov = round(100.0 * pairs / len(s1), 2) if s1 else 0.0
    return pct_id, pairs, qcov


def main():
    ap = argparse.ArgumentParser(description="Run Freesia GIYA01 (Crocoideae, Iridaceae) TSA scan + 4-seed pyfamsa MSA audit.")
    ap.add_argument("--repo-root", type=Path, default=REPO)
    ap.add_argument("--cache-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, default=REPO / "MIN-R02" / "genome_pilot")
    ap.add_argument("--cpus", type=int, default=4)
    ap.add_argument("--bitscore-floor", type=float, default=160.0, help="Pooled phmmer bitscore threshold (matches run_iris_tsa_local_pilot.py 160.0)")
    ap.add_argument("--force-download", action="store_true", help="Re-download GIYA01.1.fsa_nt.gz live to log a fresh HTTP status")
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    seeds = load_seeds(args.repo_root, args.cache_dir)
    bc_seq = seeds["BcIFS_WYV92565.1"]
    onk_seq = seeds["AoCYP736_ONK66679.1"]
    a12_seq = seeds["CYP736A12_A0A371G8U6"]

    proj, sp, taxid, bp, meth, tech, url = GIYA_ENTRY
    t0 = time.time()
    utc_now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    gz_path = args.cache_dir / f"{proj}.1.fsa_nt.gz"
    http_st, fetch_src, gz_sha, gz_bytes = fetch_url_bytes(url, gz_path, force_download=args.force_download)
    n_tx, orfs = extract_orfs_from_gz(gz_path, min_aa=120)

    alphabet = pyhmmer.easel.Alphabet.amino()
    dig_seqs = [pyhmmer.easel.TextSequence(name=f"{i}".encode("ascii"), sequence=o[3]).digitize(alphabet) for i, o in enumerate(orfs)]
    queries = [pyhmmer.easel.TextSequence(name=k.encode("ascii"), sequence=v).digitize(alphabet) for k, v in seeds.items()]
    hits_by_seed: dict[str, int] = {}
    orf_scores: dict[int, dict[str, float]] = {}
    for top in pyhmmer.hmmer.phmmer(queries, dig_seqs, cpus=args.cpus, E=1e-5):
        qname = top.query.name if isinstance(top.query.name, str) else top.query.name.decode("ascii")
        hits_by_seed[qname] = len(top)
        for hit in top:
            idx = int(hit.name.decode("ascii") if isinstance(hit.name, bytes) else hit.name)
            orf_scores.setdefault(idx, {})[qname] = hit.score

    pool_idxs = [i for i, sc in orf_scores.items() if max(sc.values()) >= args.bitscore_floor]
    sg = make_semiglobal_aligner()
    ga = make_global_aligner()

    trimmed_pool = []
    for i in pool_idxs:
        tid, fr, nt_len, raw_aa = orfs[i]
        trim_aa, starts_m, met_trimmed = semiglobal_trim_start_met(sg, bc_seq, raw_aa)
        trimmed_pool.append((i, tid, fr, nt_len, raw_aa, trim_aa, starts_m, met_trimmed))

    msa_inputs = [pyfamsa.Sequence(k.encode("ascii"), v.encode("ascii")) for k, v in seeds.items()]
    for idx_pos, (_, _, _, _, _, trim_aa, _, _) in enumerate(trimmed_pool):
        msa_inputs.append(pyfamsa.Sequence(f"Q{idx_pos}".encode("ascii"), trim_aa.encode("ascii")))
    msa = pyfamsa.Aligner(threads=args.cpus).align(msa_inputs)
    aligned = {s.id.decode("ascii"): s.sequence.decode("ascii") for s in msa}

    bc_aln = aligned["BcIFS_WYV92565.1"]
    bc_col = {}
    pos = 0
    for c, ch in enumerate(bc_aln):
        if ch != "-":
            pos += 1
            bc_col[pos] = c
    k_exxr_pos = 391 - 8  # E383..R386 in BcIFS
    k_cols = [bc_col[k_exxr_pos + d] for d in range(4)]

    rows_out = []
    n_ge55 = 0
    n_s456 = 0
    for idx_pos, (i, tid, fr, nt_len, raw_aa, trim_aa, starts_m, met_trimmed) in enumerate(trimmed_pool):
        q_aln = aligned[f"Q{idx_pos}"]
        exxr_str = "".join(q_aln[c] for c in k_cols)
        exxr_ok = int(exxr_str[0] == "E" and exxr_str[3] == "R")
        lm = {lbl: q_aln[bc_col[p]] for p, lbl in LANDMARKS_14}
        s456_ok = int(exxr_ok == 1 and lm["C464"] == "C" and lm["S456"] == "S")
        bc_id, bc_pairs, bc_qcov = global_metrics(ga, bc_seq, trim_aa)
        onk_id, _, onk_qcov = global_metrics(ga, onk_seq, trim_aa)
        a12_id, _, a12_qcov = global_metrics(ga, a12_seq, trim_aa)
        if bc_id >= 55.0:
            n_ge55 += 1
        if s456_ok:
            n_s456 += 1
        if bc_id >= 45.0 or onk_id >= 48.0 or a12_id >= 50.0 or s456_ok:
            orth_obs = sum(lm[lbl] != "-" for lbl in ORTH3WAY_12_LABELS)
            orth_mat = sum(lm[lbl] == bc_seq[p - 1] for p, lbl in LANDMARKS_14 if lbl in ORTH3WAY_12_LABELS)
            l14_obs = sum(v != "-" for v in lm.values())
            l14_mat = sum(lm[lbl] == bc_seq[p - 1] for p, lbl in LANDMARKS_14)
            rows_out.append({
                "tsa_project": proj,
                "species": sp,
                "transcript_acc": tid,
                "frame": fr,
                "nt_len": nt_len,
                "aa_len": len(trim_aa),
                "starts_M": starts_m,
                "met_trimmed": met_trimmed,
                "seq_sha256_12": hashlib.sha256(trim_aa.encode("ascii")).hexdigest()[:12],
                "phmmer_BcIFS_bits": round(orf_scores[i].get("BcIFS_WYV92565.1", 0.0), 1),
                "phmmer_ONK_bits": round(orf_scores[i].get("AoCYP736_ONK66679.1", 0.0), 1),
                "phmmer_A12_bits": round(orf_scores[i].get("CYP736A12_A0A371G8U6", 0.0), 1),
                "blosum62_pct_id_BcIFS": bc_id,
                "aligned_pairs_BcIFS": bc_pairs,
                "qcov_BcIFS_pct": bc_qcov,
                "blosum62_pct_id_ONK66679": onk_id,
                "qcov_ONK66679_pct": onk_qcov,
                "blosum62_pct_id_CYP736A12": a12_id,
                "qcov_CYP736A12_pct": a12_qcov,
                "msa_exxr": exxr_str,
                "msa_exxr_verified": exxr_ok,
                "msa_s456_verified": s456_ok,
                **{f"msa_{lbl}": lm[lbl] for _, lbl in LANDMARKS_14},
                "msa_orth12_matched": orth_mat,
                "msa_orth12_observed": orth_obs,
                "msa_landmarks14_matched": l14_mat,
                "msa_landmarks14_observed": l14_obs,
                "alignment_policy": "pyfamsa_4seed_MSA_landmarks; Biopython_global_BLOSUM62_open-10_ext-0.5_penalized_endgaps_matches_over_ungapped",
                "evidence_tier": "H",
            })

    rows_out.sort(key=lambda r: (-r["blosum62_pct_id_BcIFS"], -r["blosum62_pct_id_ONK66679"]))
    elapsed = round(time.time() - t0, 1)

    cand_tsv = args.out_dir / "freesia_giya01_cyp736_candidates_msa.tsv"
    with cand_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=CANDIDATE_FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)

    top_summary = (
        f"{rows_out[0]['transcript_acc']} ({rows_out[0]['blosum62_pct_id_BcIFS']}% BcIFS [qcov {rows_out[0]['qcov_BcIFS_pct']}%], "
        f"{rows_out[0]['blosum62_pct_id_ONK66679']}% ONK, S456={rows_out[0]['msa_S456']}, len={rows_out[0]['aa_len']})"
        if rows_out else "none"
    )
    man_row = {
        "tsa_project": proj,
        "species": sp,
        "taxid": taxid,
        "subfamily": "Crocoideae",
        "organ_source": "Freesia corm unigenes",
        "bioproject": bp,
        "assembly_method": meth,
        "sequencing_tech": tech,
        "url": url,
        "fetched_utc": utc_now,
        "http_status": http_st,
        "fetch_source": fetch_src,
        "gz_bytes": gz_bytes,
        "gz_sha256_12": gz_sha[:12],
        "n_transcripts": n_tx,
        "n_orfs_ge120aa": len(orfs),
        "phmmer_hits_BcIFS_E1e5": hits_by_seed.get("BcIFS_WYV92565.1", 0),
        "phmmer_hits_IpKAJ_E1e5": hits_by_seed.get("IpCYP736D_KAJ6813203.1", 0),
        "phmmer_hits_ONK66679_E1e5": hits_by_seed.get("AoCYP736_ONK66679.1", 0),
        "phmmer_hits_A12_E1e5": hits_by_seed.get("CYP736A12_A0A371G8U6", 0),
        "bitscore_floor": args.bitscore_floor,
        "n_union_ge_bitscore_floor": len(pool_idxs),
        "n_hits_ge55pct_BcIFS": n_ge55,
        "n_msa_verified_S456_EXXR_C464": n_s456,
        "n_audit_candidates": len(rows_out),
        "audit_filter_rule": "BcIFS>=45% OR ONK66679>=48% OR CYP736A12>=50% OR msa_s456_verified==1",
        "runtime_sec": elapsed,
        "top_hit_summary": top_summary,
    }
    man_tsv = args.out_dir / "freesia_giya01_scan_manifest.tsv"
    with man_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(man_row.keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerow(man_row)

    print(f"[DONE in {elapsed}s] GIYA01 tx={n_tx} orfs={len(orfs)} pool={len(pool_idxs)} ge55={n_ge55} S456={n_s456} audit_rows={len(rows_out)}")


if __name__ == "__main__":
    main()
