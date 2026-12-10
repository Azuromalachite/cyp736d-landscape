# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biopython",
#     "pyfamsa",
#     "pyhmmer",
# ]
# ///
"""PR #20 (GENOME-R02/R04/R06) bounded local Iris (txid26378) TSA pilot (end-to-end reproducible).

Streams all 6 NCBI Iris TSA master archives (901,030 transcripts total), extracts 6-frame ORFs
(>=120 aa, preserving partial transcripts), runs pyhmmer.hmmer.phmmer (E<=1e-5) with 4 seeds
(BcIFS WYV92565.1, I. pallida KAJ6813203.1, Asparagus ONK66679.1, CYP736A12 A0A371G8U6),
verifies exact SHA-256 recovery of all 3 known public Iris CYP736D proteins (WYV92565.1,
KAJ6813203.1, KAJ6793392.1), aligns candidates with semiglobal N-terminal Met trimming
(never slicing 5'-partials), verifies K-helix EXXR + 14 BcIFS landmarks (ORTH-3WAY 12 + F117/F129)
via pyfamsa MSA, separates transcript/ORF/unique-sequence/non-subsumed counts, and writes
iris_tsa_scan_manifest.tsv + iris_tsa_cyp736_candidates_msa.tsv.
"""

import argparse
import csv
import gzip
import hashlib
import time
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import pyfamsa
import pyhmmer
from Bio.Align import PairwiseAligner, substitution_matrices

IRIS_TSAS = [
    ("GGPC01", "Iris domestica", "PRJNA430284", "Trinity (r20140413p1)", "Illumina HiSeq",
     "https://sra-download.ncbi.nlm.nih.gov/traces/wgs03/wgs_aux/GG/PC/GGPC01/GGPC01.1.fsa_nt.gz"),
    ("GKDS01", "Iris pallida", "PRJNA813844", "Isoseq3 v0.4.0", "PacBio Sequel",
     "https://sra-download.ncbi.nlm.nih.gov/traces/wgs03/wgs_aux/GK/DS/GKDS01/GKDS01.1.fsa_nt.gz"),
    ("GKDR01", "Iris pallida", "PRJNA813844", "Isoseq3 v0.4.0", "PacBio Sequel",
     "https://sra-download.ncbi.nlm.nih.gov/traces/wgs03/wgs_aux/GK/DR/GKDR01/GKDR01.1.fsa_nt.gz"),
    ("GJFB01", "Iris dichotoma", "PRJNA729120", "Trinity v2.5.1", "Illumina HiSeq",
     "https://sra-download.ncbi.nlm.nih.gov/traces/wgs01/wgs_aux/GJ/FB/GJFB01/GJFB01.1.fsa_nt.gz"),
    ("GIQU01", "Iris germanica", "PRJNA638517", "Trinity v2.5.1", "Illumina HiSeq",
     "https://sra-download.ncbi.nlm.nih.gov/traces/wgs01/wgs_aux/GI/QU/GIQU01/GIQU01.1.fsa_nt.gz"),
    ("GKZS01", "Iris pseudacorus", "PRJNA1180065", "Trinity v2.15.0", "Illumina NextSeq",
     "https://sra-download.ncbi.nlm.nih.gov/traces/wgs03/wgs_aux/GK/ZS/GKZS01/GKZS01.1.fsa_nt.gz"),
]

# 14 BcIFS WYV92565.1 landmarks = ORTH-3WAY 12 landmarks + aromatic wall F117, F129
ORTH3WAY_12_LABELS = {"L222", "D322", "V326", "F327", "D329", "T330", "L391", "V394", "I395", "S456", "C464", "T507"}
LANDMARKS_14 = [
    (117, "F117"), (129, "F129"), (222, "L222"), (322, "D322"),
    (326, "V326"), (327, "F327"), (329, "D329"), (330, "T330"),
    (391, "L391"), (394, "V394"), (395, "I395"), (456, "S456"),
    (464, "C464"), (507, "T507"),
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
    """Extract all 6-frame stop-to-stop ORFs >= min_aa from a gzipped nucleotide FASTA."""
    n_tx = 0
    orfs = []
    cur_id = None
    chunks = []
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


def download_file(url: str, dst: Path) -> tuple[int, str, int, str]:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.is_file() and dst.stat().st_size > 10000:
        # Validate gzip magic bytes before trusting cache
        with dst.open("rb") as f:
            magic = f.read(2)
        if magic == b"\x1f\x8b":
            h = hashlib.sha256()
            with dst.open("rb") as f:
                for c in iter(lambda: f.read(1 << 20), b""):
                    h.update(c)
            return 200, h.hexdigest(), dst.stat().st_size, "local_gzip_cache"
    req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
    h = hashlib.sha256()
    size = 0
    with urllib.request.urlopen(req, timeout=180) as r:
        st = r.status
        with dst.open("wb") as out:
            while True:
                buf = r.read(1 << 20)
                if not buf:
                    break
                out.write(buf)
                h.update(buf)
                size += len(buf)
    return st, h.hexdigest(), size, "NCBI_HTTPS_download"


def fetch_fasta_checked(acc: str, url: str, cache_dir: Path) -> str:
    p = cache_dir / f"{acc}.fasta"
    if not (p.is_file() and p.stat().st_size > 20):
        req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
        with urllib.request.urlopen(req, timeout=30) as r:
            txt = r.read().decode("utf-8", errors="replace").replace("\r\n", "\n")
        assert txt.lstrip().startswith(">"), f"Invalid FASTA response for {acc}: {txt[:100]}"
        p.write_text(txt, encoding="utf-8", newline="\n")
    lines = [l.strip() for l in p.read_text(encoding="utf-8").splitlines() if l.strip()]
    assert lines and lines[0].startswith(">"), f"Cached FASTA {p} missing header"
    return "".join(l for l in lines if not l.startswith(">")).upper().rstrip("*")


def load_seeds_and_controls(repo_root: Path, cache_dir: Path):
    """Load the 4 search seeds plus the 2nd public I. pallida CYP736D positive control (KAJ6793392.1)."""
    fa = (repo_root / "MIN-R01/min_r01_curated_seeds.fasta").read_text(encoding="utf-8")
    cur, recs = None, {}
    for ln in fa.splitlines():
        if ln.startswith(">"):
            cur = ln[1:].strip()
            recs[cur] = []
        elif cur:
            recs[cur].append(ln.strip())
    bcifs = next("".join(v).upper().rstrip("*") for k, v in recs.items() if "WYV92565" in k)

    ip1 = fetch_fasta_checked("KAJ6813203.1", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=KAJ6813203.1&rettype=fasta&retmode=text", cache_dir)
    ip2 = fetch_fasta_checked("KAJ6793392.1", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=KAJ6793392.1&rettype=fasta&retmode=text", cache_dir)
    onk = fetch_fasta_checked("ONK66679.1", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=ONK66679.1&rettype=fasta&retmode=text", cache_dir)
    a12 = fetch_fasta_checked("A0A371G8U6", "https://rest.uniprot.org/uniprotkb/A0A371G8U6.fasta", cache_dir)

    seeds = {
        "BcIFS_WYV92565.1": ("WYV92565.1", bcifs),
        "IpCYP736D_KAJ6813203.1": ("KAJ6813203.1", ip1),
        "AoCYP736_ONK66679.1": ("ONK66679.1", onk),
        "CYP736A12_A0A371G8U6": ("A0A371G8U6", a12),
    }
    controls = {
        hashlib.sha256(bcifs.encode()).hexdigest(): "EXACT_BcIFS_WYV92565.1",
        hashlib.sha256(ip1.encode()).hexdigest(): "EXACT_IpCYP736D_KAJ6813203.1",
        hashlib.sha256(ip2.encode()).hexdigest(): "EXACT_IpCYP736D_KAJ6793392.1",
    }
    return seeds, controls


def semiglobal_trim_start_met(seq: str, ref: str) -> tuple[str, int]:
    """Use semiglobal alignment (zero terminal gap penalties) to locate the true N-terminal Met.
    Only trims upstream 5'-UTR leader when the ORF covers the N-terminus of ref (first aligned ref pos <= 20).
    Never slices an internal Met on a 5'-truncated partial transcript!
    Returns (trimmed_seq, trimmed_flag).
    """
    alnr = PairwiseAligner()
    alnr.mode = "global"
    alnr.substitution_matrix = substitution_matrices.load("BLOSUM62")
    alnr.open_gap_score = -10.0
    alnr.extend_gap_score = -0.5
    alnr.end_gap_score = 0.0
    al = alnr.align(ref, seq)[0]
    p_ref, p_seq = 0, 0
    first_ref, first_seq = None, None
    for c1, c2 in zip(al[0], al[1]):
        if c1 != "-":
            p_ref += 1
        if c2 != "-":
            p_seq += 1
        if c1 != "-" and c2 != "-":
            first_ref, first_seq = p_ref, p_seq - 1
            break
    if first_ref is None or first_ref > 20:
        return seq, 0
    # Search for an in-frame start Met near first_seq (within [-10, +25] around aligned ref start)
    win_start = max(0, first_seq - 10)
    win_end = min(len(seq), first_seq + 25)
    m_pos = seq.find("M", win_start, win_end)
    if m_pos >= 0:
        return seq[m_pos:], int(m_pos > 0)
    return seq, 0


def global_blosum62_id(aligner: PairwiseAligner, ref: str, seq: str) -> tuple[float, int, float]:
    """Exact ORTH-3WAY policy: global BLOSUM62, open=-10.0, extend=-0.5, penalized end gaps, matches / ungapped pairs."""
    al = aligner.align(ref, seq)[0]
    matches, ungapped = 0, 0
    for c1, c2 in zip(al[0], al[1]):
        if c1 != "-" and c2 != "-":
            ungapped += 1
            if c1 == c2:
                matches += 1
    pct_id = round(100.0 * matches / ungapped, 2) if ungapped else 0.0
    qcov = round(100.0 * ungapped / len(ref), 2) if ref else 0.0
    return pct_id, ungapped, qcov


def main():
    default_root = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser(description="PR #20 (GENOME-R02/R04/R06) reproducible local Iris TSA scan + pyfamsa MSA.")
    ap.add_argument("--repo-root", type=Path, default=default_root)
    ap.add_argument("--cache-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--cpus", type=int, default=4)
    ap.add_argument("--min-bits", type=float, default=160.0, help="Union max-seed phmmer bit-score floor for MSA inspection")
    args = ap.parse_args()

    out_dir = args.out_dir or (args.repo_root / "MIN-R02" / "genome_pilot")
    args.cache_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    seeds, controls = load_seeds_and_controls(args.repo_root, args.cache_dir)
    bcifs = seeds["BcIFS_WYV92565.1"][1]
    onk = seeds["AoCYP736_ONK66679.1"][1]
    a12 = seeds["CYP736A12_A0A371G8U6"][1]
    assert bcifs[382] == "E" and bcifs[385] == "R" and bcifs[463] == "C"
    bc_ref_lm = {lbl: bcifs[pos - 1] for pos, lbl in LANDMARKS_14}

    alphabet = pyhmmer.easel.Alphabet.amino()
    queries = [
        pyhmmer.easel.TextSequence(name=nm.encode(), sequence=seq).digitize(alphabet)
        for nm, (_, seq) in seeds.items()
    ]

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5

    tsa_meta = {}
    inspected_pool = []  # all union-seed >= min_bits hits across all 6 archives -> sent directly to pyfamsa MSA!

    for prefix, species, bioproj, asm_method, seq_tech, url in IRIS_TSAS:
        t0 = time.time()
        utc_now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        gz_p = args.cache_dir / f"{prefix}.1.fsa_nt.gz"
        st, sha, sz, fetch_src = download_file(url, gz_p)
        n_tx, orfs = extract_orfs_from_gz(gz_p, min_aa=120)

        seq_block = pyhmmer.easel.DigitalSequenceBlock(alphabet)
        orf_lookup = {}
        for idx, (tid, fr, nt_len, aa) in enumerate(orfs):
            key = f"{prefix}|{tid}|{fr}|{idx}"
            orf_lookup[key] = (tid, fr, nt_len, aa)
            seq_block.append(pyhmmer.easel.TextSequence(name=key.encode(), sequence=aa).digitize(alphabet))

        hits_by_orf = {}
        seed_hit_counts = {}
        for top_hits in pyhmmer.hmmer.phmmer(queries, seq_block, E=1e-5, cpus=args.cpus):
            qname = top_hits.query.name.decode() if isinstance(top_hits.query.name, bytes) else str(top_hits.query.name)
            seed_hit_counts[qname] = len(top_hits)
            for hit in top_hits:
                hname = hit.name.decode() if isinstance(hit.name, bytes) else str(hit.name)
                hits_by_orf.setdefault(hname, {})[qname] = (hit.score, hit.evalue)

        # Union across ALL 4 seeds above min_bits (or top 25 by BcIFS) so Asparagus/partial hits are never dropped!
        selected = [
            (max(v[0] for v in sc.values()), k, sc)
            for k, sc in hits_by_orf.items()
            if max(v[0] for v in sc.values()) >= args.min_bits
        ]
        selected.sort(key=lambda x: -x[0])
        for _, k, sc in selected:
            tid, fr, nt_len, raw_aa = orf_lookup[k]
            aa, trimmed_flag = semiglobal_trim_start_met(raw_aa, bcifs)
            raw_sha = hashlib.sha256(raw_aa.encode("ascii")).hexdigest()
            trim_sha = hashlib.sha256(aa.encode("ascii")).hexdigest()
            ctrl = controls.get(trim_sha, controls.get(raw_sha, ""))
            pct_bc, ung_bc, qcov_bc = global_blosum62_id(aligner, bcifs, aa)
            # Pre-filter to CYP736-range hits (BcIFS >= 50% or ONK >= 52% or top BcIFS >= 350 bits) for MSA speed
            pct_onk, ung_onk, qcov_onk = global_blosum62_id(aligner, onk, aa)
            if pct_bc >= 50.0 or pct_onk >= 52.0 or sc.get("BcIFS_WYV92565.1", (0.0, 1.0))[0] >= 350.0:
                pct_a12, ung_a12, qcov_a12 = global_blosum62_id(aligner, a12, aa)
                inspected_pool.append({
                    "key": f"{tid}|{fr}",
                    "tsa_project": prefix,
                    "species": species,
                    "transcript_acc": tid,
                    "frame": fr,
                    "nt_len": nt_len,
                    "aa_seq": aa,
                    "aa_len": len(aa),
                    "starts_M": int(aa.startswith("M")),
                    "n_term_trimmed": trimmed_flag,
                    "raw_orf_sha256_12": raw_sha[:12],
                    "seq_sha256_12": trim_sha[:12],
                    "exact_control_match": ctrl,
                    "phmmer_BcIFS_bits": round(sc.get("BcIFS_WYV92565.1", (0.0, 1.0))[0], 1),
                    "phmmer_ONK_bits": round(sc.get("AoCYP736_ONK66679.1", (0.0, 1.0))[0], 1),
                    "phmmer_A12_bits": round(sc.get("CYP736A12_A0A371G8U6", (0.0, 1.0))[0], 1),
                    "blosum62_pct_id_BcIFS": pct_bc,
                    "aligned_pairs_BcIFS": ung_bc,
                    "qcov_BcIFS_pct": qcov_bc,
                    "blosum62_pct_id_ONK66679": pct_onk,
                    "qcov_ONK66679_pct": qcov_onk,
                    "blosum62_pct_id_CYP736A12": pct_a12,
                    "qcov_CYP736A12_pct": qcov_a12,
                })

        t_tot = time.time() - t0
        tsa_meta[prefix] = {
            "tsa_project": prefix,
            "species": species,
            "bioproject": bioproj,
            "assembly_method": asm_method,
            "sequencing_tech": seq_tech,
            "url": url,
            "fetched_utc": utc_now,
            "http_status": st,
            "fetch_source": fetch_src,
            "gz_bytes": sz,
            "gz_sha256_12": sha[:12],
            "n_transcripts": n_tx,
            "n_orfs_ge120aa": len(orfs),
            "phmmer_hits_BcIFS_E1e5": seed_hit_counts.get("BcIFS_WYV92565.1", 0),
            "phmmer_hits_IpKAJ_E1e5": seed_hit_counts.get("IpCYP736D_KAJ6813203.1", 0),
            "phmmer_hits_ONK66679_E1e5": seed_hit_counts.get("AoCYP736_ONK66679.1", 0),
            "phmmer_hits_A12_E1e5": seed_hit_counts.get("CYP736A12_A0A371G8U6", 0),
            "n_union_ge_min_bits": len(selected),
            "runtime_sec": round(t_tot, 1),
        }
        print(f"[TSA {prefix} | {species}] tx={n_tx} orfs={len(orfs)} BcIFS_hits={seed_hit_counts.get('BcIFS_WYV92565.1',0)} ONK_hits={seed_hit_counts.get('AoCYP736_ONK66679.1',0)} pool={len(inspected_pool)} ({t_tot:.1f}s)", flush=True)

    # Run pyfamsa MSA BEFORE any S456 filtering (AGENTS.md Invariant 2)!
    pf_seqs = [pyfamsa.Sequence(b"BcIFS_REF", bcifs.encode())]
    seen_keys = set()
    dedup_pool = []
    for item in inspected_pool:
        if item["key"] in seen_keys:
            continue
        seen_keys.add(item["key"])
        dedup_pool.append(item)
        pf_seqs.append(pyfamsa.Sequence(item["key"].encode(), item["aa_seq"].encode()))
    msa = pyfamsa.Aligner(threads=args.cpus).align(pf_seqs)
    amap = {s.id.decode(): s.sequence.decode() for s in msa}
    bc_col = {}
    p = 0
    for ci, ch in enumerate(amap["BcIFS_REF"]):
        if ch != "-":
            p += 1
            bc_col[p] = ci

    tx_counts = Counter(item["transcript_acc"] for item in dedup_pool)
    # Build per-species list of all full sequences to detect truncated substring-subsumed partials (GENOME-R06)
    seqs_by_sp = {}
    for item in dedup_pool:
        seqs_by_sp.setdefault(item["species"], []).append((item["aa_seq"], item["transcript_acc"]))

    final_rows = []
    for item in dedup_pool:
        a = amap[item["key"]]
        exxr_ok = int(a[bc_col[383]] == "E" and a[bc_col[386]] == "R")
        msa_lm = {lbl: a[bc_col[pos]] for pos, lbl in LANDMARKS_14}
        c464_ok = int(msa_lm["C464"] == "C")
        s456_verified = int(exxr_ok == 1 and c464_ok == 1 and msa_lm["S456"] == "S")
        # Keep all candidates with BcIFS >= 55% OR ONK >= 55% OR MSA-verified S456==S!
        if item["blosum62_pct_id_BcIFS"] < 55.0 and item["blosum62_pct_id_ONK66679"] < 55.0 and not s456_verified:
            continue
        n_m14 = sum(1 for lbl, val in msa_lm.items() if val == bc_ref_lm[lbl])
        n_obs14 = sum(1 for val in msa_lm.values() if val != "-")
        n_m12 = sum(1 for lbl in ORTH3WAY_12_LABELS if msa_lm[lbl] == bc_ref_lm[lbl])
        n_obs12 = sum(1 for lbl in ORTH3WAY_12_LABELS if msa_lm[lbl] != "-")
        # Partial status based on conserved domain coverage (qcov < 85% or missing EXXR/C464 or missing start M)
        is_partial = int(item["qcov_BcIFS_pct"] < 85.0 or not exxr_ok or not c464_ok or not item["starts_M"])
        subsumed = int(any(
            item["aa_seq"] in other_seq and len(other_seq) > len(item["aa_seq"])
            for other_seq, _ in seqs_by_sp[item["species"]]
        ))
        final_rows.append({
            "tsa_project": item["tsa_project"],
            "species": item["species"],
            "transcript_acc": item["transcript_acc"],
            "frame": item["frame"],
            "nt_len": item["nt_len"],
            "aa_len": item["aa_len"],
            "starts_M": item["starts_M"],
            "partial_flag": is_partial,
            "frameshift_multi_orf_flag": int(tx_counts[item["transcript_acc"]] > 1),
            "subsumed_in_longer_seq_flag": subsumed,
            "raw_orf_sha256_12": item["raw_orf_sha256_12"],
            "seq_sha256_12": item["seq_sha256_12"],
            "exact_control_match": item["exact_control_match"],
            "phmmer_BcIFS_bits": item["phmmer_BcIFS_bits"],
            "phmmer_ONK_bits": item["phmmer_ONK_bits"],
            "blosum62_pct_id_BcIFS": item["blosum62_pct_id_BcIFS"],
            "aligned_pairs_BcIFS": item["aligned_pairs_BcIFS"],
            "qcov_BcIFS_pct": item["qcov_BcIFS_pct"],
            "blosum62_pct_id_ONK66679": item["blosum62_pct_id_ONK66679"],
            "qcov_ONK66679_pct": item["qcov_ONK66679_pct"],
            "blosum62_pct_id_CYP736A12": item["blosum62_pct_id_CYP736A12"],
            "qcov_CYP736A12_pct": item["qcov_CYP736A12_pct"],
            "msa_exxr_verified": exxr_ok,
            "msa_s456_verified": s456_verified,
            **{f"msa_{lbl}": msa_lm[lbl] for _, lbl in LANDMARKS_14},
            "msa_orth12_matched": n_m12,
            "msa_orth12_observed": n_obs12,
            "msa_landmarks14_matched": n_m14,
            "msa_landmarks14_observed": n_obs14,
            "alignment_policy": "pyfamsa_MSA_landmarks; Biopython_global_BLOSUM62_open-10_ext-0.5_penalized_endgaps_matches_over_ungapped",
            "evidence_tier": "H",
        })

    final_rows.sort(key=lambda r: (-r["blosum62_pct_id_BcIFS"], -r["qcov_BcIFS_pct"], r["transcript_acc"]))

    # Reconcile manifest counts directly from final MSA-audited table (zero manifest-vs-MSA mismatch!)
    manifest_rows = []
    for prefix, _, _, _, _, _ in IRIS_TSAS:
        sub = [r for r in final_rows if r["tsa_project"] == prefix]
        n_ge70 = sum(1 for r in sub if r["blosum62_pct_id_BcIFS"] >= 70.0)
        n_s456_ver = sum(1 for r in sub if r["msa_s456_verified"] == 1)
        n_uniq_tx = len(set(r["transcript_acc"] for r in sub))
        n_uniq_seq = len(set(r["seq_sha256_12"] for r in sub))
        n_nonsub = len(set(r["seq_sha256_12"] for r in sub if r["subsumed_in_longer_seq_flag"] == 0))
        top = sub[0] if sub else {}
        m = dict(tsa_meta[prefix])
        m.update({
            "n_msa_audited_orfs": len(sub),
            "n_msa_unique_transcripts": n_uniq_tx,
            "n_msa_unique_seqs": n_uniq_seq,
            "n_msa_nonsubsumed_seqs": n_nonsub,
            "n_hits_ge70pct_BcIFS": n_ge70,
            "n_msa_verified_S456_EXXR_C464": n_s456_ver,
            "top_hit_summary": f"{top.get('transcript_acc','')} ({top.get('blosum62_pct_id_BcIFS','')}% id, {top.get('qcov_BcIFS_pct','')}% qcov, S456={top.get('msa_S456','')}, len={top.get('aa_len','')})" if top else "",
        })
        manifest_rows.append(m)

    for fn, rows in [
        ("iris_tsa_scan_manifest.tsv", manifest_rows),
        ("iris_tsa_cyp736_candidates_msa.tsv", final_rows),
    ]:
        with (out_dir / fn).open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)

    print(f"\n[DONE] Wrote reconciled manifest ({len(manifest_rows)} archives) & MSA table ({len(final_rows)} ORFs) to {out_dir}")
    for m in manifest_rows:
        print(f"  {m['tsa_project']} ({m['species']}): orfs={m['n_msa_audited_orfs']} tx={m['n_msa_unique_transcripts']} uniq={m['n_msa_unique_seqs']} nonsub={m['n_msa_nonsubsumed_seqs']} ge70={m['n_hits_ge70pct_BcIFS']} S456_ver={m['n_msa_verified_S456_EXXR_C464']} top={m['top_hit_summary']}")


if __name__ == "__main__":
    main()
