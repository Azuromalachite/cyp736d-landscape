# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biopython",
#     "numpy",
#     "pyfamsa",
#     "pyhmmer",
# ]
# ///
"""Package VIII (CYP71F-R04/05/06 + ORTH-R03): Exhaustive grass/Iridaceae screening, 12-landmark Iris pallida verification, 6 HMMER3 profiles with LOOCV (pyhmmer), and 100-bootstrap Kimura-distance NJ CYP71F phylogeny."""

import argparse
import csv
import hashlib
import json
import re
import urllib.parse
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pyfamsa
import pyhmmer
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Phylo import NewickIO
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

UNIPROT_STREAM = "https://rest.uniprot.org/uniprotkb/stream"
NCBI_ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
NCBI_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# 12 conserved BcIFS (WYV92565.1) structural/catalytic landmarks (1-based indices)
BCIFS_LANDMARKS = [
    (222, "L", "F-helix_SRS2_L222_vs_published_K222"),
    (322, "D", "I-helix_proximal_Asp322_naringenin_O7_anchor"),
    (326, "V", "I-helix_SRS4_Val326"),
    (327, "F", "I-helix_SRS4_Phe327"),
    (329, "D", "I-helix_acid_Asp329"),
    (330, "T", "I-helix_alcohol_Thr330_Akashi_IgT314_GeS310"),
    (391, "L", "SRS5_Leu391_Akashi_IgL375_GeL371"),
    (394, "V", "SRS5_Val394_GeV374"),
    (395, "I", "SRS5_Ile395_Akashi_IgI379_GeK375"),
    (456, "S", "pre_heme_Ser456_rare_SFGS_vs_PFGS"),
    (464, "C", "proximal_heme_thiolate_Cys464"),
    (507, "T", "SRS6_Thr507_GeT499"),
]

DEFAULT_ORGANISM = {
    "Triticum_aestivum_UP000019116": "Triticum aestivum",
    "Brachypodium_distachyon_UP000008810": "Brachypodium distachyon",
    "Hordeum_vulgare_tax4513": "Hordeum vulgare",
    "Oryza_sativa_UP000059680": "Oryza sativa subsp. japonica",
    "Zea_mays_UP000007305": "Zea mays",
    "Iridaceae_UniProtKB_tax26339": "Iridaceae",
    "Iridaceae_NCBI_Protein_P450": "Iridaceae",
}


def read_fasta(path: Path):
    recs = []
    for r in SeqIO.parse(str(path), "fasta"):
        recs.append((r.id, r.description, str(r.seq).upper().rstrip("*")))
    return recs


def sha12(seq: str) -> str:
    return hashlib.sha256(seq.encode("ascii")).hexdigest()[:12]


def blosum_id(aligner: PairwiseAligner, s1: str, s2: str) -> float:
    al = aligner.align(s1, s2)[0]
    a1, a2 = al[0], al[1]
    ac = sum(1 for x, y in zip(a1, a2) if x != "-" and y != "-")
    mt = sum(1 for x, y in zip(a1, a2) if x == y and x != "-")
    return round(100.0 * mt / ac, 2) if ac else 0.0


def ensure_uniprot_tsv(query: str, cache_path: Path):
    if cache_path.is_file():
        return
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    fields = "accession,reviewed,gene_names,protein_name,organism_name,length,sequence"
    url = UNIPROT_STREAM + "?" + urllib.parse.urlencode({"query": query, "format": "tsv", "fields": fields})
    req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        txt = r.read().decode("utf-8").replace("\r\n", "\n")
    cache_path.write_text(txt, encoding="utf-8", newline="\n")


def ensure_ncbi_iridaceae_fasta(cache_path: Path):
    if cache_path.is_file():
        return
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    term = 'Iridaceae[Organism] AND ("cytochrome P450"[All Fields] OR "CYP736"[All Fields] OR "isoflavone synthase"[All Fields])'
    s_url = NCBI_ESEARCH + "?" + urllib.parse.urlencode({"db": "protein", "term": term, "retmax": "2000", "retmode": "json"})
    req = urllib.request.Request(s_url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
    with urllib.request.urlopen(req, timeout=45) as r:
        ids = json.loads(r.read().decode("utf-8")).get("esearchresult", {}).get("idlist", [])
    chunks = []
    for i in range(0, len(ids), 200):
        batch = ids[i:i + 200]
        f_url = NCBI_EFETCH + "?" + urllib.parse.urlencode({"db": "protein", "id": ",".join(batch), "rettype": "fasta", "retmode": "text"})
        freq = urllib.request.Request(f_url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
        with urllib.request.urlopen(freq, timeout=60) as r:
            chunks.append(r.read().decode("utf-8", errors="replace").replace("\r\n", "\n"))
    cache_path.write_text("".join(chunks), encoding="utf-8", newline="\n")


def ensure_uniprot_fasta(acc: str, cache_path: Path) -> str:
    if not cache_path.is_file():
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        url = f"https://rest.uniprot.org/uniprotkb/{acc}.fasta"
        req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
        with urllib.request.urlopen(req, timeout=30) as r:
            txt = r.read().decode("utf-8").replace("\r\n", "\n")
        cache_path.write_text(txt, encoding="utf-8", newline="\n")
    return read_fasta(cache_path)[0][2]


def build_hmm(name: str, seq_pairs: list[tuple[str, str]], hmm_path: Path | None = None):
    """Build real HMMER3 profile (.hmm) via pyfamsa + pyhmmer with sanitized command_line."""
    alphabet = pyhmmer.easel.Alphabet.amino()
    if len(seq_pairs) == 1:
        aln_seqs = [(seq_pairs[0][0], seq_pairs[0][1])]
    else:
        pseqs = [pyfamsa.Sequence(sid.encode("ascii"), seq.encode("ascii")) for sid, seq in seq_pairs]
        msa_out = pyfamsa.Aligner(threads=1).align(pseqs)
        aln_seqs = [(s.id.decode("ascii"), s.sequence.decode("ascii")) for s in msa_out]

    text_seqs = [pyhmmer.easel.TextSequence(name=sid.encode("ascii"), sequence=aseq) for sid, aseq in aln_seqs]
    msa_obj = pyhmmer.easel.TextMSA(name=name.encode("ascii"), sequences=text_seqs).digitize(alphabet)
    builder = pyhmmer.plan7.Builder(alphabet)
    background = pyhmmer.plan7.Background(alphabet)
    hmm, _, _ = builder.build_msa(msa_obj, background)
    hmm.command_line = "uv run CYP71F/scripts/build_package_viii_all.py --base-dir ."
    if hmm_path is not None:
        with hmm_path.open("wb") as f:
            hmm.write(f)
    return hmm, aln_seqs


def run_hmmsearch(hmm, targets: list[tuple[str, str]], e_cutoff: float = 1e-3):
    """Run pyhmmer.hmmsearch and return {target_id: (evalue, bit_score)}."""
    alphabet = pyhmmer.easel.Alphabet.amino()
    seq_block = pyhmmer.easel.DigitalSequenceBlock(
        alphabet,
        [pyhmmer.easel.TextSequence(name=tid.encode("ascii"), sequence=seq).digitize(alphabet) for tid, seq in targets],
    )
    scores = {}
    for hits in pyhmmer.hmmer.hmmsearch(hmm, seq_block, cpus=1, E=e_cutoff):
        for hit in hits:
            if hit.evalue <= e_cutoff:
                hname = hit.name if isinstance(hit.name, str) else hit.name.decode("ascii")
                scores[hname] = (float(hit.evalue), round(float(hit.score), 1))
    return scores


def fetch_cyp93c_reviewed(cache_path: Path):
    """Stream reviewed/characterized CYP93C legume IFS seeds from UniProtKB."""
    if not cache_path.is_file():
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        url = UNIPROT_STREAM + "?" + urllib.parse.urlencode({
            "query": '(gene:CYP93C* OR protein_name:"isoflavone synthase") AND reviewed:true AND xref:pfam-PF00067',
            "format": "tsv",
            "fields": "accession,gene_names,protein_name,organism_name,length,sequence",
        })
        req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
        with urllib.request.urlopen(req, timeout=45) as r:
            cache_path.write_text(r.read().decode("utf-8").replace("\r\n", "\n"), encoding="utf-8", newline="\n")
    rows = list(csv.DictReader(cache_path.read_text(encoding="utf-8").splitlines(), delimiter="\t"))
    return [r for r in rows if 480 <= int(r["Length"]) <= 560]


def bootstrap_nj(aln_dict: dict[str, str], outgroup_tips: list[str], n_boot: int = 100, seed: int = 42):
    """Build deterministic Kimura-distance Neighbor-Joining (NJ) tree with n_boot column-resampling bootstrap supports."""
    names = list(aln_dict.keys())
    mat = np.array([list(aln_dict[n]) for n in names])
    n_seq, n_col = mat.shape
    rng = np.random.default_rng(seed)
    ctor = DistanceTreeConstructor()

    def build_tree(col_idx):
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
                    kdist = -np.log(max(1.0 - pdist - 0.2 * pdist * pdist, 0.05))
                    row.append(round(float(kdist), 6))
            lower.append(row)
        dm = DistanceMatrix(names, lower)
        return ctor.nj(dm)

    ref_tree = build_tree(np.arange(n_col))
    if outgroup_tips:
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
        bs = set(clade_splits(bt).values())
        for sp in bs:
            boot_counts[sp] += 1

    # Clear Biopython auto-generated internal names ("Inner14") so Newick emits clean numeric bootstrap labels
    for cl in ref_tree.get_nonterminals():
        cl.name = None
        if cl in ref_splits:
            cl.confidence = int(round(100.0 * boot_counts[ref_splits[cl]] / n_boot))
        else:
            cl.confidence = None
    return ref_tree, ref_splits, boot_counts


def map_landmarks(aligner: PairwiseAligner, bcifs_seq: str, target_seq: str):
    """Map 1-based BcIFS landmark positions onto target_seq via global BLOSUM62 alignment."""
    al = aligner.align(bcifs_seq, target_seq)[0]
    a1, a2 = al[0], al[1]
    p1 = p2 = 0
    mapping = {}
    for c1, c2 in zip(a1, a2):
        if c1 != "-":
            p1 += 1
        if c2 != "-":
            p2 += 1
        if c1 != "-":
            mapping[p1] = (c1, p2 if c2 != "-" else None, c2)
    return mapping


def main():
    default_base = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser(description="Execute CYP71F-R04/05/06 + ORTH-R03 (exhaustive screening, HMMs + LOOCV, Kimura NJ phylogeny).")
    ap.add_argument("--base-dir", type=Path, default=default_base)
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--n-boot", type=int, default=100)
    args = ap.parse_args()

    base = args.base_dir
    raw = base / "CYP71F" / "raw_cache"
    out = args.out_dir or (base / "CYP71F" / "results")
    hmm_dir = base / "CYP71F" / "hmms"
    raw.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    hmm_dir.mkdir(parents=True, exist_ok=True)

    # Load verified anchors
    r01_recs = read_fasta(out / "cyp71f_r01_verified.fasta")
    ta71f53_seq = [s for i, _, s in r01_recs if "TaCYP71F53" in i][0]
    ta71c164_seq = [s for i, _, s in r01_recs if "TaCYP71C164" in i][0]
    min_seeds = read_fasta(base / "MIN-R01" / "min_r01_curated_seeds.fasta")
    bcifs_seq = [s for i, _, s in min_seeds if "WYV92565" in i][0]
    geifs_seq = [s for i, _, s in min_seeds if "Q9SXS3" in i][0]
    aegts_seq = ensure_uniprot_fasta("A0A453M9E2", raw / "A0A453M9E2.fasta")

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5

    # =========================================================================
    # 1. Exhaustive CYP71F-R05 across ALL 7 taxon sets (zero k-mer truncation!)
    # =========================================================================
    rice_cached = base / "NEXT-E" / "rice_cypome" / "rice_up000059680_pf00067.tsv"
    rice_path = rice_cached if rice_cached.is_file() else (raw / "r05_Oryza_sativa_UP000059680.tsv")

    taxon_sources = [
        ("Triticum_aestivum_UP000019116", "tsv", raw / "r05_Triticum_aestivum.tsv",
         "proteome:UP000019116 AND xref:pfam-PF00067", "UniProt reference proteome UP000019116"),
        ("Brachypodium_distachyon_UP000008810", "tsv", raw / "r05_Brachypodium_distachyon.tsv",
         "proteome:UP000008810 AND xref:pfam-PF00067", "UniProt reference proteome UP000008810"),
        ("Hordeum_vulgare_tax4513", "tsv", raw / "r05_Hordeum_vulgare_tax4513.tsv",
         "taxonomy_id:4513 AND xref:pfam-PF00067", "UniProtKB taxonomy_id:4513 (UP000011116 incomplete: only 12 PF00067)"),
        ("Oryza_sativa_UP000059680", "tsv", rice_path,
         "proteome:UP000059680 AND xref:pfam-PF00067", "UniProt reference proteome UP000059680"),
        ("Zea_mays_UP000007305", "tsv", raw / "r05_Zea_mays.tsv",
         "proteome:UP000007305 AND xref:pfam-PF00067", "UniProt reference proteome UP000007305"),
        ("Iridaceae_UniProtKB_tax26339", "tsv", raw / "r05_Iridaceae_tax26339_UniProtKB.tsv",
         "taxonomy_id:26339 AND xref:pfam-PF00067", "UniProtKB taxonomy_id:26339 (no reference proteome; Crocus/Iris TrEMBL)"),
        ("Iridaceae_NCBI_Protein_P450", "fasta", raw / "ncbi_iridaceae_p450.fasta",
         None, "NCBI Protein Iridaceae[Organism] P450 query (includes Iris domestica/germanica/pallida deposits)"),
    ]

    r05_summary = []
    r05_top = []
    all_full_targets = {}  # tid -> (taxon_set, org, seq, id_ta, id_bc)
    irid_gt60_by_sha = {}  # sha -> {"accessions": [...], "org": ..., "seq": ..., "id_bc": ...}

    for tname, kind, path, up_query, prov in taxon_sources:
        if not path.is_file():
            if kind == "tsv":
                ensure_uniprot_tsv(up_query, path)
            else:
                ensure_ncbi_iridaceae_fasta(path)

        entries = []
        if kind == "tsv":
            for r in csv.DictReader(path.read_text(encoding="utf-8").splitlines(), delimiter="\t"):
                org = (r.get("Organism") or "").strip() or DEFAULT_ORGANISM[tname]
                entries.append((r["Entry"], org, r.get("Gene Names", ""), r.get("Protein names", ""), r["Sequence"].upper()))
        else:
            for sid, desc, seq in read_fasta(path):
                m_org = re.findall(r"\[([^\[\]]+)\]", desc)
                org = m_org[-1] if m_org else "Iridaceae"
                entries.append((sid, org, "", desc, seq))

        full = [e for e in entries if 450 <= len(e[4]) <= 600 and re.search(r"[A-Z]F..G.R.C.G", e[4])]
        uniq_full = {}
        for e in full:
            sh = sha12(e[4])
            if sh not in uniq_full:
                uniq_full[sh] = e
        full_u = list(uniq_full.values())

        # Exhaustive BLOSUM62 global alignment across EVERY unique full-length sequence (zero prefilter truncation)
        scored = []
        for acc, org, genes, pname, seq in full_u:
            id_ta = blosum_id(aligner, ta71f53_seq, seq)
            id_bc = blosum_id(aligner, bcifs_seq, seq)
            mc = re.search(r"([A-Z])F..G.R.C.G", seq)
            cys_i = mc.start() + 8
            ex = [mx.start() for mx in re.finditer(r"E[A-Z]{2}R", seq) if 60 <= (cys_i - mx.start()) <= 105]
            e8 = seq[ex[-1] + 8] if (ex and ex[-1] + 8 < len(seq)) else "-"
            rec = {
                "taxon_set": tname, "accession": acc, "organism": org, "genes": genes[:35],
                "length": len(seq), "id_TaCYP71F53_pct": id_ta, "id_BcIFS_pct": id_bc,
                "heme_pos1": mc.group(1), "exxr_p8": e8, "protein_name": pname[:75], "sequence": seq,
            }
            scored.append(rec)
            tid = f"{tname.split('_')[0]}|{acc}"
            if tid not in all_full_targets:
                all_full_targets[tid] = (tname, org, seq, id_ta, id_bc)
            if "Iridaceae" in tname and id_bc > 60.0 and sha12(seq) != sha12(bcifs_seq):
                sh = sha12(seq)
                if sh not in irid_gt60_by_sha:
                    irid_gt60_by_sha[sh] = {"accessions": [acc], "organism": org, "seq": seq, "id_bc": id_bc}
                elif acc not in irid_gt60_by_sha[sh]["accessions"]:
                    irid_gt60_by_sha[sh]["accessions"].append(acc)

        top_ta = sorted(scored, key=lambda x: -x["id_TaCYP71F53_pct"])
        top_bc = sorted(scored, key=lambda x: -x["id_BcIFS_pct"])
        n_ta_gt60 = sum(1 for x in top_ta if x["id_TaCYP71F53_pct"] > 60.0)
        n_bc_gt60 = sum(1 for x in top_bc if x["id_BcIFS_pct"] > 60.0)
        r05_summary.append({
            "taxon_set": tname,
            "completeness_provenance": prov,
            "alignment_scope": "exhaustive_all_unique_full_length",
            "total_records": len(entries),
            "full_450_600_heme_unique": len(full_u),
            "hits_Ta71F53_gt60pct": n_ta_gt60,
            "top_Ta71F53_acc": top_ta[0]["accession"] if top_ta else "none",
            "top_Ta71F53_id_pct": top_ta[0]["id_TaCYP71F53_pct"] if top_ta else 0.0,
            "hits_BcIFS_gt60pct": n_bc_gt60,
            "top_BcIFS_acc": top_bc[0]["accession"] if top_bc else "none",
            "top_BcIFS_id_pct": top_bc[0]["id_BcIFS_pct"] if top_bc else 0.0,
        })
        keep = top_ta[:5] + [x for x in top_bc[:5] if x["accession"] not in {y["accession"] for y in top_ta[:5]}]
        for x in keep:
            r05_top.append({k: v for k, v in x.items() if k != "sequence"})
        print(
            f"[R05 EXHAUSTIVE] {tname:34s}: total={len(entries):4d} full_uniq={len(full_u):4d} | "
            f"Ta71F53 top={top_ta[0]['accession']} ({top_ta[0]['id_TaCYP71F53_pct']}%, >60%:{n_ta_gt60}) | "
            f"BcIFS top={top_bc[0]['accession']} ({top_bc[0]['id_BcIFS_pct']}%, >60%:{n_bc_gt60})"
        )

    with (out / "cyp71f_r05_taxon_completeness.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(r05_summary[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(r05_summary)
    with (out / "cyp71f_r05_top_hits.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(r05_top[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(r05_top)

    # =========================================================================
    # 1b. Programmatic 12-landmark verification for Iridaceae CYP736D homologs
    # =========================================================================
    landmark_rows = []
    lm_panels = [
        ("BcIFS_WYV92565.1", "WYV92565.1", "Iris domestica", "E2", bcifs_seq, 100.0),
        ("GeCYP93C2_Q9SXS3", "Q9SXS3", "Glycyrrhiza echinata", "E2", geifs_seq, blosum_id(aligner, bcifs_seq, geifs_seq)),
    ]
    for sh, info in sorted(irid_gt60_by_sha.items(), key=lambda kv: -kv[1]["id_bc"]):
        accs_str = ";".join(sorted(info["accessions"]))
        lm_panels.append((f"Iridaceae_{info['accessions'][0]}", accs_str, info["organism"], "H", info["seq"], info["id_bc"]))

    for label, accs_str, org, tier, seq, id_bc in lm_panels:
        mp = map_landmarks(aligner, bcifs_seq, seq)
        conserved = 0
        row = {
            "sequence_label": label,
            "accessions": accs_str,
            "organism": org,
            "evidence_tier": tier,
            "length": len(seq),
            "sha256_12": sha12(seq),
            "id_BcIFS_pct": id_bc,
            "landmarks_conserved_of_12": 0,
        }
        for bc_pos, bc_res, _ in BCIFS_LANDMARKS:
            c1, p2, c2 = mp[bc_pos]
            assert c1 == bc_res, f"BcIFS landmark sanity check failed at {bc_pos}: {c1} != {bc_res}"
            if c2 == bc_res:
                conserved += 1
            row[f"Bc_{bc_res}{bc_pos}"] = f"{c2}{p2}" if p2 is not None else "-"
        row["landmarks_conserved_of_12"] = conserved
        landmark_rows.append(row)
        print(f"[LANDMARKS] {label:24s} ({accs_str}, len={len(seq)}): {conserved}/12 BcIFS landmarks conserved")

    with (out / "cyp71f_r05_iridaceae_cyp736d_landmarks.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(landmark_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(landmark_rows)

    # =========================================================================
    # 2. ORTH-R03: Build 6 HMMER3 (.hmm) profiles via pyhmmer + Leave-One-Out CV
    # =========================================================================
    # (a) CYP93C reviewed legume IFSs from UniProtKB + MtCYP93C (Q49BZ0 / A0A072UMR6)
    cyp93c_rows = fetch_cyp93c_reviewed(raw / "uniprot_cyp93c_reviewed.tsv")
    cyp93c_seeds = []
    seen_93c = set()
    for r in cyp93c_rows:
        sh = sha12(r["Sequence"])
        if sh not in seen_93c:
            seen_93c.add(sh)
            cyp93c_seeds.append((f"CYP93C_{r['Entry']}", r["Sequence"], r["Organism"], "E2", "UniProt_reviewed_CYP93C"))
    for sid, _, seq in min_seeds:
        if ("Q49BZ0" in sid or "A0A072UMR6" in sid) and sha12(seq) not in seen_93c:
            seen_93c.add(sha12(seq))
            acc_tok = "A0A072UMR6" if "A0A072UMR6" in sid else "Q49BZ0"
            cyp93c_seeds.append((f"CYP93C_{acc_tok}", seq, "Medicago truncatula", "E2", f"MIN-R01_MtCYP93C_{acc_tok}"))
    print(f"[ORTH-R03] CYP93C unique seeds: {len(cyp93c_seeds)}")

    # (b) CYP71F53 balanced grass clade seeds (per-taxon quotas: TaCYP71F53 + up to 3 wheat + 2 barley + 2 Brachypodium, >=62%, <95% redundant)
    cyp71f_cands = [
        ("TaCYP71F53_UPL51477", ta71f53_seq, "Triticum aestivum", "E2", "CYP71F-R01_verified_anchor")
    ]
    cyp71f_quotas = [
        ("Triticum_aestivum_UP000019116", 3),
        ("Hordeum_vulgare_tax4513", 2),
        ("Brachypodium_distachyon_UP000008810", 2),
    ]
    for q_tname, q_max in cyp71f_quotas:
        added = 0
        cands_t = [
            (tid, data) for tid, data in all_full_targets.items()
            if data[0] == q_tname and 62.0 <= data[3] < 99.5
        ]
        cands_t.sort(key=lambda kv: -kv[1][3])
        for tid, (tname, org, seq, id_ta, _) in cands_t:
            if all(blosum_id(aligner, seq, es) < 95.0 for _, es, _, _, _ in cyp71f_cands):
                cyp71f_cands.append((f"CYP71F_{tid.split('|')[1]}", seq, org, "H", f"{tname}_idTa={id_ta}%"))
                added += 1
                if added >= q_max:
                    break
    print(f"[ORTH-R03] CYP71F53-clade balanced grass seeds: {len(cyp71f_cands)} ({Counter(x[2] for x in cyp71f_cands)})")

    # (c) CYP736D singleton (BcIFS WYV92565.1) + balanced CYP736_nonD_control (CYP736A/B/C/E)
    cyp736d_seeds = [("CYP736D_WYV92565", bcifs_seq, "Iris domestica", "E2", "MIN-R01_BcIFS_singleton")]
    snap = json.loads((base / "MIN-R01" / "uniprot_cyp736_250.json").read_text(encoding="utf-8"))["results"]
    snap_by_acc = {r["accession"]: r for r in snap}
    nond_accs = [
        ("CYP736A_AHN09742", [s for i, _, s in min_seeds if "AHN09742" in i][0], "Sorbus aucuparia", "E2", "MIN-R01_CYP736A107"),
        ("CYP736A_A0A0E3SY51", [s for i, _, s in min_seeds if "A0A0E3SY51" in i][0], "Malus domestica", "E2", "MIN-R01_CYP736A163"),
        ("CYP736A_A0A142I6X1", [s for i, _, s in min_seeds if "A0A142I6X1" in i][0], "Santalum album", "E2", "MIN-R01_CYP736A167"),
        ("CYP736A_XOD31304", [s for i, _, s in min_seeds if "XOD31304" in i][0], "Solanum lycopersicum", "H", "MIN-R01_CYP736A61"),
        ("CYP736B_A0A0G7ZP13", snap_by_acc["A0A0G7ZP13"]["sequence"], "Picea glauca", "H", "MIN-R01_CYP736B6_conifer"),
        ("CYP736B_A0A0G7ZNR6", snap_by_acc["A0A0G7ZNR6"]["sequence"], "Picea glauca", "H", "MIN-R01_CYP736B4_conifer"),
        ("CYP736C_A0A0G7ZNT1", snap_by_acc["A0A0G7ZNT1"]["sequence"], "Picea glauca", "H", "MIN-R01_CYP736C2_conifer"),
        ("CYP736C_A0A291FAZ4", snap_by_acc["A0A291FAZ4"]["sequence"], "Taxus chinensis", "H", "MIN-R01_CYP736C8_conifer"),
        ("CYP736E_A0A291FAV4", snap_by_acc["A0A291FAV4"]["sequence"], "Taxus chinensis", "H", "MIN-R01_CYP736E22_conifer"),
    ]
    cyp736_fam_seeds = cyp736d_seeds + nond_accs

    # (d) CYP71_clan_decoy: non-target CYP71-clan background profile (prevents arbitrary CYP71-clan proteins from falling into CYP736_family)
    decoy_seeds = [
        ("Decoy_TaCYP71C164", ta71c164_seq, "Triticum aestivum", "E2", "CYP71F-R01_TaCYP71C164_pathway_partner"),
    ]
    decoy_quotas = [
        ("Oryza_sativa_UP000059680", 3),
        ("Zea_mays_UP000007305", 2),
        ("Triticum_aestivum_UP000019116", 2),
    ]
    for q_tname, q_max in decoy_quotas:
        added = 0
        cands_d = [
            (tid, data) for tid, data in all_full_targets.items()
            if data[0] == q_tname and data[3] < 45.0 and data[4] < 42.0
        ]
        # Prefer genuine CYP71-clan members (>=38% to TaCYP71C164, <45% to CYP93C2)
        scored_d = []
        for tid, (tname, org, seq, id_ta, id_bc) in cands_d:
            id_71c = blosum_id(aligner, ta71c164_seq, seq)
            if 38.0 <= id_71c < 90.0:
                id_93c = blosum_id(aligner, geifs_seq, seq)
                if id_93c < 45.0:
                    scored_d.append((id_71c, tid, tname, org, seq))
        scored_d.sort(key=lambda x: -x[0])
        for id_71c, tid, tname, org, seq in scored_d:
            if all(blosum_id(aligner, seq, es) < 80.0 for _, es, _, _, _ in decoy_seeds):
                decoy_seeds.append((f"Decoy_{tid.split('|')[1]}", seq, org, "H", f"{tname}_nonTarget_CYP71clan_id71C={id_71c}%"))
                added += 1
                if added >= q_max:
                    break
    print(f"[ORTH-R03] CYP71_clan_decoy seeds: {len(decoy_seeds)}")

    profile_defs = {
        "CYP93C": cyp93c_seeds,
        "CYP71F53_clade": cyp71f_cands,
        "CYP736D_singleton": cyp736d_seeds,
        "CYP736_nonD_control": nond_accs,
        "CYP736_family": cyp736_fam_seeds,
        "CYP71_clan_decoy": decoy_seeds,
    }
    hmms = {}
    seed_manifest_rows = []
    training_shas = set()
    for pname, slist in profile_defs.items():
        hp = hmm_dir / f"{pname}.hmm"
        hmms[pname], _ = build_hmm(pname, [(x[0], x[1]) for x in slist], hp)
        for sid, seq, org, tier, prov in slist:
            training_shas.add(sha12(seq))
            seed_manifest_rows.append({
                "profile": pname, "seed_id": sid, "organism": org, "evidence_tier": tier,
                "length": len(seq), "sha256_12": sha12(seq), "provenance": prov,
            })
    with (out / "orth_r03_hmm_seed_manifest.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(seed_manifest_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(seed_manifest_rows)

    # =========================================================================
    # 2b. Leave-One-Out Cross-Validation (LOOCV) on all multi-seed families
    # =========================================================================
    loocv_groups = [
        ("CYP93C", cyp93c_seeds, "CYP93C"),
        ("CYP71F53_clade", cyp71f_cands, "CYP71F53_clade"),
        ("CYP736_nonD_control", nond_accs, "CYP736_family"),
        ("CYP71_clan_decoy", decoy_seeds, "CYP71_clan_decoy"),
    ]
    loocv_rows = []
    for grp_name, slist, expected_fam in loocv_groups:
        for idx, (sid, seq, org, tier, prov) in enumerate(slist):
            # Rebuild the held-out profile(s) without this exact sequence
            held_sh = sha12(seq)
            eval_hmms = {}
            for fam_key in ("CYP93C", "CYP71F53_clade", "CYP736_family", "CYP71_clan_decoy"):
                kept = [(s, q) for s, q, _, _, _ in profile_defs[fam_key] if sha12(q) != held_sh]
                if len(kept) < len(profile_defs[fam_key]):
                    eval_hmms[fam_key], _ = build_hmm(f"{fam_key}_loo", kept, None)
                else:
                    eval_hmms[fam_key] = hmms[fam_key]
            sc = {}
            for fk, hobj in eval_hmms.items():
                res = run_hmmsearch(hobj, [(sid, seq)])
                sc[fk] = res[sid][1] if sid in res else 0.0
            ranked = sorted(sc.items(), key=lambda kv: -kv[1])
            pred, top_bits = ranked[0]
            second_bits = ranked[1][1]
            margin = round(top_bits - second_bits, 1)
            loocv_rows.append({
                "held_out_seed": sid,
                "true_group": grp_name,
                "expected_family": expected_fam,
                "evidence_tier": tier,
                "organism": org,
                "CYP93C_bits": sc["CYP93C"],
                "CYP71F53_bits": sc["CYP71F53_clade"],
                "CYP736_fam_bits": sc["CYP736_family"],
                "CYP71_decoy_bits": sc["CYP71_clan_decoy"],
                "predicted_family": pred,
                "margin_over_2nd_bits": margin,
                "correct_loocv": int(pred == expected_fam),
            })
    with (out / "orth_r03_hmm_loocv.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(loocv_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(loocv_rows)
    n_loo_ok = sum(r["correct_loocv"] for r in loocv_rows)
    print(f"[ORTH-R03 LOOCV] Multi-seed leave-one-out accuracy: {n_loo_ok}/{len(loocv_rows)} ({100.0 * n_loo_ok / len(loocv_rows):.1f}%)")

    # =========================================================================
    # 2c. SHA-256 deduplicated benchmark across references + all R05 targets
    # =========================================================================
    dedup_targets = {}  # sha -> {"target": ..., "aliases": [...], "group": ..., "org": ..., "seq": ...}
    for pname, slist in [
        ("CYP93C", cyp93c_seeds),
        ("CYP71F53_clade", cyp71f_cands),
        ("CYP736D", cyp736d_seeds),
        ("CYP736_nonD", nond_accs),
        ("CYP71_clan_decoy", decoy_seeds),
    ]:
        for sid, seq, org, _, _ in slist:
            sh = sha12(seq)
            if sh not in dedup_targets:
                dedup_targets[sh] = {"target": sid, "aliases": [sid], "group": pname, "org": org, "seq": seq}
            elif sid not in dedup_targets[sh]["aliases"]:
                dedup_targets[sh]["aliases"].append(sid)

    # Also include Aegilops tauschii A0A453M9E2 explicitly
    sh_aeg = sha12(aegts_seq)
    if sh_aeg not in dedup_targets:
        dedup_targets[sh_aeg] = {
            "target": "Aegilops|A0A453M9E2", "aliases": ["A0A453M9E2"],
            "group": "Aegilops_tauschii_D_subgenome", "org": "Aegilops tauschii subsp. strangulata", "seq": aegts_seq,
        }

    for tid, (tname, org, seq, _, _) in all_full_targets.items():
        sh = sha12(seq)
        acc = tid.split("|")[1]
        if sh not in dedup_targets:
            dedup_targets[sh] = {"target": tid, "aliases": [acc], "group": tname, "org": org, "seq": seq}
        elif acc not in dedup_targets[sh]["aliases"]:
            dedup_targets[sh]["aliases"].append(acc)

    bench_list = [(v["target"], v["seq"]) for v in dedup_targets.values()]
    hmm_scores = {pname: run_hmmsearch(hmms[pname], bench_list) for pname in profile_defs}
    score_rows = []
    for sh, info in dedup_targets.items():
        tid = info["target"]
        sc93 = hmm_scores["CYP93C"].get(tid, ("", ""))
        sc71 = hmm_scores["CYP71F53_clade"].get(tid, ("", ""))
        sc736d = hmm_scores["CYP736D_singleton"].get(tid, ("", ""))
        sc736n = hmm_scores["CYP736_nonD_control"].get(tid, ("", ""))
        sc736f = hmm_scores["CYP736_family"].get(tid, ("", ""))
        scdec = hmm_scores["CYP71_clan_decoy"].get(tid, ("", ""))
        d_minus_n = round(sc736d[1] - sc736n[1], 1) if (sc736d[1] != "" and sc736n[1] != "") else ""
        fam_bits = {
            "CYP93C": sc93[1] if sc93[1] != "" else -1.0,
            "CYP71F53_clade": sc71[1] if sc71[1] != "" else -1.0,
            "CYP736_family": sc736f[1] if sc736f[1] != "" else -1.0,
            "CYP71_clan_decoy": scdec[1] if scdec[1] != "" else -1.0,
        }
        ranked = sorted(fam_bits.items(), key=lambda kv: -kv[1])
        best_prof = ranked[0][0] if ranked[0][1] > 0 else "none"
        margin = round(ranked[0][1] - max(ranked[1][1], 0.0), 1) if ranked[0][1] > 0 else 0.0
        score_rows.append({
            "target": tid,
            "alias_accessions": ";".join(info["aliases"]),
            "sha256_12": sh,
            "in_training_set": int(sh in training_shas),
            "group": info["group"],
            "organism": info["org"],
            "length": len(info["seq"]),
            "CYP93C_bits": sc93[1],
            "CYP71F53_bits": sc71[1],
            "CYP736D_bits": sc736d[1],
            "CYP736_nonD_bits": sc736n[1],
            "CYP736_fam_bits": sc736f[1],
            "CYP71_decoy_bits": scdec[1],
            "D_minus_nonD_bits": d_minus_n,
            "top_profile_diagnostic": best_prof,
            "top_margin_bits": margin,
        })
    with (out / "orth_r03_hmm_benchmark_scores.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(score_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(score_rows)

    print("\n=== ORTH-R03 HMM BENCHMARK SUMMARY (DEDUPLICATED BY SHA-256) ===")
    print(f"  Total unique benchmark sequences: {len(score_rows)} (in_training={sum(r['in_training_set'] for r in score_rows)}, held_out_proteome={sum(1 - r['in_training_set'] for r in score_rows)})")
    for grp_name in ["CYP93C", "CYP71F53_clade", "CYP736D", "CYP736_nonD", "CYP71_clan_decoy"]:
        sub = [r for r in score_rows if r["group"] == grp_name]
        wins = Counter(r["top_profile_diagnostic"] for r in sub)
        print(f"  {grp_name:18s} (n={len(sub):2d}, in-sample): top_profile={dict(wins)}")
    held_irid = [r for r in score_rows if "Iridaceae" in r["group"] and r["in_training_set"] == 0 and r["D_minus_nonD_bits"] != "" and r["D_minus_nonD_bits"] > 0]
    print(f"  Held-out Iridaceae targets with D_minus_nonD_bits > 0: {len(held_irid)}")
    for r in sorted(held_irid, key=lambda x: -x["D_minus_nonD_bits"])[:5]:
        print(f"    {r['target']} ({r['alias_accessions']}, {r['organism']}): CYP736D={r['CYP736D_bits']}, D-nonD=+{r['D_minus_nonD_bits']}, top={r['top_profile_diagnostic']}")
    held_all = [r for r in score_rows if r["in_training_set"] == 0]
    print(f"  Held-out proteome top_profile distribution (n={len(held_all)}): {dict(Counter(r['top_profile_diagnostic'] for r in held_all))}")

    # =========================================================================
    # 3. CYP71F-R04 / R06: 100-bootstrap Kimura-distance NJ phylogeny (rooted on CYP93C)
    # =========================================================================
    phylo_seqs = {
        "TaCYP71F53_Wheat": ta71f53_seq,
        "Aegts_A0A453M9E2_100pct": aegts_seq,
        "TaCYP71C164_Wheat": ta71c164_seq,
        "BcIFS_CYP736D_Iris": bcifs_seq,
    }
    quotas = [
        ("Triticum_aestivum_UP000019116", "Ta", 5),
        ("Brachypodium_distachyon_UP000008810", "Bd", 3),
        ("Hordeum_vulgare_tax4513", "Hv", 3),
        ("Oryza_sativa_UP000059680", "Os", 3),
        ("Zea_mays_UP000007305", "Zm", 2),
        ("Iridaceae_NCBI_Protein_P450", "Irid", 3),
    ]
    for tname, pref, qn in quotas:
        cands = [(tid, data) for tid, data in all_full_targets.items() if data[0] == tname]
        cands.sort(key=lambda kv: -kv[1][3])
        added = 0
        for tid, (_, org, seq, id_ta, _) in cands:
            if id_ta >= 99.5:
                continue
            if any(blosum_id(aligner, seq, es) >= 96.0 for es in phylo_seqs.values()):
                continue
            acc = tid.split("|")[1].replace(".", "_")
            phylo_seqs[f"{pref}_{acc}_{int(round(id_ta))}pct"] = seq
            added += 1
            if added >= qn:
                break
    outgroup_tips = []
    for sid, seq, _, _, _ in cyp93c_seeds[:2]:
        phylo_seqs[sid] = seq
        outgroup_tips.append(sid)
    for sid, seq, _, _, _ in nond_accs[:2]:
        phylo_seqs[sid] = seq

    pseqs = [pyfamsa.Sequence(k.encode("ascii"), v.encode("ascii")) for k, v in phylo_seqs.items()]
    msa_p = pyfamsa.Aligner(threads=1).align(pseqs)
    aln_p = {s.id.decode("ascii"): s.sequence.decode("ascii") for s in msa_p}
    with (out / "cyp71f_r04_r06_msa.fasta").open("w", encoding="utf-8", newline="\n") as f:
        for k, v in aln_p.items():
            f.write(f">{k}\n{v}\n")

    tree, _, _ = bootstrap_nj(aln_p, outgroup_tips=outgroup_tips, n_boot=args.n_boot, seed=42)
    with (out / "cyp71f_r04_r06_nj_boot100.nwk").open("w", encoding="utf-8", newline="\n") as f:
        NewickIO.write([tree], f)

    clade_rows = []
    for cl in tree.get_nonterminals():
        tips = sorted(t.name for t in cl.get_terminals())
        if 2 <= len(tips) <= len(phylo_seqs) - 2 and cl.confidence is not None:
            clade_rows.append({
                "rooting": "rooted_on_CYP93C_outgroup",
                "algorithm": "Kimura_distance_NJ",
                "bootstrap_pct": cl.confidence,
                "n_tips": len(tips),
                "contains_TaCYP71F53": int("TaCYP71F53_Wheat" in tips),
                "contains_BcIFS": int("BcIFS_CYP736D_Iris" in tips),
                "tips": ";".join(tips),
            })
    clade_rows.sort(key=lambda r: (-r["contains_TaCYP71F53"], r["n_tips"]))
    with (out / "cyp71f_r04_r06_clade_support.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(clade_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(clade_rows)
    print(f"\n[CYP71F-R04/06] Built {len(phylo_seqs)}-tip {args.n_boot}-bootstrap Kimura-NJ tree (rooted on {outgroup_tips}, MSA {len(next(iter(aln_p.values())))} cols)")
    for cr in [r for r in clade_rows if r["contains_TaCYP71F53"]][:6]:
        print(f"  TaCYP71F53 clade (n={cr['n_tips']:2d}, boot={cr['bootstrap_pct']:3d}%): {cr['tips'][:115]}")
    print(f"[DONE] Completed UTC {datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}")


if __name__ == "__main__":
    main()
