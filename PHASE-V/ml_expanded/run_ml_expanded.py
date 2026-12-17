import csv, pathlib, re, subprocess

def read_fasta(path):
    seqs = {}
    cur = None
    buf = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line: continue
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

BASE_DIR = pathlib.Path.home() / "cyp736d-landscape" / "results"
OUT_DIR = BASE_DIR / "phase-v-ml-expanded"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# 1. Load 250-taxon base panel
base_faa = BASE_DIR / "phase-v-ml" / "cyp736_iris_rice_combined.fasta"
seqs = {k: re.sub(r"[^A-Za-z]", "", v.upper()) for k, v in read_fasta(base_faa).items()}
n_base = len(seqs)

# 2. Add non-redundant Wave 2 Iridaceae WGS loci (>=200 aa, dedup identical seqs per species)
w2_faa = read_fasta(BASE_DIR / "iridaceae_wave2" / "iridaceae_wgs_cyp736_candidates.faa")
w2_meta = {}
with (BASE_DIR / "iridaceae_wave2" / "iridaceae_wgs_cyp736_candidates.tsv").open(encoding="utf-8") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        w2_meta[row["locus_id"]] = row

added_w2 = []
seen_w2_seqs = set()
for lid, raw_s in w2_faa.items():
    m = w2_meta.get(lid, {})
    s = re.sub(r"[^A-Za-z]", "", raw_s.upper())
    org = m.get("organism", "").replace(" ", "_")
    if len(s) >= 200 and (org, s) not in seen_w2_seqs:
        seen_w2_seqs.add((org, s))
        tag = f"{lid}_{org}"
        seqs[tag] = s
        added_w2.append((tag, len(s), m.get("motif", ""), m.get("bc_pid", ""), m.get("slf_pid", "")))

# 3. Add Wave 1 Asparagales TSA CYP736-clade hits (>=50% to BcIFS or ONK, >=130 aa)
added_w1 = []
w1_dir = BASE_DIR / "genome-wave1-asparagales"
w1_seq_map = {}
for fp in list(w1_dir.glob("*.faa")) + list(w1_dir.glob("*.fasta")):
    for k, v in read_fasta(fp).items():
        w1_seq_map[k] = re.sub(r"[^A-Za-z]", "", v.upper())

w1_tsvs = [p for p in w1_dir.glob("*.tsv") if "cand" in p.name.lower() or "msa" in p.name.lower()]
for tsv in w1_tsvs:
    with tsv.open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            vals = {k.lower(): v for k, v in row.items()}
            bc = float(vals.get("bc_pid") or vals.get("pid_bcifs") or vals.get("bcifs_pid") or vals.get("id_bcifs") or 0)
            onk = float(vals.get("onk_pid") or vals.get("pid_onk") or vals.get("onk66679_pid") or vals.get("id_onk") or 0)
            if max(bc, onk) >= 50.0:
                cid = vals.get("seq_id") or vals.get("orf_id") or vals.get("transcript_id") or vals.get("candidate_id") or vals.get("hit_id") or ""
                sp = (vals.get("species") or vals.get("organism") or vals.get("tsa") or "W1").replace(" ", "_").replace("(", "").replace(")", "")
                raw_s = vals.get("sequence") or vals.get("aa_seq") or w1_seq_map.get(cid, "")
                if not raw_s and cid:
                    for k, v in w1_seq_map.items():
                        if cid in k or k in cid:
                            raw_s = v; break
                clean_s = re.sub(r"[^A-Za-z]", "", raw_s.upper())
                if len(clean_s) >= 130:
                    safe_id = re.sub(r"[^A-Za-z0-9_.-]", "_", f"W1_{sp}_{cid}")
                    if safe_id not in seqs:
                        seqs[safe_id] = clean_s
                        added_w1.append((safe_id, len(clean_s), bc, onk))

comb_faa = OUT_DIR / "expanded_combined.fasta"
with comb_faa.open("w", encoding="utf-8") as fh:
    for k, v in seqs.items():
        fh.write(f">{k}\n{v}\n")

print(f"[INFO] Combined panel: base={n_base} + wave2={len(added_w2)} + wave1={len(added_w1)} = {len(seqs)} taxa", flush=True)
for x in added_w2: print("  +W2:", x, flush=True)
for x in added_w1: print("  +W1:", x, flush=True)

aln_faa = OUT_DIR / "expanded_full.aln.fasta"
print("[INFO] Running MAFFT --auto --thread 24...", flush=True)
with aln_faa.open("w", encoding="utf-8") as out_fh:
    subprocess.run(["mafft", "--auto", "--thread", "24", str(comb_faa)], stdout=out_fh, check=True)

prefix = OUT_DIR / "ml_expanded"
print("[INFO] Running IQ-TREE2 -m Q.PLANT+I+R7 -bb 1000 -alrt 1000 -asr -nt 24...", flush=True)
subprocess.run([
    "iqtree2", "-s", str(aln_faa),
    "-m", "Q.PLANT+I+R7",
    "-bb", "1000", "-alrt", "1000", "-asr",
    "-nt", "24", "-seed", "20261217",
    "-pre", str(prefix), "-redo"
], check=True)
print("[DONE] Expanded ML + ASR complete!", flush=True)
