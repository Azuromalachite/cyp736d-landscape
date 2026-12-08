#!/usr/bin/env python3
"""Annotation-independent BLAST retrieval on an explicit local dataset."""
import argparse, hashlib, json, re, shutil, subprocess
from pathlib import Path
from Bio import SeqIO
ROOT=Path(__file__).resolve().parents[2]
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for c in iter(lambda:f.read(1048576),b""): h.update(c)
    return h.hexdigest()
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--target",type=Path,required=True)
    p.add_argument("--kind",choices=["protein","nucleotide"],required=True)
    p.add_argument("--dataset",required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--threads",type=int,default=16);a=p.parse_args()
    if a.threads<1: p.error("threads must be positive")
    tool="blastp" if a.kind=="protein" else "tblastn"
    if not all(shutil.which(x) for x in ["makeblastdb",tool]): p.error("install BLAST+")
    src=ROOT/"MIN-R01/min_r01_curated_seeds.fasta";target=a.target.resolve()
    count=0;symbols=0;ids=set()
    for r in SeqIO.parse(target,"fasta"):
        if r.id in ids: raise ValueError("duplicate target ID: "+r.id)
        ids.add(r.id);count+=1;symbols+=len(r.seq)
    if not count: raise ValueError("empty target")
    a.out.mkdir(parents=True,exist_ok=False);o=a.out.resolve()
    seen={};query=o/"queries.faa"
    with query.open("w") as f:
        for r in SeqIO.parse(src,"fasta"):
            s=str(r.seq).upper().rstrip("*")
            if not re.search(r"[A-Z]F..G.R.C.G",s): continue
            if s in seen: seen[s].append(r.id);continue
            seen[s]=[r.id];f.write(f">{r.id}\n{s}\n")
    fmt="6 qseqid sseqid pident length qlen slen qstart qend sstart send sframe evalue bitscore qcovhsp"
    cmds=[["makeblastdb","-in",str(target),"-dbtype","prot" if a.kind=="protein" else "nucl","-out","target_db"],
          [tool,"-query",str(query),"-db","target_db","-evalue","1e-5","-num_threads",str(a.threads),
           "-max_target_seqs",str(count),"-outfmt",fmt,"-out","hits.tsv"]]
    m=dict(dataset=a.dataset,kind=a.kind,target=str(target),target_sha256=sha(target),
           target_records=count,target_symbols=symbols,source_seed_sha256=sha(src),
           query_sha256=sha(query),seed_aliases=list(seen.values()),commands=cmds,status="running")
    def save(): (o/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
    save()
    try:
        for i,cmd in enumerate(cmds):
            with (o/f"step{i}.log").open("w") as f: subprocess.run(cmd,cwd=o,stdout=f,stderr=subprocess.STDOUT,check=True)
        with (o/"hits.tsv").open() as f: m["hsp_count"]=sum(1 for x in f if x.strip())
        m["status"]="searched_hits" if m["hsp_count"] else "searched_no_reported_hits"
    except BaseException:
        m["status"]="failed";raise
    finally: save()
if __name__=="__main__":main()
