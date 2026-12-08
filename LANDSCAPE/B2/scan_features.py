#!/usr/bin/env python3
"""Anchor-mapped feature atlas; retain all hits, no activity assignments."""
import argparse, csv, hashlib, json, re
from pathlib import Path
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices

ROOT = Path(__file__).resolve().parents[2]
ANCHOR = ROOT / "MIN-R02/bcifs_wyv92565.fasta"
MOTIF = re.compile(r"[A-Z]F..G.R.C.G")

def align_map(a, b, gap_open=-10, gap_extend=-0.5):
    al = Align.PairwiseAligner(mode="global")
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score, al.extend_gap_score = gap_open, gap_extend
    # BLOSUM62 has no U/O/J; reject rather than silently impute.
    valid = set(al.substitution_matrix.alphabet)
    if set(a+b) - valid:
        raise ValueError("sequence contains unsupported residues")
    aln = al.align(a,b)[0]
    mapping = {}
    for (i,j),(k,l) in zip(*aln.aligned):
        mapping.update(zip(range(int(i)+1,int(j)+1), range(int(k)+1,int(l)+1)))
    matches = sum(a[i-1] == b[j-1] for i,j in mapping.items())
    return mapping, matches, aln.length

def mapped_window(seq, mapping, lo, hi):
    return "".join(seq[mapping[i]-1] if i in mapping else "-" for i in range(lo,hi+1))

def scan(a, b):
    m, ident, cols = align_map(a,b)
    m2, _, _ = align_map(a,b,-12,-1)
    motifs = list(MOTIF.finditer(b))
    flanks = (m.get(270),m.get(289))
    span = b[flanks[0]:flanks[1]-1] if all(flanks) and flanks[1]>flanks[0] else None
    return dict(length=len(b), identity_columns=ident/cols, identity_shorter=ident/min(len(a),len(b)),
                identity_longer=ident/max(len(a),len(b)), paired_residues=len(m),
                anchor_coverage=len(m)/len(a), target_coverage=len(m)/len(b),
                motif_count=len(motifs), motif_hits=";".join(f"{x.start()+1}:{x.group()}" for x in motifs),
                anchor_222=mapped_window(b,m,222,222), anchor_330=mapped_window(b,m,330,330),
                anchor_456=mapped_window(b,m,456,456), mapped_326_331=mapped_window(b,m,326,331),
                mapped_456_466=mapped_window(b,m,456,466), mapped_271_288=mapped_window(b,m,271,288),
                segment_between_flanks=span, segment_length=len(span) if span is not None else None,
                landmark_mapping_stable=all(m.get(i)==m2.get(i) for i in [222,270,289,330,456,464]),
                alignment_method="BLOSUM62_global_open10_extend0.5_first_optimum")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--targets",required=True,type=Path);p.add_argument("--out",required=True,type=Path)
    args=p.parse_args()
    a=str(SeqIO.read(ANCHOR,"fasta").seq).upper().rstrip("*")
    assert len(a)==531 and a[221]=="L" and a[329]=="T" and a[455]=="S"
    seen={};rows=[];ids=set()
    for r in SeqIO.parse(args.targets,"fasta"):
        if r.id in ids: raise ValueError("duplicate target identifier: "+r.id)
        ids.add(r.id)
        b=str(r.seq).upper().rstrip("*")
        h=hashlib.sha256(b.encode()).hexdigest()
        if h not in seen:
            try: seen[h]=scan(a,b)
            except ValueError as e: seen[h]={"length":len(b),"error":str(e)}
        rows.append(dict(id=r.id,sha256=h,**seen[h]))
    if not rows: raise ValueError("empty FASTA")
    args.out.parent.mkdir(parents=True,exist_ok=True)
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with args.out.open("w") as f:
        w=csv.DictWriter(f,keys,delimiter="\t");w.writeheader();w.writerows(rows)
    args.out.with_suffix(".json").write_text(json.dumps({"target_sha256":hashlib.sha256(args.targets.read_bytes()).hexdigest(),"anchor_sha256":hashlib.sha256(a.encode()).hexdigest(),"records":len(rows),"unique_sequences":len(seen),"errors":sum("error" in r for r in rows)},indent=2)+"\n")
if __name__=="__main__": main()
