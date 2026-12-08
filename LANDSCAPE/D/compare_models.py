#!/usr/bin/env python3
"""Core-fit CA comparison indexed to BcIFS sequence, not PDB numbering."""
import argparse, hashlib, importlib.util, json
from pathlib import Path
import numpy as np
from Bio import SeqIO
from Bio.PDB import PDBParser, MMCIFParser
from Bio.SeqUtils import seq1
ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location("scan",ROOT/"LANDSCAPE/B2/scan_features.py")
scan=importlib.util.module_from_spec(spec);spec.loader.exec_module(scan)
def load(path,chain):
    parser=MMCIFParser(QUIET=True) if path.suffix.lower() in (".cif",".mmcif") else PDBParser(QUIET=True)
    model=next(parser.get_structure("x",str(path)).get_models())
    residues=[r for r in model[chain] if r.id[0]==" " and "CA" in r]
    if not residues: raise ValueError("no protein CA residues")
    seq="".join(seq1(r.resname,undef_code="X") for r in residues)
    return seq,residues
def rms(x):
    return float(np.sqrt(np.mean(np.sum(x*x,axis=1))))
def fit(x,y):
    xc=x-x.mean(0);yc=y-y.mean(0)
    u,_,vt=np.linalg.svd(yc.T@xc)
    d=np.eye(3);d[-1,-1]=np.linalg.det(u@vt)
    rot=u@d@vt
    return rot,x.mean(0)-y.mean(0)@rot
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("ref","target","out"):p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--ref-chain",default="A");p.add_argument("--target-chain",default="A")
    p.add_argument("--predicted",action="store_true",help="both models predicted with pLDDT in B factor")
    p.add_argument("--min-confidence",type=float,default=70)
    a=p.parse_args()
    anchor=str(SeqIO.read(scan.ANCHOR,"fasta").seq)
    s1,r1=load(a.ref,a.ref_chain);s2,r2=load(a.target,a.target_chain)
    m1,_,_=scan.align_map(anchor,s1);m2,_,_=scan.align_map(anchor,s2)
    common=sorted(set(m1)&set(m2))
    def confidence(i):
        return min(r1[m1[i]-1]["CA"].bfactor,r2[m2[i]-1]["CA"].bfactor)
    usable=[i for i in common if not a.predicted or confidence(i)>=a.min_confidence]
    regions={"insertion_candidate":(271,288),"I_helix":(326,335),"proximal_loop":(456,466)}
    core=[i for i in usable if 60<=i<=520 and not any(lo<=i<=hi for lo,hi in [(260,300),(320,340),(448,470)])]
    if len(core)<50: raise ValueError("too few mapped core residues")
    def xyz(indices,mp,rs):return np.array([rs[mp[i]-1]["CA"].coord for i in indices])
    x,y=xyz(core,m1,r1),xyz(core,m2,r2);rot,t=fit(x,y)
    def region(lo,hi):
        ids=[i for i in usable if lo<=i<=hi]
        dif=xyz(ids,m2,r2)@rot+t-xyz(ids,m1,r1) if ids else None
        return dict(anchor_span=[lo,hi],paired_usable=len(ids),reference_mapped=sum(i in m1 for i in range(lo,hi+1)),
                    target_mapped=sum(i in m2 for i in range(lo,hi+1)),rmsd_A=rms(dif) if ids else None)
    result=dict(ref_sha256=hashlib.sha256(a.ref.read_bytes()).hexdigest(),target_sha256=hashlib.sha256(a.target.read_bytes()).hexdigest(),
                ref_chain=a.ref_chain,target_chain=a.target_chain,ref_sequence=s1,target_sequence=s2,
                confidence_filter=a.min_confidence if a.predicted else None,core_n=len(core),core_rmsd_A=rms(y@rot+t-x),
                regions={k:region(*v) for k,v in regions.items()},mapped_rows=[])
    for i in common:
        q=r1[m1[i]-1];v=r2[m2[i]-1]
        result["mapped_rows"].append(dict(anchor=i,anchor_aa=anchor[i-1],ref_id=str(q.id),target_id=str(v.id),
            ref_aa=s1[m1[i]-1],target_aa=s2[m2[i]-1],usable=i in usable,
            ref_confidence=float(q["CA"].bfactor) if a.predicted else None,target_confidence=float(v["CA"].bfactor) if a.predicted else None,
            displacement_A=float(np.linalg.norm(v["CA"].coord@rot+t-q["CA"].coord))))
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":main()
