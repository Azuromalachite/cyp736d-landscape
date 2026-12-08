import glob,zipfile,io,json,re,hashlib
import numpy as np,pandas as pd
from Bio.PDB import MMCIFParser
from Bio.Align import PairwiseAligner,substitution_matrices
from Bio.SeqUtils import seq1
from pathlib import Path
files=sorted(f for f in glob.glob('/mnt/data/fold*.zip') if '(1)' not in f)
al=PairwiseAligner(mode='global');al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-10;al.extend_gap_score=-.5
p=MMCIFParser(QUIET=True)
jobs={}; models={}; rows=[]
for f in files:
 z=zipfile.ZipFile(f);j=json.loads(z.read(next(n for n in z.namelist() if n.endswith('job_request.json'))))[0]; name=j['name']; seq=j['sequences'][0]['proteinChain']['sequence']; jobs[name]=seq
 for k in range(5):
  d=json.loads(z.read(next(n for n in z.namelist() if n.endswith(f'summary_confidences_{k}.json')))); s=p.get_structure('x',io.StringIO(z.read(next(n for n in z.namelist() if n.endswith(f'model_{k}.cif'))).decode()));rr=[r for r in s[0]['A'] if 'CA' in r]; assert seq==''.join(seq1(r.resname) for r in rr)
  he=[r for r in s.get_residues() if r.resname=='HEM'][0]; fe=he['FE'].coord.astype(float); n=np.array([he[x].coord for x in ['NA','NB','NC','ND']],float); macro=np.array([a.coord for a in he if re.fullmatch(r'C[1-4][ABCD]|CH[ABCD]|N[ABCD]',a.name)],float); centroid=macro.mean(0); _,_,vt=np.linalg.svd(macro-centroid); norm=vt[-1]; motif=list(re.finditer(r'[A-Z]F..G.R.C.G',seq)); assert len(motif)==1,(name,motif); cidx=motif[0].start()+8; c=rr[cidx];assert c.resname=='CYS'; sg=c['SG'].coord.astype(float); norm*=np.sign(np.dot(norm,fe-sg)); ca=np.array([r['CA'].coord for r in rr],float); conf=np.array([r['CA'].bfactor for r in rr]); heconf=np.array([a.bfactor for a in he]);
  models[name,k]=(ca,conf,centroid,norm,fe,rr,he)
  rows.append(dict(job=name,model=k,length=len(seq),seed=j['modelSeeds'][0],motif=motif[0].group(),cys_construct=cidx+1,ptm=d['ptm'],iptm=d['iptm'],ranking_score=d['ranking_score'],clash=d['has_clash'],mean_ca_plddt=conf.mean(),heme_mean_plddt=heconf.mean(),fe_s_A=np.linalg.norm(fe-sg),fe_n_mean_A=np.linalg.norm(n-fe,axis=1).mean(),fe_plane_A=np.dot(fe-centroid,norm),macrocycle_plane_rms_A=np.sqrt(np.mean(((macro-centroid)@norm)**2)),axial_deviation_deg=np.degrees(np.arccos(np.clip(np.dot((fe-sg)/np.linalg.norm(fe-sg),norm),-1,1))),loop_plddt=conf[motif[0].start():motif[0].end()].mean()))
wt='BcIFS_43_525_HEM'; mut='BcIFS_S456P_I465P_HEM'; dl='BcIFS_43_525_deltaLoop279_289_HEM'; ref=jobs[wt]; full=jobs[mut]; print('WT trimmed mutation differences',[(i+43,a,b) for i,(a,b) in enumerate(zip(ref,full[42:525])) if a!=b]);print('loop removed exact?',ref[:279-43]+ref[289-42:]==jobs[dl], ref[279-43:289-42]);print('mut motif',full[455:466]);print('full position 222',full[221]);
# common anchor coordinates (full position = ref index+43); exclude target regions and termini; filter both CA pLDDT >=70.
def mapping(a,b):
 x=al.align(a,b)[0];return {i:j for (s,t),(u,v) in zip(*x.aligned) for i,j in zip(range(s,t),range(u,v))}
def fit(x,y):
 xc=x-x.mean(0);yc=y-y.mean(0);u,_,vt=np.linalg.svd(yc.T@xc);d=np.eye(3);d[-1,-1]=np.linalg.det(u@vt);r=u@d@vt;return r,x.mean(0)-y.mean(0)@r
refmodel=models[wt,0]; x0,cf0,he0,n0,fe0,_,_=refmodel
for row in rows:
 name,k=row['job'],row['model'];ca,conf,cent,norm,fe,_,_=models[name,k];m=mapping(ref,jobs[name]); ii=[i for i,j in m.items() if 60<=i+43<=520 and not any(lo<=i+43<=hi for lo,hi in [(260,300),(320,340),(448,470)]) and min(cf0[i],conf[j])>=70]; jj=[m[i] for i in ii]; r,t=fit(x0[ii],ca[jj]); row['core_n']=len(ii);row['core_rmsd_A']=np.sqrt(np.mean(np.sum((ca[jj]@r+t-x0[ii])**2,axis=1)));row['heme_tilt_deg']=np.degrees(np.arccos(np.clip(np.dot(norm@r,n0),-1,1)));row['heme_centroid_shift_A']=np.linalg.norm(cent@r+t-he0);row['fe_shift_A']=np.linalg.norm(fe@r+t-fe0)
 for tag,lo,hi in [('ihelix',326,335),('proximal',456,466),('acidic',271,288)]:
  ids=[i for i in m if lo<=i+43<=hi]; jds=[m[i] for i in ids];row[tag+'_mapped_n']=len(ids); row[tag+'_plddt']=conf[jds].mean() if ids else np.nan; row[tag+'_rmsd_A']=np.sqrt(np.mean(np.sum((ca[jds]@r+t-x0[ids])**2,axis=1))) if ids else np.nan
 # full construct anchor sequence correspondence for position 464
 row['mapped_cys_full464']=m.get(464-43,-1)+1
out=pd.DataFrame(rows);out.to_csv('/mnt/data/af3_heme_panel_metrics.csv',index=False,float_format='%.5f');
cols=['iptm','ptm','mean_ca_plddt','heme_mean_plddt','fe_s_A','fe_n_mean_A','axial_deviation_deg','heme_tilt_deg','heme_centroid_shift_A','core_rmsd_A','proximal_rmsd_A','ihelix_rmsd_A','acidic_plddt','clash'];print(out.groupby('job')[cols].median().round(2).to_string());print('\nRANGES');print(out.groupby('job')[['fe_s_A','heme_tilt_deg','heme_centroid_shift_A','iptm','acidic_plddt']].agg(['min','max']).round(2).to_string());print('\nper model\n',out[['job','model','fe_s_A','heme_tilt_deg','heme_centroid_shift_A','iptm','clash']].round(3).to_string(index=False));print('overall',out.fe_s_A.describe(),out.clash.sum(),out.heme_tilt_deg.max())
