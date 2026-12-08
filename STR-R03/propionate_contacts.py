"""Fixed-panel contact screen. Pass the BcIFS 43-525 ZIP as argv[1]."""
import sys, csv, io, zipfile
from collections import defaultdict
import numpy as np
from Bio.PDB import MMCIFParser
contacts=defaultdict(list)
with zipfile.ZipFile(sys.argv[1]) as z:
    for k in range(5):
        name=next(n for n in z.namelist() if n.endswith(f"model_{k}.cif"))
        s=MMCIFParser(QUIET=True).get_structure("x",io.StringIO(z.read(name).decode()))
        he=next(r for r in s.get_residues() if r.resname=="HEM")
        for r in s[0]["A"]:
            for a in r:
                if a.element not in ("N","O"):
                    continue
                for h in ("O1A","O2A","O1D","O2D"):
                    d=float(a-he[h])
                    if d<=3.5:
                        contacts[(r.id[1]+42,r.resname,a.name,h)].append(d)
w=csv.writer(sys.stdout,delimiter="\t",lineterminator="\n")
w.writerow(["residue_full","residue_name","protein_atom","heme_atom","samples_within_3.5A","median_A_among_contacts"])
for key,v in sorted(contacts.items(),key=lambda x:(-len(x[1]),np.median(x[1]))):
    w.writerow([*key,len(v),f"{np.median(v):.4f}"])
