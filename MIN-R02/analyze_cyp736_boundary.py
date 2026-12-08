"""MIN-R02/03 & STR-R05: Identify non-Pro heme-motif outliers and BcIFS structural insertions."""

import json
import pathlib
import re
from difflib import SequenceMatcher

MIN1 = pathlib.Path(r"C:\Users\user\Documents\antigravity\intelligent-mendel\cyp_atlas\MIN-R01")
MIN2 = pathlib.Path(r"C:\Users\user\Documents\antigravity\intelligent-mendel\cyp_atlas\MIN-R02")

bc_seq = (MIN2 / "bcifs_wyv92565.fasta").read_text(encoding="utf-8").splitlines()[1]
up = json.loads((MIN1 / "uniprot_cyp736_all.json").read_text(encoding="utf-8"))["results"]

print("=== Non-Pro residue immediately before FxxGxRxCxG across 250 UniProt CYP736s ===")
for r in up:
    seq = (r.get("sequence") or {}).get("value", "")
    m = re.search(r"(.)F..G.R.C.G", seq)
    if m and m.group(1) != "P":
        org = (r.get("organism") or {}).get("scientificName")
        nm = (r.get("proteinDescription") or {}).get("recommendedName", {}).get("fullName", {}).get("value") or (
            ((r.get("proteinDescription") or {}).get("submissionNames") or [{}])[0].get("fullName", {}).get("value")
        )
        id_pct = SequenceMatcher(None, bc_seq, seq, autojunk=False).ratio() * 100
        print(f"  {r['primaryAccession']:12s} | aa={m.group(1)} | {m.group(0)} | id={id_pct:4.1f}% | {org} | {nm}")

# Compare BcIFS (531 aa) vs closest CYP736A12 (A0A371G8U6, 505 aa)
cyp736a = [r for r in up if r["primaryAccession"] == "A0A371G8U6"][0]["sequence"]["value"]
sm = SequenceMatcher(None, bc_seq, cyp736a, autojunk=False)
print("\n=== Major insertions/divergences in BcIFS (531 aa) vs CYP736A12 A0A371G8U6 (505 aa) ===")
for tag, i1, i2, j1, j2 in sm.get_opcodes():
    if tag in ("insert", "replace", "delete") and (i2 - i1) - (j2 - j1) >= 4:
        print(f"  {tag:7s} BcIFS[{i1+1}..{i2}] (len={i2-i1}) vs 736A[{j1+1}..{j2}] (len={j2-j1}): {bc_seq[i1:i2]}")

# Also check if BcIFS N-terminus vs C-terminus or internal loop holds the extra ~26 aa
print("\n=== BcIFS N-term (1..65) vs 736A (1..55) ===")
print("BcIFS:", bc_seq[:65])
print("736A :", cyp736a[:55])
