# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biopython",
# ]
# ///
"""Compute exact sequence/construct crosswalk between submitted MtCYP93C20 (A0A072UMR6, 522 aa) and deposited PDB 8E83."""

import json
import os
import zipfile
from Bio.Align import PairwiseAligner
from Bio.PDB import MMCIFParser
from Bio.SeqUtils import seq1

ZIP_MT = r"C:\Users\user\Documents\antigravity\intelligent-mendel\cyp_atlas\COFOLD\af3_panel_zips\fold_mtcyp93c20_a0a072umr6_hem.zip"
CIF_8E83 = r"C:\Users\user\Documents\antigravity\intelligent-mendel\cyp_atlas\STR-R01\structures\pdb_00008e83.cif"
OUT_TSV = r"C:\Users\user\Documents\antigravity\intelligent-mendel\cyp_atlas\STR-R03\cyp93c20_8e83_crosswalk.tsv"


def main():
    with zipfile.ZipFile(ZIP_MT) as z:
        j = json.loads(z.read(next(n for n in z.namelist() if n.endswith("job_request.json"))))[0]
        sub_seq = j["sequences"][0]["proteinChain"]["sequence"]

    # Read entity_poly_seq (full deposited construct) & resolved residues in Chains A and B from 8E83 mmCIF
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    d = MMCIF2Dict(CIF_8E83)
    # _entity_poly.pdbx_seq_one_letter_code_can
    can_seqs = d.get("_entity_poly.pdbx_seq_one_letter_code_can", [])
    dep_seq = (can_seqs[0] if isinstance(can_seqs, list) else can_seqs).replace("\n", "").replace(" ", "")

    p = MMCIFParser(QUIET=True)
    st = p.get_structure("8E83", CIF_8E83)
    chain_info = {}
    for ch_id in ("A", "B"):
        res_list = [r for r in st[0][ch_id] if r.id[0] == " " and "CA" in r]
        nums = [r.id[1] for r in res_list]
        missing = [x for x in range(min(nums), max(nums) + 1) if x not in set(nums)]
        chain_info[ch_id] = {
            "resolved_n": len(res_list),
            "first_res": f"{seq1(res_list[0].resname)}{nums[0]}",
            "last_res": f"{seq1(res_list[-1].resname)}{nums[-1]}",
            "internal_missing_nums": missing,
            "res_map": {r.id[1]: seq1(r.resname) for r in res_list},
        }

    # Global alignment between submitted A0A072UMR6 (522 aa) and 8E83 deposited construct
    al = PairwiseAligner(mode="global")
    al.match_score = 2
    al.mismatch_score = -1
    al.open_gap_score = -5
    al.extend_gap_score = -0.5
    aln = al.align(sub_seq, dep_seq)[0]
    aligned_pairs = [(i, j) for (s, t), (u, v) in zip(*aln.aligned) for i, j in zip(range(s, t), range(u, v))]
    matches = sum(1 for i, j in aligned_pairs if sub_seq[i] == dep_seq[j])
    diffs = [(i + 1, sub_seq[i], j + 1, dep_seq[j]) for i, j in aligned_pairs if sub_seq[i] != dep_seq[j]]

    # Also check direct residue-number comparison against 8E83 Chain A auth numbering
    auth_diffs = []
    for num, aa_8e83 in sorted(chain_info["A"]["res_map"].items()):
        if 1 <= num <= len(sub_seq):
            aa_sub = sub_seq[num - 1]
            if aa_sub != aa_8e83:
                auth_diffs.append((num, aa_sub, aa_8e83))

    rows = [
        ("submitted_AF3_seq", "MtCYP93C20 (UniProt A0A072UMR6)", f"len={len(sub_seq)}", f"1..{len(sub_seq)}"),
        ("8E83_deposited_entity1", "PDB 8E83 entity 1 canonical seq", f"len={len(dep_seq)}", f"N-term prefix: {dep_seq[:15]}... | C-term: ...{dep_seq[-10:]}"),
        ("8E83_chainA_resolved", "PDB 8E83 Chain A modeled CA", f"n={chain_info['A']['resolved_n']}", f"{chain_info['A']['first_res']}..{chain_info['A']['last_res']} (missing internal: {chain_info['A']['internal_missing_nums']})"),
        ("8E83_chainB_resolved", "PDB 8E83 Chain B modeled CA", f"n={chain_info['B']['resolved_n']}", f"{chain_info['B']['first_res']}..{chain_info['B']['last_res']} (missing internal: {chain_info['B']['internal_missing_nums']})"),
        ("aligned_identity", "A0A072UMR6 vs 8E83 entity 1", f"{matches}/{len(aligned_pairs)} ({100*matches/len(aligned_pairs):.2f}%)", f"substitutions(sub_pos,sub_aa,dep_pos,dep_aa)={diffs}"),
        ("auth_numbering_check", "A0A072UMR6(pos) vs 8E83 Chain A(auth_seq_id)", f"diffs={len(auth_diffs)}", f"auth_diffs(pos,A0A072UMR6,8E83_A)={auth_diffs}"),
    ]

    with open(OUT_TSV, "w", encoding="utf-8", newline="\n") as f:
        f.write("field\tsource\tmetric\tdetail\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
    for r in rows:
        print(f"{r[0]:<24} | {r[2]:<22} | {r[3]}")


if __name__ == "__main__":
    main()
