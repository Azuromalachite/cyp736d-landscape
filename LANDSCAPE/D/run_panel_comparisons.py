#!/usr/bin/env python3
"""Reproducible batch runner for Workstream D structural comparisons (anchor-indexed and direct I-K core modes)."""

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
COMPARE_PY = HERE / "compare_models.py"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--afdb-dir", type=Path, required=True, help="Directory with AF-*-F1.cif files.")
    p.add_argument("--pdb-dir", type=Path, default=ROOT / "STR-R01/structures", help="Directory with experimental PDB mmCIF files.")
    p.add_argument("--anchor", type=Path, default=ROOT / "MIN-R02/bcifs_wyv92565.fasta")
    p.add_argument("--work-dir", type=Path, required=True, help="Temporary directory for per-pair JSON outputs.")
    p.add_argument("--out-tsv", type=Path, default=HERE / "structural_comparisons_executed.tsv")
    a = p.parse_args()

    a.work_dir.mkdir(parents=True, exist_ok=True)
    pairs = [
        ("AF_A0A4S4E4Q8_vs_AF_A0A0G7ZP13", "anchor", "heme_free_AF_vs_heme_free_AF", a.afdb_dir / "AF-A0A4S4E4Q8-F1.cif", "A", a.afdb_dir / "AF-A0A0G7ZP13-F1.cif", "A", True, True),
        ("AF_A0A4S4E4Q8_vs_AF_A0A0E3SY51", "anchor", "heme_free_AF_vs_heme_free_AF", a.afdb_dir / "AF-A0A4S4E4Q8-F1.cif", "A", a.afdb_dir / "AF-A0A0E3SY51-F1.cif", "A", True, True),
        ("AF_A0A4S4E4Q8_vs_AF_A0A371G8U6", "anchor", "heme_free_AF_vs_heme_free_AF", a.afdb_dir / "AF-A0A4S4E4Q8-F1.cif", "A", a.afdb_dir / "AF-A0A371G8U6-F1.cif", "A", True, True),
        ("AF_A0A4S4E4Q8_vs_AF_A0A072UMR6", "anchor", "heme_free_AF_vs_heme_free_AF", a.afdb_dir / "AF-A0A4S4E4Q8-F1.cif", "A", a.afdb_dir / "AF-A0A072UMR6-F1.cif", "A", True, True),
        ("AF_A0A072UMR6_vs_PDB_8E83_A_direct", "direct", "heme_free_AF_vs_heme_only_crystal", a.afdb_dir / "AF-A0A072UMR6-F1.cif", "A", a.pdb_dir / "pdb_00008e83.cif", "A", True, False),
        ("AF_A0A072UMR6_vs_PDB_8E83_B_direct", "direct", "heme_free_AF_vs_heme_only_crystal", a.afdb_dir / "AF-A0A072UMR6-F1.cif", "A", a.pdb_dir / "pdb_00008e83.cif", "B", True, False),
        ("AF_A0A072UMR6_vs_PDB_5YLW_A_direct", "direct", "heme_free_AF_vs_heme_only_crystal", a.afdb_dir / "AF-A0A072UMR6-F1.cif", "A", a.pdb_dir / "pdb_00005ylw.cif", "A", True, False),
        ("PDB_5YLW_A_vs_PDB_8E83_A_direct", "direct", "heme_only_crystal_vs_heme_only_crystal", a.pdb_dir / "pdb_00005ylw.cif", "A", a.pdb_dir / "pdb_00008e83.cif", "A", False, False),
        ("PDB_5YLW_A_vs_PDB_8E83_B_direct", "direct", "heme_only_crystal_vs_heme_only_crystal", a.pdb_dir / "pdb_00005ylw.cif", "A", a.pdb_dir / "pdb_00008e83.cif", "B", False, False),
    ]

    rows = []
    for name, mode, state_class, ref, rc, tgt, tc, ref_p, tgt_p in pairs:
        out_j = a.work_dir / f"{name}.json"
        cmd = [
            sys.executable, str(COMPARE_PY),
            "--alignment-mode", mode,
            "--anchor", str(a.anchor),
            "--ref", str(ref), "--ref-chain", rc,
            "--target", str(tgt), "--target-chain", tc,
            "--out", str(out_j),
        ]
        if ref_p:
            cmd.append("--ref-predicted")
        if tgt_p:
            cmd.append("--target-predicted")
        if ref_p or tgt_p:
            cmd.extend(["--min-confidence", "70"])
        res = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", check=True)
        print(res.stdout.strip())
        d = json.loads(out_j.read_text(encoding="utf-8"))
        regs = d["regions"]
        rows.append({
            "comparison": name,
            "alignment_mode": mode,
            "state_class": state_class,
            "ref_file": d["ref_file"],
            "ref_chain": d["ref_chain"],
            "ref_sha256_prefix": d["ref_sha256"][:12],
            "target_file": d["target_file"],
            "target_chain": d["target_chain"],
            "target_sha256_prefix": d["target_sha256"][:12],
            "ref_plddt_filter": d["ref_predicted_filter"] if d["ref_predicted_filter"] is not None else "none",
            "target_plddt_filter": d["target_predicted_filter"] if d["target_predicted_filter"] is not None else "none",
            "direct_seq_id_pct": d["direct_seq_identity_pct"] if d["direct_seq_identity_pct"] is not None else "",
            "core_n": d["core_n"],
            "core_rmsd_A": d["core_rmsd_A"],
            "I_helix_rmsd_A": regs["I_helix"]["rmsd_A"] if "I_helix" in regs else "",
            "proximal_loop_rmsd_A": regs["proximal_loop"]["rmsd_A"] if "proximal_loop" in regs else "",
            "L_helix_rmsd_A": regs["L_helix"]["rmsd_A"] if "L_helix" in regs else "",
            "C_term_rmsd_A": regs["C_term"]["rmsd_A"] if "C_term" in regs else "",
        })

    a.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with a.out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows)} comparisons -> {a.out_tsv}")


if __name__ == "__main__":
    main()
