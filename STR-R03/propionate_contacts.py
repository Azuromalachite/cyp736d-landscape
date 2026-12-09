# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biopython",
#     "numpy",
# ]
# ///
"""Screen protein N/O heavy atoms within 3.5 A of heme propionate oxygens across all 5 AF3 models."""

import argparse
import csv
import io
import sys
import zipfile
from collections import defaultdict

import numpy as np
from Bio.PDB import MMCIFParser


def main():
    parser = argparse.ArgumentParser(description="Heme propionate contact screen on an AF3 Server ZIP archive.")
    parser.add_argument("zip_path", help="Path to AF3 Server ZIP archive (e.g., fold_bcifs_43_525_hem.zip).")
    parser.add_argument("--offset", type=int, default=42, help="Residue numbering offset to full-length sequence (default: 42 for BcIFS 43-525; use 0 for full-length).")
    parser.add_argument("--cutoff", type=float, default=3.5, help="Euclidean distance cutoff in Angstrom (default: 3.5).")
    args = parser.parse_args()

    contacts = defaultdict(list)
    with zipfile.ZipFile(args.zip_path) as z:
        for k in range(5):
            name = next(n for n in z.namelist() if n.endswith(f"model_{k}.cif"))
            s = MMCIFParser(QUIET=True).get_structure("x", io.StringIO(z.read(name).decode("utf-8")))
            he = next(r for r in s.get_residues() if r.resname == "HEM")
            for r in s[0]["A"]:
                for a in r:
                    if a.element not in ("N", "O"):
                        continue
                    for h in ("O1A", "O2A", "O1D", "O2D"):
                        d = float(a - he[h])
                        if d <= args.cutoff:
                            contacts[(r.id[1] + args.offset, r.resname, a.name, h)].append(d)

    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    w.writerow(["residue_full", "residue_name", "protein_atom", "heme_atom", "samples_within_3.5A", "median_A_among_contacts"])
    for key, v in sorted(contacts.items(), key=lambda x: (-len(x[1]), float(np.median(x[1])))):
        w.writerow([*key, len(v), f"{float(np.median(v)):.4f}"])


if __name__ == "__main__":
    main()
