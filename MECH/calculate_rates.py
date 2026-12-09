# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Compute Michaelis-Menten apparent rates (mol product / min / mol total microsomal P450) from MECH/kinetics.tsv."""

import argparse
import csv
from pathlib import Path


def rate(r: dict[str, str], s: float) -> float:
    return float(r["Vmax_mol_per_min_per_mol_total_P450"]) * s / (float(r["Km_uM"]) + s)


def main():
    p = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description="Compute apparent rates from MECH/kinetics.tsv.")
    ap.add_argument("--kinetics", type=Path, default=p / "kinetics.tsv")
    ap.add_argument("--out", type=Path, default=p / "calculated_rates.tsv")
    args = ap.parse_args()

    with args.kinetics.open(encoding="utf-8") as f:
        d = {r["enzyme"]: r for r in csv.DictReader(f, delimiter="\t")}

    with args.out.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([
            "substrate_uM",
            "Ig_apparent_rate_per_min_per_mol_total_P450",
            "Ge_apparent_rate_per_min_per_mol_total_P450",
            "Ig_over_Ge",
        ])
        for s in (0.3, 1, 2.5, 5, 10, 20, 40, 80):
            a, b = (rate(d[n], s) for n in ("IgCYP736D1", "GeCYP93C2"))
            w.writerow([s, f"{a:.6f}", f"{b:.6f}", f"{a / b:.6f}"])


if __name__ == "__main__":
    main()
