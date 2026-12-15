"""Replay the atlas-based ACBC-R01, R06 and R07 structural comparisons."""
import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
ATLAS = HERE.parent / "STR-R02" / "str_r02_heme_atlas.csv"
METRICS = (
    "heme_tilt_vs_5ylw_deg", "fe_shift_vs_5ylw_A", "fe_sg_A",
    "heme_loop_angle_deg", "heme_lhelix_angle_deg",
)


def group(rows, key):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row[key]].append(row)
    return grouped


def atlas(path=ATLAS):
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    keys = {(row["pdb_id"], row["chain"]) for row in rows}
    if len(keys) != len(rows):
        raise ValueError("PDB and heme-chain keys must be unique")
    return rows


def flag(row, key):
    return row[key] == "True"


def values(rows, metric):
    return [float(row[metric]) for row in rows if row[metric] != ""]


def ranges(rows):
    result = {}
    for metric in METRICS:
        data = values(rows, metric)
        if data:
            result[metric] = {"n": len(data), "min": min(data), "max": max(data)}
    return result


def representatives(rows):
    # Use the atlas convention: minimum resolution in Å, then source order.
    return [
        min(members, key=lambda row: float(row["res_A"]))
        for accession, members in group(rows, "cyp_uniprot").items() if accession
    ]


def comparisons(rows):
    background = [row for row in rows if row["pdb_id"] != "8E83"]
    resolution = lambda row: float(row["res_A"]) <= 2.0
    eukaryote = lambda row: row["kingdom"] == "Eukaryote"
    water = lambda row: row["distal_class"] == "Water (HOH)"
    subsets = {
        "all": background,
        "resolution_le_2A": list(filter(resolution, background)),
        "distal_water": list(filter(water, background)),
        "atlas_eukaryote": list(filter(eukaryote, background)),
        "joint_eukaryote_le_2A_water": [
            row for row in background if all(check(row) for check in (resolution, eukaryote, water))
        ],
        "explicit_fe_sg_link": [row for row in background if flag(row, "fe_sg_struct_conn")],
        "proximal_sulfate": [
            row for row in background if flag(row, "so4_near_cys_loop") and not flag(row, "so4_distal")
        ],
    }
    return {
        name: {
            "chains": len(subset),
            "pdb_entries": len(group(subset, "pdb_id")),
            "uniprot_enzymes": len(representatives(subset)),
            "chain_ranges": ranges(subset),
            "enzyme_representative_ranges": ranges(representatives(subset)),
        }
        for name, subset in subsets.items()
    }


def variation(rows):
    within_entry = []
    between_entries = []
    for accession, members in group(rows, "cyp_uniprot").items():
        if not accession:
            continue
        entries = group(members, "pdb_id")
        for pdb_id, chains in entries.items():
            for metric in METRICS:
                numbers = values(chains, metric)
                if len(numbers) > 1:
                    within_entry.append((accession, pdb_id, metric, len(numbers), max(numbers) - min(numbers)))
        for metric in METRICS:
            medians = [median(numbers) for chains in entries.values() if (numbers := values(chains, metric))]
            if len(medians) > 1:
                between_entries.append((accession, metric, len(medians), max(medians) - min(medians)))
    return within_entry, between_entries


def sulfate_pairs(rows):
    """Contrast per-entry medians within the same enzyme and sulfate state."""
    result = []
    eligible = [row for row in rows if row["pdb_id"] != "8E83" and not flag(row, "so4_distal")]
    for accession, members in group(eligible, "cyp_uniprot").items():
        if not accession:
            continue
        negative = [row for row in members if not flag(row, "so4_near_cys_loop")]
        proximal = [row for row in members if flag(row, "so4_near_cys_loop")]
        for cohort, positive in (
            ("proximal", proximal),
            ("atlas_anchor_proxy", [row for row in proximal if flag(row, "so4_hbonds_prop_anchor")]),
        ):
            for metric in METRICS[:3]:
                counts = []
                estimates = []
                for state in (negative, positive):
                    entries = group(state, "pdb_id")
                    numbers = [values(chains, metric) for chains in entries.values()]
                    numbers = [data for data in numbers if data]
                    if numbers:
                        counts.append(len(numbers))
                        estimates.append(median(median(data) for data in numbers))
                if len(counts) == 2:
                    result.append((accession, cohort, metric, *counts, estimates[1] - estimates[0]))
    return result


def table(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow(f"{cell:.6g}" if isinstance(cell, float) else cell for cell in row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    rows = atlas()
    targets = [row for row in rows if row["pdb_id"] == "8E83"]
    summary = {
        "evidence_tier": "E1",
        "atlas_sha256_lf": hashlib.sha256(ATLAS.read_text(encoding="utf-8").encode("utf-8")).hexdigest(),
        "8E83": {row["chain"]: {metric: float(row[metric]) for metric in METRICS} for row in targets},
        "strata": comparisons(rows),
    }
    (args.out_dir / "atlas_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n",
    )
    within, between = variation(rows)
    table(args.out_dir / "within_entry.tsv", ("uniprot", "pdb", "metric", "n_chains", "range"), within)
    table(args.out_dir / "between_entries.tsv", ("uniprot", "metric", "n_entries", "entry_median_range"), between)
    table(
        args.out_dir / "sulfate_pairs.tsv",
        ("uniprot", "cohort", "metric", "negative_entries", "positive_entries", "positive_minus_negative"),
        sulfate_pairs(rows),
    )


if __name__ == "__main__":
    main()
