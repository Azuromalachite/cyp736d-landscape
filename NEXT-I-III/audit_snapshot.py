"""Regenerate CYP736 snapshot motif and grouped QC counts; no network or external dependencies."""

import csv
import json
import re
from collections import defaultdict
from pathlib import Path

SUBFAMILY_RE = re.compile(r"(?:CYP\s*|P450\s+)736\s*([A-Z])(?:\s*\d+|\b)", re.I)
MOTIF_RE = re.compile(r"(?=([A-Z]F..G.R.C.G))")

# Conifer species known to appear in the 250-record UniProt CYP736 snapshot
CONIFER_PARTITIONS = {
    "Picea glauca": "conifer_Picea_glauca",
    "Taxus chinensis": "conifer_Taxus_chinensis",
}


def classify_qc(length: int, motif_count: int) -> str:
    if motif_count == 1:
        if 450 <= length <= 600:
            return "single_motif_full_length"
        if length < 450:
            return "single_motif_fragment_lt450aa"
        return "single_motif_long_gt600aa"
    if motif_count == 0:
        if length < 450:
            return "no_motif_fragment_lt450aa"
        return "no_motif_full_length_regex_miss"
    return "tandem_fusion_candidate"


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    out = Path(__file__).resolve().parent
    snapshot_path = root / "MIN-R01" / "uniprot_cyp736_250.json"
    records = json.loads(snapshot_path.read_text(encoding="utf-8"))["results"]

    groups = defaultdict(list)

    with (out / "cyp736_snapshot_motifs.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([
            "accession",
            "organism",
            "taxon_partition",
            "named_subfamily",
            "length",
            "motif_count",
            "qc_class",
            "motifs_with_1based_start",
        ])
        for r in records:
            genes_text = " ".join(g for g in (r.get("genes") or []) if g)
            name_text = r.get("name") or ""
            m = SUBFAMILY_RE.search(f"{genes_text} {name_text}")
            fam = m.group(1).upper() if m else "unassigned"
            org = r.get("organism") or "unknown"
            taxon_part = CONIFER_PARTITIONS.get(org, "angiosperm_other")
            seq = r.get("sequence") or ""
            hits = [(hit.start() + 1, hit.group(1)) for hit in MOTIF_RE.finditer(seq)]
            qc = classify_qc(len(seq), len(hits))
            w.writerow([
                r["accession"],
                org,
                taxon_part,
                fam,
                len(seq),
                len(hits),
                qc,
                ";".join(f"{pos}:{motif}" for pos, motif in hits),
            ])
            groups[(fam, taxon_part)].append((seq, hits, qc))

    with (out / "cyp736_snapshot_summary.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([
            "subfamily",
            "taxon_partition",
            "records",
            "exact_unique_sequences",
            "single_motif",
            "no_motif_fragment_lt450aa",
            "no_motif_full_length_regex_miss",
            "tandem_fusion_candidate",
            "raw_single_P",
            "raw_single_S",
            "raw_single_L",
            "raw_single_A",
            "raw_single_other",
            "dedup_full_450_600_single",
            "dedup_full_P",
            "dedup_full_S",
            "dedup_full_L",
            "dedup_full_A",
            "dedup_full_other",
        ])
        for key, rs in sorted(groups.items()):
            raw_a = [hits[0][1][0] for _, hits, _ in rs if len(hits) == 1]
            raw_counts = [raw_a.count(x) for x in "PSLA"]
            # Deduplicate exact sequences within full-length 450-600 aa single-motif set
            dedup_full = {}
            for seq, hits, qc in rs:
                if qc == "single_motif_full_length" and seq not in dedup_full:
                    dedup_full[seq] = hits[0][1][0]
            df_vals = list(dedup_full.values())
            df_counts = [df_vals.count(x) for x in "PSLA"]

            w.writerow([
                *key,
                len(rs),
                len({s for s, _, _ in rs}),
                len(raw_a),
                sum(1 for _, _, qc in rs if qc == "no_motif_fragment_lt450aa"),
                sum(1 for _, _, qc in rs if qc == "no_motif_full_length_regex_miss"),
                sum(1 for _, _, qc in rs if qc == "tandem_fusion_candidate"),
                *raw_counts,
                len(raw_a) - sum(raw_counts),
                len(df_vals),
                *df_counts,
                len(df_vals) - sum(df_counts),
            ])


if __name__ == "__main__":
    main()
