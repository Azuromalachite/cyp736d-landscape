# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""ORTH-R01 / ORTH-R02: Compute threshold-sensitivity discovery curves (90/70/60/55/50/40/30%/none) from exported ColabFold UniRef100 MMseqs2 JSONs for BcIFS and TaCYP71F53."""

import argparse
import csv
import json
from datetime import datetime, timezone
from pathlib import Path

THRESHOLDS = [90.0, 70.0, 60.0, 55.0, 50.0, 40.0, 30.0, 0.0]


def load_mmseqs2_hits(json_path: Path):
    data = json.loads(json_path.read_text(encoding="utf-8"))
    hits = data if isinstance(data, list) else (data.get("hits") or data.get("results") or [])
    if not hits:
        return []
    # Detect fraction (0..1) vs percentage (0..100) scale at the file level to avoid mis-scaling <=1% values
    raw_ids = [float(h.get("seq_identity", h.get("identity", h.get("pident", 0.0)))) for h in hits]
    raw_covs = [float(h.get("q_cov", h.get("qcov", h.get("query_coverage", 0.0)))) for h in hits]
    id_mult = 100.0 if max(raw_ids) <= 1.0 else 1.0
    cov_mult = 100.0 if max(raw_covs) <= 1.0 else 1.0

    norm = []
    for h, raw_id, raw_cov in zip(hits, raw_ids, raw_covs):
        ev = float(h.get("evalue", h.get("e_value", 1.0)))
        norm.append({
            "target_id": h.get("target_id", h.get("target", h.get("id", ""))),
            "evalue": ev,
            "pct_identity": round(raw_id * id_mult, 2),
            "query_cov_pct": round(raw_cov * cov_mult, 2),
            "aln_len": int(h.get("aln_len", h.get("alignment_length", 0))),
        })
    return norm


def main():
    default_base = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser(description="Compute ORTH-R01/R02 threshold discovery curves from UniRef100 MMseqs2 results.")
    ap.add_argument("--base-dir", type=Path, default=default_base)
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--bcifs-json", type=Path, default=None)
    ap.add_argument("--ta-json", type=Path, default=None)
    args = ap.parse_args()
    base = args.base_dir
    out_dir = args.out_dir or (base / "CYP71F" / "results")
    out_dir.mkdir(parents=True, exist_ok=True)

    bcifs_json = args.bcifs_json or (base / "MIN-R02" / "bcifs_mmseqs2.json")
    ta_json = args.ta_json or (out_dir / "ta_cyp71f53_mmseqs2.json")
    if not ta_json.is_file() and (base / "CYP71F" / "raw_cache" / "ta_cyp71f53_mmseqs2.json").is_file():
        ta_json = base / "CYP71F" / "raw_cache" / "ta_cyp71f53_mmseqs2.json"

    inputs = [
        ("BcIFS_WYV92565", bcifs_json, "MMseqs2_ColabFold_UniRef100_top300_by_evalue", 6947),
        ("TaCYP71F53_ON108661", ta_json, "MMseqs2_ColabFold_UniRef100_top300_by_evalue", None),
    ]
    run_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")
    curve_rows = []
    summary = {
        "analysis_date_utc": run_date,
        "db_build_date": "unexposed_by_colabfold_api",
        "evalue_cutoff": 1e-5,
        "caveat": (
            "Exported JSONs contain the top-300 MMseqs2 hits ranked by E-value (e.g. BcIFS had 6,947 total UniRef100 "
            "hits in MIN-R02). Counts at lower identity thresholds are lower bounds due to E-value rank truncation; "
            "per-taxon organism counts are reported in cyp71f_r05_taxon_completeness.tsv."
        ),
        "queries": {},
    }

    for qname, jpath, db_label, raw_total in inputs:
        if not jpath.is_file():
            raise FileNotFoundError(f"Missing MMseqs2 JSON: {jpath}")
        all_exported = load_mmseqs2_hits(jpath)
        hits = [h for h in all_exported if h["evalue"] <= 1e-5]
        exported_cap = len(all_exported)
        capped = exported_cap >= 300
        for thr in THRESHOLDS:
            sub = [h for h in hits if (h["pct_identity"] > thr if thr > 0 else True)]
            sub_cov50 = [h for h in sub if h["query_cov_pct"] >= 50.0]
            sub_cov80 = [h for h in sub if h["query_cov_pct"] >= 80.0]
            curve_rows.append({
                "query": qname,
                "database": db_label,
                "db_build_date": "unexposed_by_colabfold_api",
                "analysis_date_utc": run_date,
                "evalue_cutoff": "1e-5",
                "exported_hit_cap": exported_cap,
                "hitlist_saturated": int(capped),
                "comparator": f"gt_{int(thr)}pct" if thr > 0 else "no_id_filter",
                "hits_all_cov": len(sub),
                "hits_qcov_ge50": len(sub_cov50),
                "hits_qcov_ge80": len(sub_cov80),
                "max_identity_in_bin": max((h["pct_identity"] for h in sub), default=0.0),
                "top3_targets_qcov80": "; ".join(h["target_id"] for h in sorted(sub_cov80, key=lambda x: -x["pct_identity"])[:3]),
            })
        top5 = sorted(hits, key=lambda x: -x["pct_identity"])[:5]
        summary["queries"][qname] = {
            "database": db_label,
            "exported_hit_cap": exported_cap,
            "hitlist_saturated": capped,
            "raw_uniref100_total_if_known": raw_total,
            "total_exported_hits_e_le_1e5": len(hits),
            "max_pct_identity": max((h["pct_identity"] for h in hits), default=0.0),
            "hits_gt_60pct_all_cov": sum(1 for h in hits if h["pct_identity"] > 60.0),
            "hits_gt_60pct_qcov80": sum(1 for h in hits if h["pct_identity"] > 60.0 and h["query_cov_pct"] >= 80.0),
            "hits_gt_50pct_qcov80": sum(1 for h in hits if h["pct_identity"] > 50.0 and h["query_cov_pct"] >= 80.0),
            "top5_by_identity": top5,
        }
        print(
            f"[ORTH-R01/02 {qname}] exported(E<=1e-5)={len(hits)} (cap={exported_cap}, sat={capped}) | "
            f">60%={summary['queries'][qname]['hits_gt_60pct_all_cov']} "
            f"(qcov>=80: {summary['queries'][qname]['hits_gt_60pct_qcov80']}) | "
            f">50%(qcov>=80)={summary['queries'][qname]['hits_gt_50pct_qcov80']} | "
            f"max_id={summary['queries'][qname]['max_pct_identity']}%"
        )

    with (out_dir / "orth_r01_r02_uniref100_curves.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(curve_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(curve_rows)
    (out_dir / "orth_r01_r02_uniref100_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n"
    )


if __name__ == "__main__":
    main()
