# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""ORTH-3WAY: Submit & parse uncapped ColabFold MMseqs2 (mode=env: UniRef + BFD/MGnify30/MetaEuk30/SMAG30) for BcIFS, TaCYP71F53, and GeCYP93C2."""

import argparse
import csv
import json
import tarfile
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

COLABFOLD_HOST = "https://api.colabfold.com"
THRESHOLDS = [90.0, 70.0, 60.0, 55.0, 50.0, 40.0, 30.0, 0.0]
FASTA_COLS = ["target", "bit_score", "identity", "e_value", "q_start", "q_end", "q_len", "t_start", "t_end", "t_len"]


def load_anchors(base: Path) -> dict[str, str]:
    def read_fa(p: Path):
        cur, d = None, {}
        for ln in p.read_text(encoding="utf-8").splitlines():
            if ln.startswith(">"):
                cur = ln[1:].strip()
                d[cur] = []
            elif cur:
                d[cur].append(ln.strip())
        return {k: "".join(v).upper().rstrip("*") for k, v in d.items()}

    min_fa = read_fa(base / "MIN-R01" / "min_r01_curated_seeds.fasta")
    r01_fa = read_fa(base / "CYP71F" / "results" / "cyp71f_r01_verified.fasta")
    return {
        "BcIFS_WYV92565": next(v for k, v in min_fa.items() if "WYV92565" in k),
        "TaCYP71F53_ON108661": next(v for k, v in r01_fa.items() if "TaCYP71F53" in k),
        "GeCYP93C2_Q9SXS3": next(v for k, v in min_fa.items() if "Q9SXS3" in k),
    }


def parse_a3m_text(text: str, q_len: int, db_tag: str):
    hits = []
    skipped = 0
    for ln in text.replace("\x00", "").splitlines():
        if not ln.startswith(">"):
            continue
        raw = ln.strip()
        parts = raw.split("\t") if "\t" in raw else raw.split()
        if len(parts) < 10:
            continue
        try:
            h = dict(zip(FASTA_COLS, parts))
            qs, qe = int(h["q_start"]), int(h["q_end"])
            ts, te = int(h["t_start"]), int(h["t_end"])
            cov = min(100.0 * (qe - qs + 1) / q_len, 100.0) if (q_len > 0 and qe >= qs) else 0.0
            hits.append({
                "db": db_tag,
                "target_id": h["target"][1:],
                "bit_score": round(float(h["bit_score"]), 1),
                "pct_identity": round(float(h["identity"]) * 100.0, 2),
                "evalue": float(h["e_value"]),
                "query_cov_pct": round(cov, 2),
                "target_span": (te - ts + 1) if te >= ts else 0,
            })
        except (ValueError, KeyError):
            skipped += 1
    if skipped:
        print(f"[colabfold_env] warning: skipped {skipped} malformed A3M header(s) in {db_tag}")
    return hits


def run_colabfold_env(name: str, seq: str, cache_dir: Path):
    tar_path = cache_dir / f"{name}_colabfold_env.tar.gz"
    if not (tar_path.is_file() and tar_path.stat().st_size > 100):
        cache_dir.mkdir(parents=True, exist_ok=True)
        data = urllib.parse.urlencode({"q": f">{name}\n{seq}\n", "mode": "env"}).encode("ascii")
        req = urllib.request.Request(f"{COLABFOLD_HOST}/ticket/msa", data=data, headers={"User-Agent": "CYP736D-Landscape/1.0"})
        with urllib.request.urlopen(req, timeout=60) as r:
            ticket = json.loads(r.read().decode("utf-8"))
        tid = ticket.get("id")
        if not tid:
            raise RuntimeError(f"ColabFold mode=env submission failed for {name}: {ticket}")
        t0 = time.time()
        while time.time() - t0 < 900:
            sreq = urllib.request.Request(f"{COLABFOLD_HOST}/ticket/{tid}", headers={"User-Agent": "CYP736D-Landscape/1.0"})
            with urllib.request.urlopen(sreq, timeout=30) as r:
                st = json.loads(r.read().decode("utf-8")).get("status", "UNKNOWN")
            if st == "COMPLETE":
                break
            if st in ("ERROR", "MAINTENANCE"):
                raise RuntimeError(f"ColabFold-ENV job {tid} failed: {st}")
            time.sleep(8)
        else:
            raise TimeoutError(f"ColabFold-ENV {name} timed out")
        dreq = urllib.request.Request(f"{COLABFOLD_HOST}/result/download/{tid}", headers={"User-Agent": "CYP736D-Landscape/1.0"})
        with urllib.request.urlopen(dreq, timeout=180) as r:
            tar_path.write_bytes(r.read())

    uniref_hits, env_hits, members = [], [], []
    with tarfile.open(tar_path, "r:gz") as tf:
        for m in tf.getmembers():
            members.append(m.name)
            extracted = tf.extractfile(m)
            if extracted is None:
                continue
            if m.name.endswith("uniref.a3m"):
                uniref_hits.extend(parse_a3m_text(extracted.read().decode("utf-8", errors="replace"), len(seq), "uniref"))
            elif m.name.endswith(".a3m") and "uniref" not in m.name:
                env_hits.extend(parse_a3m_text(extracted.read().decode("utf-8", errors="replace"), len(seq), m.name.replace(".a3m", "")))
    return uniref_hits, env_hits, members


def main():
    default_base = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser(description="Run full-A3M ColabFold MMseqs2 (mode=env) 3-way discovery curves.")
    ap.add_argument("--base-dir", type=Path, default=default_base)
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--cache-dir", type=Path, default=None)
    args = ap.parse_args()
    out_dir = args.out_dir or (args.base_dir / "ORTH-3WAY" / "results")
    cache_dir = args.cache_dir or (args.base_dir / "results" / "orth-3way" / "colabfold_env_cache")
    out_dir.mkdir(parents=True, exist_ok=True)
    anchors = load_anchors(args.base_dir)
    run_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")

    curve_rows = []
    summary = {
        "analysis_date_utc": run_date,
        "db_build_date": "unexposed_by_colabfold_api",
        "method": "ColabFold_MMseqs2_mode_env_full_A3M",
        "databases": ["uniref.a3m", "bfd.mgnify30.metaeuk30.smag30.a3m"],
        "evalue_cutoff": 1e-5,
        "note": "Combined rows sum uniref.a3m + bfd/env rows without cross-archive deduplication; BFD includes UniProt accessions.",
        "queries": {},
    }

    for qname, seq in anchors.items():
        uh, eh, members = run_colabfold_env(qname, seq, cache_dir)
        combined = uh + eh
        for db_label, hlist in [
            ("ColabFold_UniRef_uncapped", uh),
            ("ColabFold_Env_BFD_MGnify30_MetaEuk30_SMAG30_uncapped", eh),
            ("ColabFold_EnvPlusUniRef_Combined_uncapped", combined),
        ]:
            hits = [h for h in hlist if h["evalue"] <= 1e-5]
            for thr in THRESHOLDS:
                sub = [h for h in hits if (h["pct_identity"] > thr if thr > 0 else True)]
                sub50 = [h for h in sub if h["query_cov_pct"] >= 50.0]
                sub80 = [h for h in sub if h["query_cov_pct"] >= 80.0]
                curve_rows.append({
                    "query": qname,
                    "database": db_label,
                    "db_build_date": "unexposed_by_colabfold_api",
                    "analysis_date_utc": run_date,
                    "evalue_cutoff": "1e-5",
                    "comparator": f"gt_{int(thr)}pct" if thr > 0 else "no_id_filter",
                    "hits_all_cov": len(sub),
                    "hits_qcov_ge50": len(sub50),
                    "hits_qcov_ge80": len(sub80),
                    "max_identity_in_bin": f"{max((h['pct_identity'] for h in sub), default=0.0):.2f}",
                    "top3_targets_qcov80": "; ".join(
                        f"{h['target_id']}({h['pct_identity']:.2f}%)"
                        for h in sorted(sub80, key=lambda x: -x["pct_identity"])[:3]
                    ),
                })

        uni_e = [h for h in uh if h["evalue"] <= 1e-5]
        env_e = [h for h in eh if h["evalue"] <= 1e-5]
        comb_e = [h for h in combined if h["evalue"] <= 1e-5]
        summary["queries"][qname] = {
            "length": len(seq),
            "archive_members": members,
            "uniref_total_e1e5": len(uni_e),
            "env_total_e1e5": len(env_e),
            "combined_total_e1e5": len(comb_e),
            "gt60_uniref_qcov80": sum(1 for h in uni_e if h["pct_identity"] > 60.0 and h["query_cov_pct"] >= 80.0),
            "gt60_env_qcov80": sum(1 for h in env_e if h["pct_identity"] > 60.0 and h["query_cov_pct"] >= 80.0),
            "gt50_uniref_qcov80": sum(1 for h in uni_e if h["pct_identity"] > 50.0 and h["query_cov_pct"] >= 80.0),
            "gt50_env_qcov80": sum(1 for h in env_e if h["pct_identity"] > 50.0 and h["query_cov_pct"] >= 80.0),
            "max_id_uniref_qcov50": round(max((h["pct_identity"] for h in uni_e if h["query_cov_pct"] >= 50.0), default=0.0), 2),
            "max_id_env_qcov50": round(max((h["pct_identity"] for h in env_e if h["query_cov_pct"] >= 50.0), default=0.0), 2),
            "top10_uniref_by_id": sorted([h for h in uni_e if h["query_cov_pct"] >= 50.0], key=lambda x: -x["pct_identity"])[:10],
            "top10_env_by_id": sorted([h for h in env_e if h["query_cov_pct"] >= 50.0], key=lambda x: -x["pct_identity"])[:10],
        }

    with (out_dir / "three_way_colabfold_env_curves.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(curve_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(curve_rows)
    (out_dir / "three_way_colabfold_env_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    print(f"[colabfold_env] Wrote curves ({len(curve_rows)} rows) and summary to {out_dir}")


if __name__ == "__main__":
    main()
