# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""ORTH-3WAY: Run sequential live NCBI QBLAST blastp against clustered_nr (nr_cluster_seq, E<=1e-5, zero identity filter) for BcIFS, TaCYP71F53, and GeCYP93C2."""

import argparse
import csv
import json
import os
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree as ET

QBLAST = "https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi"
THRESHOLDS = [90.0, 70.0, 60.0, 55.0, 50.0, 40.0, 30.0, 0.0]
HIT_FIELDS = [
    "accession", "hit_id", "organism", "hit_len", "evalue",
    "bit_score", "pct_identity", "align_len", "query_cov_pct", "title",
]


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


def submit_qblast(seq: str, email: str, db: str = "nr_cluster_seq", hitlist_size: int = 500):
    data = urllib.parse.urlencode({
        "CMD": "Put",
        "PROGRAM": "blastp",
        "DATABASE": db,
        "QUERY": seq,
        "EXPECT": "1e-5",
        "HITLIST_SIZE": str(hitlist_size),
        "FORMAT_TYPE": "XML",
        "TOOL": "cyp736d-landscape",
        "EMAIL": email,
    }).encode("utf-8")
    req = urllib.request.Request(QBLAST, data=data, headers={"User-Agent": "CYP736D-Landscape/1.0"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        txt = resp.read().decode("utf-8", errors="replace")
    m_rid = re.search(r"RID\s*=\s*([A-Z0-9]+)", txt)
    m_rtoe = re.search(r"RTOE\s*=\s*(\d+)", txt)
    if not m_rid:
        raise RuntimeError(f"QBLAST Put ({db}) failed: {txt[:500]}")
    return m_rid.group(1), int(m_rtoe.group(1)) if m_rtoe else 30


def cancel_rid(rid: str):
    try:
        req = urllib.request.Request(f"{QBLAST}?CMD=Delete&RID={rid}", headers={"User-Agent": "CYP736D-Landscape/1.0"})
        with urllib.request.urlopen(req, timeout=15) as r:
            r.read()
    except Exception:
        pass


def merged_interval_len(intervals: list[tuple[int, int]]) -> int:
    if not intervals:
        return 0
    ordered = sorted((min(a, b), max(a, b)) for a, b in intervals)
    cur_s, cur_e = ordered[0]
    total = 0
    for s, e in ordered[1:]:
        if s <= cur_e + 1:
            cur_e = max(cur_e, e)
        else:
            total += cur_e - cur_s + 1
            cur_s, cur_e = s, e
    return total + (cur_e - cur_s + 1)


def parse_blast_xml(xml_text: str):
    if not xml_text.strip():
        return 0, "nr_cluster_seq", []
    root = ET.fromstring(xml_text)
    qlen = int(root.findtext(".//BlastOutput_query-len", "0"))
    db_name = root.findtext(".//BlastOutput_db", "nr_cluster_seq")
    hits = []
    for hit in root.findall(".//Hit"):
        acc = hit.findtext("Hit_accession", "")
        hit_id = hit.findtext("Hit_id", "")
        hdef = hit.findtext("Hit_def", "")
        hlen = int(hit.findtext("Hit_len", "0"))
        primary_def = hdef.split(">", 1)[0]
        m_org = re.findall(r"\[([^\[\]]+)\]", primary_def)
        org = m_org[-1] if m_org else "unknown"
        hsps = hit.findall(".//Hsp")
        if not hsps:
            continue
        best = hsps[0]
        ev = float(best.findtext("Hsp_evalue", "1.0"))
        bits = float(best.findtext("Hsp_bit-score", "0.0"))
        ident = int(best.findtext("Hsp_identity", "0"))
        alen = int(best.findtext("Hsp_align-len", "0"))
        q_intervals = [
            (int(hsp.findtext("Hsp_query-from", "1")), int(hsp.findtext("Hsp_query-to", "1")))
            for hsp in hsps
        ]
        covered = merged_interval_len(q_intervals)
        hits.append({
            "accession": acc,
            "hit_id": hit_id,
            "organism": org,
            "hit_len": hlen,
            "evalue": ev,
            "bit_score": round(bits, 1),
            "pct_identity": round(100.0 * ident / alen, 2) if alen > 0 else 0.0,
            "align_len": alen,
            "query_cov_pct": round(100.0 * covered / qlen, 2) if qlen else 0.0,
            "title": primary_def.replace("\t", " ")[:120],
        })
    return qlen, db_name, hits


def main():
    default_base = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser(description="Run live NCBI clustered_nr discovery curves for BcIFS, TaCYP71F53, and GeCYP93C2.")
    ap.add_argument("--base-dir", type=Path, default=default_base)
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--cache-dir", type=Path, default=None)
    ap.add_argument("--hitlist-size", type=int, default=500)
    ap.add_argument("--email", type=str, default=os.environ.get("NCBI_EMAIL", ""), help="Contact email required by NCBI QBLAST policy when submitting uncached jobs")
    args = ap.parse_args()
    out_dir = args.out_dir or (args.base_dir / "ORTH-3WAY" / "results")
    cache_dir = args.cache_dir or (args.base_dir / "results" / "orth-3way" / "clustered_nr_xml")
    anchors = load_anchors(args.base_dir)
    run_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")

    rids = {}
    for qname, seq in anchors.items():
        xml_p = cache_dir / f"clustered_nr_{qname}_cap{args.hitlist_size}.xml"
        legacy_p = cache_dir / f"clustered_nr_{qname}.xml"
        meta_p = xml_p.with_suffix(".meta.json")
        if xml_p.is_file() and xml_p.stat().st_size > 20:
            rid = json.loads(meta_p.read_text(encoding="utf-8")).get("rid", "CACHED") if meta_p.is_file() else "CACHED"
            rids[qname] = (rid, xml_p)
            continue
        if args.hitlist_size == 500 and legacy_p.is_file() and legacy_p.stat().st_size > 20:
            rids[qname] = ("CACHED", legacy_p)
            continue
        if not args.email:
            raise SystemExit("Pass --email <your-email> or set NCBI_EMAIL before submitting uncached NCBI QBLAST jobs.")
        cache_dir.mkdir(parents=True, exist_ok=True)
        for attempt in range(1, 3):
            rid, rtoe = submit_qblast(seq, email=args.email, db="nr_cluster_seq", hitlist_size=args.hitlist_size)
            time.sleep(min(max(rtoe, 10), 60))
            t0 = time.time()
            got_it = False
            while time.time() - t0 < 240:
                surl = f"{QBLAST}?CMD=Get&FORMAT_OBJECT=SearchInfo&RID={rid}"
                req = urllib.request.Request(surl, headers={"User-Agent": "CYP736D-Landscape/1.0"})
                with urllib.request.urlopen(req, timeout=30) as resp:
                    info = resp.read().decode("utf-8", errors="replace")
                if "Status=READY" in info:
                    if "ThereAreHits=yes" in info:
                        xurl = f"{QBLAST}?CMD=Get&FORMAT_TYPE=XML&RID={rid}"
                        xreq = urllib.request.Request(xurl, headers={"User-Agent": "CYP736D-Landscape/1.0"})
                        with urllib.request.urlopen(xreq, timeout=120) as xresp:
                            xml_p.write_text(xresp.read().decode("utf-8", errors="replace"), encoding="utf-8", newline="\n")
                    else:
                        xml_p.write_text("<BlastOutput><BlastOutput_query-len>0</BlastOutput_query-len><BlastOutput_db>nr_cluster_seq</BlastOutput_db></BlastOutput>\n", encoding="utf-8", newline="\n")
                    meta_p.write_text(json.dumps({"rid": rid, "query_date_utc": run_date, "hitlist_size": args.hitlist_size}, indent=2) + "\n", encoding="utf-8", newline="\n")
                    rids[qname] = (rid, xml_p)
                    got_it = True
                    break
                elif "Status=FAILED" in info or "Status=UNKNOWN" in info:
                    break
                time.sleep(12)
            if got_it:
                time.sleep(8)
                break
            cancel_rid(rid)
            time.sleep(10)
        else:
            raise TimeoutError(f"Timed out waiting for clustered_nr {qname}")
    out_dir.mkdir(parents=True, exist_ok=True)

    curve_rows = []
    summary = {
        "database": "NCBI_clustered_nr (nr_cluster_seq)",
        "query_date_utc": run_date,
        "evalue_cutoff": 1e-5,
        "hitlist_cap": args.hitlist_size,
        "queries": {},
    }
    for qname, (rid, xml_p) in rids.items():
        qlen, db_name, hits = parse_blast_xml(xml_p.read_text(encoding="utf-8"))
        hits = [h for h in hits if h["evalue"] <= 1e-5]
        with (out_dir / f"clustered_nr_hits_{qname}.tsv").open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=HIT_FIELDS, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for h in hits:
                row = dict(h)
                row["pct_identity"] = f"{h['pct_identity']:.2f}"
                row["query_cov_pct"] = f"{h['query_cov_pct']:.2f}"
                w.writerow(row)
        capped = len(hits) >= args.hitlist_size
        for thr in THRESHOLDS:
            sub = [h for h in hits if (h["pct_identity"] > thr if thr > 0 else True)]
            sub50 = [h for h in sub if h["query_cov_pct"] >= 50.0]
            sub80 = [h for h in sub if h["query_cov_pct"] >= 80.0]
            orgs80 = sorted({h["organism"] for h in sub80})
            curve_rows.append({
                "query": qname,
                "database": f"NCBI_{db_name}",
                "query_date_utc": run_date,
                "evalue_cutoff": "1e-5",
                "hitlist_cap": args.hitlist_size,
                "hitlist_capped": int(capped),
                "comparator": f"gt_{int(thr)}pct" if thr > 0 else "no_id_filter",
                "hits_all_cov": len(sub),
                "hits_qcov_ge50": len(sub50),
                "hits_qcov_ge80": len(sub80),
                "unique_orgs_qcov80": len(orgs80),
                "max_identity_in_bin": f"{max((h['pct_identity'] for h in sub), default=0.0):.2f}",
                "top5_orgs_qcov80": "; ".join(orgs80[:5]),
            })
        top10 = sorted([h for h in hits if h["query_cov_pct"] >= 50.0], key=lambda x: -x["pct_identity"])[:10]
        summary["queries"][qname] = {
            "query_len": qlen,
            "rid": rid,
            "returned_hits": len(hits),
            "hitlist_capped": capped,
            "max_pct_id_qcov50": round(max((h["pct_identity"] for h in hits if h["query_cov_pct"] >= 50.0), default=0.0), 2),
            "gt70_qcov80": sum(1 for h in hits if h["pct_identity"] > 70.0 and h["query_cov_pct"] >= 80.0),
            "gt60_qcov80": sum(1 for h in hits if h["pct_identity"] > 60.0 and h["query_cov_pct"] >= 80.0),
            "gt50_qcov80": sum(1 for h in hits if h["pct_identity"] > 50.0 and h["query_cov_pct"] >= 80.0),
            "orgs_gt60_qcov80": sorted({h["organism"] for h in hits if h["pct_identity"] > 60.0 and h["query_cov_pct"] >= 80.0}),
            "top10_by_id": top10,
        }

    with (out_dir / "three_way_clustered_nr_curves.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(curve_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(curve_rows)
    (out_dir / "three_way_clustered_nr_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    print(f"[clustered_nr] Wrote curves ({len(curve_rows)} rows), summary, and per-query hit TSVs to {out_dir}")


if __name__ == "__main__":
    main()
