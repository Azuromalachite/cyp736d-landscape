# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""ORTH-R01 / ORTH-R02 helper: Submit & retrieve live NCBI QBLAST blastp against nr (E<=1e-5, zero identity filter) for BcIFS & TaCYP71F53, then compute threshold discovery curves.

Note: Live NCBI QBLAST jobs queued >7h (RTOE=27,289s) on 2026-12-09 and were cancelled cleanly; use this script on WS2 or offline local nr BLASTp for uncapped runs.
"""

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


def submit_blastp(seq: str, email: str, hitlist_size: int = 500, evalue: str = "1e-5"):
    data = urllib.parse.urlencode({
        "CMD": "Put",
        "PROGRAM": "blastp",
        "DATABASE": "nr",
        "QUERY": seq,
        "EXPECT": evalue,
        "HITLIST_SIZE": str(hitlist_size),
        "FORMAT_TYPE": "XML",
        "TOOL": "cyp736d-landscape",
        "EMAIL": email,
    }).encode("utf-8")
    req = urllib.request.Request(QBLAST, data=data, headers={"User-Agent": "CYP736D-Landscape/1.0"})
    with urllib.request.urlopen(req, timeout=40) as resp:
        txt = resp.read().decode("utf-8", errors="replace")
    m_rid = re.search(r"RID\s*=\s*([A-Z0-9]+)", txt)
    m_rtoe = re.search(r"RTOE\s*=\s*(\d+)", txt)
    if not m_rid:
        raise RuntimeError(f"QBLAST Put failed: {txt[:400]}")
    return m_rid.group(1), int(m_rtoe.group(1)) if m_rtoe else 20


def poll_and_fetch_xml(rid: str, rtoe: int, max_wait_s: int = 420) -> str:
    time.sleep(max(10, min(rtoe, 25)))
    t0 = time.time()
    while time.time() - t0 < max_wait_s:
        url = f"{QBLAST}?CMD=Get&FORMAT_OBJECT=SearchInfo&RID={rid}"
        req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            info = resp.read().decode("utf-8", errors="replace")
        if "Status=READY" in info:
            if "ThereAreHits=yes" not in info:
                return ""
            xurl = f"{QBLAST}?CMD=Get&FORMAT_TYPE=XML&RID={rid}"
            xreq = urllib.request.Request(xurl, headers={"User-Agent": "CYP736D-Landscape/1.0"})
            with urllib.request.urlopen(xreq, timeout=90) as xresp:
                return xresp.read().decode("utf-8", errors="replace")
        if "Status=FAILED" in info or "Status=UNKNOWN" in info:
            raise RuntimeError(f"QBLAST RID {rid} failed: {info[:300]}")
        time.sleep(15)
    raise TimeoutError(f"QBLAST RID {rid} timed out after {max_wait_s}s")


def parse_blast_xml(xml_text: str):
    if not xml_text.strip():
        return 0, "nr", []
    root = ET.fromstring(xml_text)
    qlen = int(root.findtext(".//BlastOutput_query-len", "0"))
    db_name = root.findtext(".//BlastOutput_db", "nr")
    hits = []
    for hit in root.findall(".//Hit"):
        acc = hit.findtext("Hit_accession", "")
        hit_id = hit.findtext("Hit_id", "")
        hdef = hit.findtext("Hit_def", "")
        hlen = int(hit.findtext("Hit_len", "0"))
        m_org = re.findall(r"\[([^\[\]]+)\]", hdef)
        org = m_org[-1] if m_org else "unknown"
        hsps = hit.findall(".//Hsp")
        if not hsps:
            continue
        best = hsps[0]
        evalue = float(best.findtext("Hsp_evalue", "1.0"))
        bits = float(best.findtext("Hsp_bit-score", "0.0"))
        ident = int(best.findtext("Hsp_identity", "0"))
        alen = int(best.findtext("Hsp_align-len", "1"))
        qfrom = int(best.findtext("Hsp_query-from", "1"))
        qto = int(best.findtext("Hsp_query-to", "1"))
        pct_id = round(100.0 * ident / alen, 2)
        qcov = round(100.0 * (qto - qfrom + 1) / qlen, 2) if qlen else 0.0
        hits.append({
            "accession": acc,
            "hit_id": hit_id,
            "organism": org,
            "hit_len": hlen,
            "evalue": evalue,
            "bit_score": round(bits, 1),
            "pct_identity": pct_id,
            "align_len": alen,
            "query_cov_pct": qcov,
            "title": hdef[:120],
        })
    return qlen, db_name, hits


def main():
    default_base = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser(description="Run live NCBI BLASTp nr discovery curves for BcIFS and TaCYP71F53.")
    ap.add_argument("--base-dir", type=Path, default=default_base)
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--hitlist-size", type=int, default=500)
    ap.add_argument("--email", type=str, default=os.environ.get("NCBI_EMAIL", ""), help="Contact email required by NCBI QBLAST policy (or set NCBI_EMAIL)")
    args = ap.parse_args()
    base = args.base_dir
    out_dir = args.out_dir or (base / "CYP71F" / "results")
    raw_dir = base / "CYP71F" / "raw_cache"
    out_dir.mkdir(parents=True, exist_ok=True)
    raw_dir.mkdir(parents=True, exist_ok=True)

    def read_fa(p: Path, key: str):
        cur, d = None, {}
        for ln in p.read_text(encoding="utf-8").splitlines():
            if ln.startswith(">"):
                cur = ln[1:]
                d[cur] = []
            elif cur:
                d[cur].append(ln.strip())
        for k, v in d.items():
            if key in k:
                return "".join(v)
        raise KeyError(key)

    queries = {
        "BcIFS_WYV92565": read_fa(base / "MIN-R01" / "min_r01_curated_seeds.fasta", "WYV92565"),
        "TaCYP71F53_ON108661": read_fa(out_dir / "cyp71f_r01_verified.fasta", "TaCYP71F53"),
    }

    run_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")
    curve_rows = []
    meta_summary = {
        "database": "NCBI_nr",
        "query_date_utc": run_date,
        "evalue_cutoff": 1e-5,
        "hitlist_cap": args.hitlist_size,
        "queries": {},
    }

    rids = {}
    for qname, qseq in queries.items():
        xml_p = raw_dir / f"blastp_nr_{qname}.xml"
        if xml_p.is_file():
            print(f"[CACHED] {qname}: {xml_p.name}")
            rids[qname] = ("CACHED", 0, xml_p)
        else:
            if not args.email:
                raise SystemExit("Pass --email <your-email> or set NCBI_EMAIL before submitting live NCBI QBLAST jobs.")
            rid, rtoe = submit_blastp(qseq, email=args.email, hitlist_size=args.hitlist_size)
            print(f"[SUBMITTED] {qname}: RID={rid} (RTOE={rtoe}s)", flush=True)
            rids[qname] = (rid, rtoe, xml_p)

    for qname, (rid, rtoe, xml_p) in rids.items():
        if rid != "CACHED":
            xml_text = poll_and_fetch_xml(rid, rtoe)
            xml_p.write_text(xml_text, encoding="utf-8", newline="\n")
        else:
            xml_text = xml_p.read_text(encoding="utf-8")
        qlen, db_name, hits = parse_blast_xml(xml_text)
        hits = [h for h in hits if h["evalue"] <= 1e-5]
        with (out_dir / f"orth_nr_hits_{qname}.tsv").open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=HIT_FIELDS, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(hits)

        capped_flag = len(hits) >= args.hitlist_size
        min_id_in_cap = min(h["pct_identity"] for h in hits) if hits else 0.0
        for thr in THRESHOLDS:
            sub = [h for h in hits if (h["pct_identity"] > thr if thr > 0 else True)]
            sub_cov80 = [h for h in sub if h["query_cov_pct"] >= 80.0]
            sub_full = [h for h in sub_cov80 if 450 <= h["hit_len"] <= 600]
            orgs = sorted({h["organism"] for h in sub})
            orgs_cov80 = sorted({h["organism"] for h in sub_cov80})
            curve_rows.append({
                "query": qname,
                "database": f"NCBI_{db_name}",
                "query_date_utc": run_date,
                "evalue_cutoff": "1e-5",
                "comparator": f"gt_{int(thr)}pct" if thr > 0 else "no_id_filter",
                "hitlist_cap": args.hitlist_size,
                "hitlist_capped_at_size": int(capped_flag),
                "hits_all_cov": len(sub),
                "unique_organisms_all_cov": len(orgs),
                "hits_qcov_ge80": len(sub_cov80),
                "unique_organisms_qcov_ge80": len(orgs_cov80),
                "hits_full_450_600_qcov80": len(sub_full),
                "top5_organisms_qcov80": "; ".join(orgs_cov80[:5]),
            })
        meta_summary["queries"][qname] = {
            "query_len": qlen,
            "rid": rid,
            "total_hits_returned": len(hits),
            "hitlist_capped_at_size": capped_flag,
            "min_pct_identity_in_top_cap": min_id_in_cap,
            "max_pct_identity": max(h["pct_identity"] for h in hits) if hits else 0.0,
            "hits_gt_60pct": sum(1 for h in hits if h["pct_identity"] > 60.0),
            "orgs_gt_60pct": sorted({h["organism"] for h in hits if h["pct_identity"] > 60.0}),
        }
        print(
            f"[DONE] {qname}: returned={len(hits)} (capped={capped_flag}, min_id={min_id_in_cap}%), "
            f">60% hits={meta_summary['queries'][qname]['hits_gt_60pct']}, "
            f"orgs={meta_summary['queries'][qname]['orgs_gt_60pct']}"
        )

    with (out_dir / "orth_r01_r02_discovery_curves.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(curve_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(curve_rows)
    (out_dir / "orth_r01_r02_summary.json").write_text(
        json.dumps(meta_summary, indent=2) + "\n", encoding="utf-8", newline="\n"
    )


if __name__ == "__main__":
    main()
