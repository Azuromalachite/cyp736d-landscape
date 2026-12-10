# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""PR #20 / GENOME-R01..R02 bounded pilot: 4-job Iris (txid26378) WGS & TSA remote NCBI QBLAST TBLASTN test."""

import argparse
import csv
import hashlib
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree as ET

QBLAST = "https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi"
UA = {"User-Agent": "CYP736D-Landscape/1.0"}


def http_get_text(url: str, data: bytes | None = None, timeout: int = 60) -> tuple[int, str]:
    req = urllib.request.Request(url, data=data, headers=UA)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.status, resp.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        return e.code, e.read().decode("utf-8", errors="replace")


def load_bcifs(base_dir: Path) -> tuple[str, str]:
    fa = (base_dir / "MIN-R01" / "min_r01_curated_seeds.fasta").read_text(encoding="utf-8")
    cur, recs = None, {}
    for ln in fa.splitlines():
        if ln.startswith(">"):
            cur = ln[1:].strip()
            recs[cur] = []
        elif cur:
            recs[cur].append(ln.strip())
    for k, v in recs.items():
        if "WYV92565" in k:
            seq = "".join(v).upper().rstrip("*")
            return seq, hashlib.sha256(seq.encode("ascii")).hexdigest()
    raise RuntimeError("WYV92565.1 not found in MIN-R01/min_r01_curated_seeds.fasta")


def load_cyp736a12(cache_dir: Path) -> tuple[str, str, int]:
    cpath = cache_dir / "A0A371G8U6.fasta"
    status = 200
    if not (cpath.is_file() and cpath.stat().st_size > 20):
        cache_dir.mkdir(parents=True, exist_ok=True)
        status, txt = http_get_text("https://rest.uniprot.org/uniprotkb/A0A371G8U6.fasta", timeout=30)
        if status != 200 or not txt.lstrip().startswith(">"):
            raise RuntimeError(f"Failed fetching A0A371G8U6 (HTTP {status}): {txt[:120]}")
        cpath.write_text(txt.replace("\r\n", "\n"), encoding="utf-8", newline="\n")
    lines = cpath.read_text(encoding="utf-8").strip().splitlines()
    seq = "".join(ln.strip() for ln in lines[1:] if not ln.startswith(">")).upper().rstrip("*")
    return seq, hashlib.sha256(seq.encode("ascii")).hexdigest(), status


def submit_tblastn(seq: str, db: str, entrez_query: str, email: str, hitlist_size: int = 500) -> tuple[int, str, int, str]:
    params = {
        "CMD": "Put",
        "PROGRAM": "tblastn",
        "DATABASE": db,
        "QUERY": seq,
        "ENTREZ_QUERY": entrez_query,
        "EXPECT": "1e-5",
        "MATRIX_NAME": "BLOSUM62",
        "FILTER": "L",
        "GENETIC_CODE": "1",
        "HITLIST_SIZE": str(hitlist_size),
        "FORMAT_TYPE": "XML",
        "TOOL": "cyp736d-landscape",
        "EMAIL": email,
    }
    st, txt = http_get_text(QBLAST, data=urllib.parse.urlencode(params).encode("utf-8"), timeout=60)
    m_rid = re.search(r"RID\s*=\s*([A-Z0-9]+)", txt)
    m_rtoe = re.search(r"RTOE\s*=\s*(\d+)", txt)
    rid = m_rid.group(1) if m_rid else ""
    rtoe = int(m_rtoe.group(1)) if m_rtoe else 60
    return st, rid, rtoe, txt


def parse_tblastn_xml(xml_text: str) -> dict:
    if not xml_text.strip():
        return {"query_len": 0, "db": "", "version": "", "hits": []}
    root = ET.fromstring(xml_text)
    qlen = int(root.findtext(".//BlastOutput_query-len", "0"))
    db_name = root.findtext(".//BlastOutput_db", "")
    version = root.findtext(".//BlastOutput_version", "")
    eff_space = root.findtext(".//Statistics_eff-space", "")
    db_num = root.findtext(".//Statistics_db-num", "")
    db_len = root.findtext(".//Statistics_db-len", "")
    hits = []
    for hit in root.findall(".//Hit"):
        acc = hit.findtext("Hit_accession", "")
        hit_id = hit.findtext("Hit_id", "")
        hdef = hit.findtext("Hit_def", "")
        hlen = int(hit.findtext("Hit_len", "0"))
        hsps = hit.findall(".//Hsp")
        if not hsps:
            continue
        best = hsps[0]
        # Compute union of query intervals across all HSPs on the best strand
        best_frame = int(best.findtext("Hsp_hit-frame", "0"))
        best_strand = 1 if best_frame > 0 else (-1 if best_frame < 0 else 0)
        same_strand = [h for h in hsps if (1 if int(h.findtext("Hsp_hit-frame", "0")) > 0 else -1) == best_strand]
        intervals = sorted((int(h.findtext("Hsp_query-from", "1")), int(h.findtext("Hsp_query-to", "1"))) for h in same_strand)
        cur_s, cur_e = intervals[0]
        cov = 0
        for s, e in intervals[1:]:
            if s <= cur_e + 1:
                cur_e = max(cur_e, e)
            else:
                cov += cur_e - cur_s + 1
                cur_s, cur_e = s, e
        cov += cur_e - cur_s + 1
        alen = int(best.findtext("Hsp_align-len", "0"))
        ident = int(best.findtext("Hsp_identity", "0"))
        total_ident = sum(int(h.findtext("Hsp_identity", "0")) for h in same_strand)
        total_alen = sum(int(h.findtext("Hsp_align-len", "0")) for h in same_strand)
        h_coords = [(int(h.findtext("Hsp_hit-from", "0")), int(h.findtext("Hsp_hit-to", "0"))) for h in same_strand]
        h_min = min(min(a, b) for a, b in h_coords)
        h_max = max(max(a, b) for a, b in h_coords)
        hits.append({
            "accession": acc,
            "hit_id": hit_id,
            "hit_len": hlen,
            "n_hsps_total": len(hsps),
            "n_hsps_best_strand": len(same_strand),
            "best_frame": best_frame,
            "best_evalue": float(best.findtext("Hsp_evalue", "1.0")),
            "best_bit_score": round(float(best.findtext("Hsp_bit-score", "0.0")), 1),
            "sum_bit_score_strand": round(sum(float(h.findtext("Hsp_bit-score", "0.0")) for h in same_strand), 1),
            "best_hsp_pct_id": round(100.0 * ident / alen, 2) if alen else 0.0,
            "best_hsp_alen": alen,
            "chain_pct_id": round(100.0 * total_ident / total_alen, 2) if total_alen else 0.0,
            "chain_qcov_pct": round(100.0 * cov / qlen, 2) if qlen else 0.0,
            "hit_span_start": h_min,
            "hit_span_end": h_max,
            "title": hdef.replace("\t", " ")[:140],
        })
    return {
        "query_len": qlen,
        "db": db_name,
        "version": version,
        "db_num": db_num,
        "db_len": db_len,
        "eff_space": eff_space,
        "hits": hits,
    }


def main():
    default_base = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser(description="Run 4-job Iris (txid26378) WGS/TSA TBLASTN pilot.")
    ap.add_argument("--base-dir", type=Path, default=default_base)
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--cache-dir", type=Path, default=None)
    ap.add_argument("--email", type=str, default=os.environ.get("NCBI_EMAIL", ""), help="Required NCBI contact email (or set NCBI_EMAIL env var)")
    ap.add_argument("--hitlist-size", type=int, default=500, help="NCBI QBLAST HITLIST_SIZE cap (default 500; bounded pilot cap vs. 5000 proposal ceiling)")
    args = ap.parse_args()
    if not args.email or "@" not in args.email:
        ap.error("--email (or NCBI_EMAIL env var) must be set to a valid contact email per NCBI BLAST usage rules.")

    out_dir = args.out_dir or (args.base_dir / "MIN-R02" / "genome_pilot")
    cache_dir = args.cache_dir or (args.base_dir / "results" / "genome_pilot_cache")
    out_dir.mkdir(parents=True, exist_ok=True)
    cache_dir.mkdir(parents=True, exist_ok=True)

    bc_seq, bc_sha = load_bcifs(args.base_dir)
    a12_seq, a12_sha, a12_http = load_cyp736a12(cache_dir)
    print(f"[SEEDS] BcIFS WYV92565.1 len={len(bc_seq)} sha={bc_sha[:12]}")
    print(f"[SEEDS] CYP736A12 A0A371G8U6 len={len(a12_seq)} sha={a12_sha[:12]} (HTTP {a12_http})")

    entrez = "txid26378[ORGN]"
    jobs = [
        ("BcIFS_WYV92565_Iris_TSA", "WYV92565.1", bc_seq, bc_sha, "tsa_nt", entrez),
        ("BcIFS_WYV92565_Iris_WGS", "WYV92565.1", bc_seq, bc_sha, "wgs", entrez),
        ("CYP736A12_A0A371G8U6_Iris_TSA", "A0A371G8U6", a12_seq, a12_sha, "tsa_nt", entrez),
        ("CYP736A12_A0A371G8U6_Iris_WGS", "A0A371G8U6", a12_seq, a12_sha, "wgs", entrez),
    ]

    # Submit all uncached jobs sequentially (>=12s spacing per NCBI rules)
    submitted = {}
    for jname, acc, seq, sha, db, eq in jobs:
        xml_p = cache_dir / f"{jname}.xml"
        meta_p = cache_dir / f"{jname}.meta.json"
        if xml_p.is_file() and xml_p.stat().st_size > 20 and meta_p.is_file():
            submitted[jname] = json.loads(meta_p.read_text(encoding="utf-8"))
            print(f"[CACHE] {jname}: RID={submitted[jname].get('rid')} status={submitted[jname].get('status')}")
            continue
        utc_now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        st, rid, rtoe, raw = submit_tblastn(seq, db, eq, args.email, args.hitlist_size)
        info = {
            "job": jname,
            "seed_accession": acc,
            "seed_len": len(seq),
            "seed_sha256": sha,
            "database_requested": db,
            "entrez_query": eq,
            "hitlist_size": args.hitlist_size,
            "submitted_utc": utc_now,
            "put_http_status": st,
            "rid": rid,
            "rtoe_sec": rtoe,
            "status": "SUBMITTED" if rid else "PUT_FAILED",
        }
        if not rid:
            info["error_excerpt"] = raw[:300]
            print(f"[PUT_FAIL] {jname}: HTTP {st}, {raw[:200]}")
        else:
            print(f"[PUT_OK] {jname}: HTTP {st}, RID={rid}, RTOE={rtoe}s")
        meta_p.write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8", newline="\n")
        submitted[jname] = info
        time.sleep(12)

    # Poll pending jobs respectfully (>=60s between polls of the same RID!)
    pending = {j: info for j, info in submitted.items() if info["status"] == "SUBMITTED"}
    last_poll = {j: time.time() for j in pending}
    deadline = time.time() + 480
    while pending and time.time() < deadline:
        now = time.time()
        # Sleep until the earliest job is >= 60s past its last poll/submission
        wait = min(max(0.0, 62.0 - (now - last_poll[j])) for j in pending)
        if wait > 0:
            time.sleep(wait)
        for j in list(pending):
            if time.time() - last_poll[j] < 60.0:
                continue
            rid = pending[j]["rid"]
            st, info_txt = http_get_text(f"{QBLAST}?CMD=Get&FORMAT_OBJECT=SearchInfo&RID={rid}", timeout=30)
            submitted[j]["last_poll_http"] = st
            last_poll[j] = time.time()
            xml_p = cache_dir / f"{j}.xml"
            meta_p = cache_dir / f"{j}.meta.json"
            if "Status=READY" in info_txt:
                has_hits = "ThereAreHits=yes" in info_txt
                if has_hits:
                    xst, xtxt = http_get_text(f"{QBLAST}?CMD=Get&FORMAT_TYPE=XML&RID={rid}", timeout=180)
                    xml_p.write_text(xtxt, encoding="utf-8", newline="\n")
                    submitted[j]["get_http_status"] = xst
                else:
                    xml_p.write_text("<BlastOutput><BlastOutput_query-len>0</BlastOutput_query-len></BlastOutput>\n", encoding="utf-8", newline="\n")
                    submitted[j]["get_http_status"] = st
                submitted[j]["completed_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
                submitted[j]["there_are_hits"] = has_hits
                submitted[j]["status"] = "READY"
                meta_p.write_text(json.dumps(submitted[j], indent=2) + "\n", encoding="utf-8", newline="\n")
                print(f"[READY] {j} (RID={rid}): hits={has_hits}")
                del pending[j]
            elif "Status=FAILED" in info_txt or "Status=UNKNOWN" in info_txt:
                submitted[j]["status"] = "FAILED"
                submitted[j]["poll_http_status"] = st
                meta_p.write_text(json.dumps(submitted[j], indent=2) + "\n", encoding="utf-8", newline="\n")
                print(f"[FAILED] {j} (RID={rid})")
                del pending[j]
            else:
                print(f"[WAITING] {j} (RID={rid})")
            time.sleep(5)

    for j in list(pending):
        submitted[j]["status"] = "TIMED_OUT"
        submitted[j]["timeout_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        (cache_dir / f"{j}.meta.json").write_text(json.dumps(submitted[j], indent=2) + "\n", encoding="utf-8", newline="\n")
        print(f"[TIMEOUT] {j} (RID={submitted[j]['rid']})")

    # Parse all READY jobs and write compact manifests + hit tables
    manifest_rows = []
    for jname, _, _, _, _, _ in jobs:
        meta = submitted[jname]
        xml_p = cache_dir / f"{jname}.xml"
        parsed = parse_tblastn_xml(xml_p.read_text(encoding="utf-8")) if (meta["status"] == "READY" and xml_p.is_file()) else {"hits": []}
        hits = parsed.get("hits", [])
        if hits:
            with (out_dir / f"tblastn_{jname}.tsv").open("w", encoding="utf-8", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(hits[0].keys()), delimiter="\t", lineterminator="\n")
                w.writeheader()
                w.writerows(hits)
        top = hits[0] if hits else {}
        manifest_rows.append({
            "job": jname,
            "seed_accession": meta["seed_accession"],
            "seed_sha256_12": meta["seed_sha256"][:12],
            "database_requested": meta["database_requested"],
            "database_returned": parsed.get("db", ""),
            "entrez_query": meta["entrez_query"],
            "rid": meta["rid"],
            "submitted_utc": meta["submitted_utc"],
            "completed_or_timeout_utc": meta.get("completed_utc") or meta.get("timeout_utc", ""),
            "put_http": meta["put_http_status"],
            "get_or_last_poll_http": meta.get("get_http_status") or meta.get("last_poll_http", ""),
            "status": meta["status"],
            "hitlist_cap": meta["hitlist_size"],
            "returned_hits": len(hits),
            "hitlist_capped": int(len(hits) >= meta["hitlist_size"]),
            "db_num_seqs": parsed.get("db_num", ""),
            "eff_space": parsed.get("eff_space", ""),
            "top_hit_accession": top.get("accession", ""),
            "top_hit_chain_pct_id": top.get("chain_pct_id", ""),
            "top_hit_qcov_pct": top.get("chain_qcov_pct", ""),
            "top_hit_title": top.get("title", ""),
        })
        print(f"[SUMMARY] {jname}: status={meta['status']} hits={len(hits)} db_ret={parsed.get('db','')} top={top.get('accession','')} ({top.get('chain_pct_id','')}% id, {top.get('chain_qcov_pct','')}% qcov) {top.get('title','')[:60]}")

    with (out_dir / "iris_qblast_pilot_manifest.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(manifest_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(manifest_rows)
    print(f"[DONE] Wrote pilot manifest and hit TSVs to {out_dir}")


if __name__ == "__main__":
    main()
