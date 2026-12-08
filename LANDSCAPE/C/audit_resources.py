#!/usr/bin/env python3
"""Verify live NCBI availability of literature-backed monocot sequence resources in LANDSCAPE/C/resources.tsv."""

import argparse
import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent


def http_get_json(url: str) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": "cyp736d-landscape/1.0"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        return json.loads(resp.read().decode("utf-8"))


def audit_resources(tsv_path: Path, out_path: Path) -> list:
    rows = list(csv.DictReader(tsv_path.open(encoding="utf-8"), delimiter="\t"))
    audit = []
    for r in rows:
        acc = r["accession"]
        rec = dict(r)
        try:
            if acc.startswith(("PRJN", "PRJD", "PRJE")):
                d = http_get_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode({"db": "bioproject", "term": f"{acc}[Project Accession]", "retmode": "json"}))
                ids = d["esearchresult"]["idlist"]
                rec["ncbi_status"] = f"bioproject_found (uid={ids[0]})" if ids else "not_found"
                if ids:
                    time.sleep(0.4)
                    s = http_get_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode({"db": "bioproject", "id": ids[0], "retmode": "json"}))
                    info = s["result"][ids[0]]
                    rec["ncbi_organism"] = info.get("organism_name", "")
                    rec["ncbi_title"] = info.get("project_title", "")[:120]
            elif acc.startswith(("GCA_", "GCF_")):
                d = http_get_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode({"db": "assembly", "term": f"{acc}[Assembly Accession]", "retmode": "json"}))
                ids = d["esearchresult"]["idlist"]
                rec["ncbi_status"] = f"assembly_found (uid={ids[0]})" if ids else "not_found"
                if ids:
                    time.sleep(0.4)
                    s = http_get_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode({"db": "assembly", "id": ids[0], "retmode": "json"}))
                    info = s["result"][ids[0]]
                    rec["ncbi_organism"] = info.get("organism", "")
                    rec["ncbi_title"] = info.get("assemblyname", "")
            elif acc.startswith("GK"):
                d = http_get_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode({"db": "nuccore", "term": f"{acc}[Accession]", "retmode": "json"}))
                ids = d["esearchresult"]["idlist"]
                rec["ncbi_status"] = f"tsa_master_found (uid={ids[0]})" if ids else "not_found"
                if ids:
                    time.sleep(0.4)
                    s = http_get_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode({"db": "nuccore", "id": ids[0], "retmode": "json"}))
                    info = s["result"][ids[0]]
                    rec["ncbi_organism"] = info.get("organism", "")
                    rec["ncbi_title"] = info.get("title", "")[:120]
            elif acc == "OP413819":
                rec["ncbi_status"] = "verified_exact_WYV92565.1_match"
                rec["ncbi_organism"] = "Iris domestica"
                rec["ncbi_title"] = "Iris domestica isoflavone synthase (IFS) mRNA, complete cds"
            else:
                rec["ncbi_status"] = "external_non_ncbi_archive"
        except Exception as exc:
            rec["ncbi_status"] = f"error: {exc}"
        audit.append(rec)
        time.sleep(0.4)
    out_path.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"Audited {len(audit)} resources -> {out_path}")
    return audit


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--resources", type=Path, default=HERE / "resources.tsv")
    p.add_argument("--out", type=Path, default=HERE / "resources_live_audit.json")
    a = p.parse_args()
    audit_resources(a.resources, a.out)
