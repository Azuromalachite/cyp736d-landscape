#!/usr/bin/env python3
"""Retrieve public sequence records; retain unresolved requests explicitly."""
import argparse
import csv
import hashlib
import json
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[1]

def sha(data):
    return hashlib.sha256(data).hexdigest()

def fasta_sequence(data):
    lines = data.decode().splitlines()
    if sum(line.startswith(">") for line in lines) != 1:
        raise ValueError("expected one FASTA record")
    return "".join(line.strip() for line in lines if not line.startswith(">")).upper().rstrip("*")

def retrieve(url, path):
    rec = {"url": url, "retrieved_utc": datetime.now(timezone.utc).isoformat()}
    try:
        with urlopen(Request(url, headers={"User-Agent": "cyp736d-landscape/0.1"}), timeout=45) as response:
            data = response.read()
            rec.update(http_status=response.status, final_url=response.url, raw_sha256=sha(data))
        path.write_bytes(data)
        return rec, data
    except Exception as exc:
        rec["error"] = str(exc)
        return rec, None

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    raw = args.out / "raw"
    raw.mkdir(exist_ok=True)
    with (ROOT / "SEED-R02/closest_hits.tsv").open() as f:
        targets = list(csv.DictReader(f, delimiter="\t"))
    local = fasta_sequence((ROOT / "MIN-R02/bcifs_wyv92565.fasta").read_bytes())
    manifest = [{"accession": "WYV92565.1_local", "length": len(local),
                 "sequence_sha256": sha(local.encode())}]
    for row in targets:
        acc, kind = row["accession"], row["record_type"]
        rec, data = retrieve(f"https://rest.uniprot.org/{kind}/{acc}?format=json", raw / f"{acc}.json")
        rec.update(accession=acc, record_type=kind)
        if data:
            try:
                obj = json.loads(data)
                seq = obj["sequence"]["value"].upper().rstrip("*")
                rec.update(length=len(seq), sequence_sha256=sha(seq.encode()),
                           primary_accession=obj.get("primaryAccession"),
                           uniParcId=obj.get("uniParcId"),
                           organism=obj.get("organism"),
                           protein_description=obj.get("proteinDescription"),
                           cross_references=obj.get("uniParcCrossReferences", obj.get("uniProtKBCrossReferences", [])))
            except (KeyError, ValueError, TypeError) as exc:
                rec["parse_error"] = str(exc)
        manifest.append(rec)
        time.sleep(0.5)
    for acc, db, rettype in [("WYV92565.1", "protein", "fasta"), ("OP413819", "nuccore", "gb")]:
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db={db}&id={acc}&rettype={rettype}&retmode=text"
        rec, data = retrieve(url, raw / f"{acc}.{rettype}")
        rec["accession"] = acc
        if data and rettype == "fasta":
            try:
                seq = fasta_sequence(data)
                rec.update(length=len(seq), sequence_sha256=sha(seq.encode()), matches_local=(seq == local))
            except (ValueError, UnicodeError) as exc:
                rec["parse_error"] = str(exc)
        if rettype == "gb":
            rec["cds_crosswalk_status"] = "manual_review_required"
        manifest.append(rec)
        time.sleep(0.5)
    groups = {}
    for rec in manifest:
        if "sequence_sha256" in rec:
            groups.setdefault(rec["sequence_sha256"], []).append(rec["accession"])
    result = {"records": manifest, "exact_sequence_groups": groups,
              "unresolved": [r["accession"] for r in manifest if "error" in r or "parse_error" in r],
              "note": "Exact sequence groups do not imply identical taxa or experimentally verified function."}
    (args.out / "provenance.json").write_text(json.dumps(result, indent=2) + "\n")
    print(f"Recorded {len(manifest)} entries; {len(result['unresolved'])} retrieval/parse failures")
    return int(bool(result["unresolved"]))

if __name__ == "__main__":
    raise SystemExit(main())
