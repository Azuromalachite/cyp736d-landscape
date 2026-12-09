# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biopython",
# ]
# ///
"""Fetch Akashi 2026 candidate sequence bytes from ENA/NCBI for audit (not automatic profile promotion)."""

import argparse
import csv
import hashlib
import io
import json
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

from Bio import SeqIO


def main():
    p = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description="Retrieve Akashi 2026 INSDC accessions and verify CDS translation.")
    ap.add_argument("--out", type=Path, required=True, help="Output directory for raw records and retrieval_manifest.json")
    o = ap.parse_args().out
    o.mkdir(parents=True, exist_ok=True)

    with (p / "accession_register.tsv").open(encoding="utf-8") as f:
        targets = list(csv.DictReader(f, delimiter="\t"))

    results = []
    fasta = []
    for r in targets:
        a = r["nucleotide_accession"]
        ts_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        log = {
            "seed_id": r["seed_id"],
            "accession": a,
            "retrieved_at_utc": ts_utc,
            "status": "unresolved",
            "attempts": [],
        }
        for url, fmt in [
            (f"https://www.ebi.ac.uk/ena/browser/api/embl/{a}", "embl"),
            (f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={a}&rettype=gb&retmode=text", "genbank"),
        ]:
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
                with urllib.request.urlopen(req, timeout=30) as response:
                    raw = response.read()
                (o / f"{a}.{fmt}").write_bytes(raw)
                rec = SeqIO.read(io.StringIO(raw.decode("utf-8")), fmt)
                if rec.id.split(".")[0] != a or rec.annotations.get("organism", "").casefold() != r["species"].casefold():
                    raise ValueError("accession or organism mismatch")
                cds = [feat for feat in rec.features if feat.type == "CDS"]
                if len(cds) != 1:
                    raise ValueError("ambiguous CDS")
                feat = cds[0]
                if "pseudo" in feat.qualifiers or "pseudogene" in feat.qualifiers:
                    raise ValueError("pseudogene")
                s = str(
                    feat.extract(rec.seq)[int(feat.qualifiers.get("codon_start", ["1"])[0]) - 1:].translate(
                        table=int(feat.qualifiers.get("transl_table", ["1"])[0]),
                        cds=True,
                    )
                )
                if feat.qualifiers.get("translation") != [s]:
                    raise ValueError("annotation translation mismatch")
                if r["reported_aa_length"] and len(s) != int(r["reported_aa_length"]):
                    raise ValueError("paper length mismatch")
                ok_status = (
                    "retrieved_non_cyp_redox_partner_verified"
                    if r["seed_id"] == "LjCPR1"
                    else "retrieved_alias_review_pending"
                )
                log.update(
                    status=ok_status,
                    record_id=rec.id,
                    protein_id=feat.qualifiers.get("protein_id", []),
                    length=len(s),
                    sequence_sha256=hashlib.sha256(s.encode("ascii")).hexdigest(),
                    raw_sha256=hashlib.sha256(raw).hexdigest(),
                    source_url=url,
                )
                if r["seed_id"] != "LjCPR1":
                    fasta.append(f">{r['seed_id']}|{rec.id}|alias_review_pending\n{s}\n")
                break
            except Exception as e:
                log["attempts"].append({"url": url, "error": str(e)})
        results.append(log)

    (o / "retrieval_manifest.json").write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8", newline="\n")
    (o / "candidate_iris.fasta").write_text("".join(fasta), encoding="utf-8", newline="\n")
    if any(x["status"] == "unresolved" for x in results):
        raise SystemExit("Partial retrieval; inspect retrieval_manifest.json before promotion")


if __name__ == "__main__":
    main()
