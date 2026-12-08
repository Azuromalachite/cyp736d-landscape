#!/usr/bin/env python3
"""Retrieve public sequence records, resolve obsolete UniProtKB entries via UniParc, and verify OP413819 CDS crosswalk."""

import argparse
import csv
import hashlib
import json
import re
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[1]


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def fasta_sequence(data: bytes) -> str:
    lines = data.decode("utf-8").splitlines()
    if sum(line.startswith(">") for line in lines) != 1:
        raise ValueError("expected one FASTA record")
    return "".join(line.strip() for line in lines if not line.startswith(">")).upper().rstrip("*")


def retrieve(url: str, path: Path, retries: int = 3):
    rec = {"url": url, "retrieved_utc": datetime.now(timezone.utc).isoformat()}
    for attempt in range(retries):
        try:
            with urlopen(Request(url, headers={"User-Agent": "cyp736d-landscape/1.0"}), timeout=45) as response:
                data = response.read()
                rec.update(http_status=response.status, final_url=response.url, raw_sha256=sha(data))
            path.write_bytes(data)
            return rec, data
        except Exception as exc:
            if attempt + 1 < retries and ("429" in str(exc) or "503" in str(exc)):
                time.sleep(1.5 * (attempt + 1))
                continue
            rec["error"] = str(exc)
            return rec, None
    return rec, None


def parse_gb_cds(gb_text: str):
    """Extract CDS /protein_id, /product, /gene, and /translation from a GenBank record."""
    cds_list = []
    parts = re.split(r"\n     CDS             ", gb_text)
    for blk in parts[1:]:
        end_m = re.search(r"\n     \S|\nORIGIN|\nCONTIG|\n//", blk)
        chunk = blk[: end_m.start()] if end_m else blk
        loc = chunk.splitlines()[0].strip()
        pid_m = re.search(r'/protein_id="([^"]+)"', chunk)
        prod_m = re.search(r'/product="([^"]+)"', chunk)
        gene_m = re.search(r'/gene="([^"]+)"', chunk)
        tr_m = re.search(r'/translation="([^"]+)"', chunk, re.S)
        tr = re.sub(r"\s+", "", tr_m.group(1)).upper().rstrip("*") if tr_m else ""
        cds_list.append({
            "location": loc,
            "protein_id": pid_m.group(1) if pid_m else "",
            "product": re.sub(r"\s+", " ", prod_m.group(1)) if prod_m else "",
            "gene": gene_m.group(1) if gene_m else "",
            "length": len(tr),
            "translation_sha256": sha(tr.encode()) if tr else "",
            "translation": tr,
        })
    return cds_list


def extract_organisms(obj: dict, resolved_kind: str):
    orgs = []
    if resolved_kind.startswith("uniparc"):
        for xr in obj.get("uniParcCrossReferences") or []:
            nm = (xr.get("organism") or {}).get("scientificName")
            if nm and nm not in orgs:
                orgs.append(nm)
    else:
        nm = (obj.get("organism") or {}).get("scientificName")
        if nm:
            orgs.append(nm)
    return orgs


def extract_protein_name(obj: dict) -> str:
    pd = obj.get("proteinDescription") or {}
    rec = (pd.get("recommendedName") or {}).get("fullName", {}).get("value")
    if rec:
        return rec
    subs = pd.get("submissionNames") or []
    if subs:
        return (subs[0].get("fullName") or {}).get("value") or ""
    return ""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--anchor", type=Path, default=ROOT / "MIN-R02/bcifs_wyv92565.fasta")
    parser.add_argument("--targets-tsv", type=Path, default=ROOT / "SEED-R02/closest_hits.tsv")
    parser.add_argument("--write-summary", type=Path, default=None, help="Optional compact git-friendly JSON summary path.")
    args = parser.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    raw = args.out / "raw"
    raw.mkdir(exist_ok=True)

    with args.targets_tsv.open(encoding="utf-8") as f:
        targets = list(csv.DictReader(f, delimiter="\t"))

    local = fasta_sequence(args.anchor.read_bytes())
    local_sha = sha(local.encode())
    manifest = [{
        "accession": "WYV92565.1_local",
        "resolved_accession": "WYV92565.1",
        "record_type": "local_anchor",
        "length": len(local),
        "sequence_sha256": local_sha,
        "pos222": local[221] if len(local) >= 222 else "",
        "pos330": local[329] if len(local) >= 330 else "",
        "pos456": local[455] if len(local) >= 456 else "",
    }]
    fasta_out = []

    for row in targets:
        acc, kind = row["accession"], row["record_type"]
        rec, data = retrieve(f"https://rest.uniprot.org/{kind}/{acc}?format=json", raw / f"{acc}.json")
        rec.update(accession=acc, record_type=kind, resolved_accession=acc, resolved_record_type=kind)
        if data:
            try:
                obj = json.loads(data.decode("utf-8"))
                entry_type = obj.get("entryType", "UniParc" if kind == "uniparc" else "unknown")
                if kind == "uniprotkb" and (entry_type == "Inactive" or not (obj.get("sequence") or {}).get("value")):
                    upi = (obj.get("extraAttributes") or {}).get("uniParcId")
                    if not upi:
                        raise ValueError(f"Inactive UniProtKB entry {acc} lacks uniParcId")
                    time.sleep(0.3)
                    rec2, data2 = retrieve(f"https://rest.uniprot.org/uniparc/{upi}?format=json", raw / f"{upi}.json")
                    if not data2:
                        raise ValueError(f"UniParc fallback {upi} failed: {rec2.get('error')}")
                    obj = json.loads(data2.decode("utf-8"))
                    rec["resolved_accession"] = upi
                    rec["resolved_record_type"] = "uniparc_resolved_from_deleted_uniprotkb"
                    rec["uniparc_url"] = rec2["url"]
                    rec["uniparc_raw_sha256"] = rec2.get("raw_sha256")
                    entry_type = "UniParc (from deleted UniProtKB)"
                seq = obj["sequence"]["value"].upper().rstrip("*")
                orgs = extract_organisms(obj, rec["resolved_record_type"])
                upi_id = obj.get("uniParcId") or (obj.get("extraAttributes") or {}).get("uniParcId")
                rec.update(
                    entry_type=entry_type,
                    protein_name=extract_protein_name(obj) or "uncharacterized/UniParc",
                    length=len(seq),
                    sequence_sha256=sha(seq.encode()),
                    primary_accession=obj.get("primaryAccession"),
                    uniParcId=upi_id,
                    organisms=orgs,
                    cross_reference_count=len(obj.get("uniParcCrossReferences", obj.get("uniProtKBCrossReferences", []))),
                )
                fasta_out.append(f">{acc}|{rec['resolved_accession']}\n{seq}")
            except (KeyError, ValueError, TypeError) as exc:
                rec["parse_error"] = str(exc)
        manifest.append(rec)
        time.sleep(0.35)

    for acc, db, rettype in [("WYV92565.1", "protein", "fasta"), ("OP413819", "nuccore", "gb")]:
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db={db}&id={acc}&rettype={rettype}&retmode=text"
        rec, data = retrieve(url, raw / f"{acc}.{rettype}")
        rec.update(accession=acc, resolved_accession=acc, record_type=f"ncbi_{db}")
        if data and rettype == "fasta":
            try:
                seq = fasta_sequence(data)
                rec.update(length=len(seq), sequence_sha256=sha(seq.encode()), matches_local=(seq == local))
            except (ValueError, UnicodeError) as exc:
                rec["parse_error"] = str(exc)
        elif data and rettype == "gb":
            gb_txt = data.decode("utf-8", errors="replace")
            cds_list = parse_gb_cds(gb_txt)
            if not cds_list:
                rec["parse_error"] = "no CDS feature found in GenBank record"
            else:
                matched = [c for c in cds_list if c["protein_id"] == "WYV92565.1"]
                c0 = matched[0] if matched else (cds_list[0] if len(cds_list) == 1 else None)
                if c0 is None:
                    rec["parse_error"] = f"ambiguous multi-CDS GenBank record ({len(cds_list)} CDSs)"
                else:
                    tr = c0["translation"]
                    rec.update(
                        cds_count=len(cds_list),
                        cds_location=c0["location"],
                        cds_protein_id=c0["protein_id"],
                        cds_product=c0["product"],
                        length=c0["length"],
                        sequence_sha256=c0["translation_sha256"],
                        matches_local=(tr == local),
                        pos222=tr[221] if len(tr) >= 222 else "",
                        pos330=tr[329] if len(tr) >= 330 else "",
                        pos456=tr[455] if len(tr) >= 456 else "",
                        cds_crosswalk_status="verified_exact_match" if tr == local else "mismatch_review_required",
                    )
        manifest.append(rec)
        time.sleep(0.45)

    groups = {}
    for rec in manifest:
        if rec.get("sequence_sha256"):
            groups.setdefault(rec["sequence_sha256"], []).append(rec["accession"])

    result = {
        "records": manifest,
        "exact_sequence_groups": groups,
        "unresolved": [r["accession"] for r in manifest if "error" in r or "parse_error" in r],
        "note": "Exact sequence groups do not imply identical taxa or experimentally verified function.",
    }
    (args.out / "provenance.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    if fasta_out:
        (args.out / "closest_hits_resolved.faa").write_text("\n".join(fasta_out) + "\n", encoding="utf-8", newline="\n")
    if args.write_summary:
        args.write_summary.parent.mkdir(parents=True, exist_ok=True)
        args.write_summary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")

    print(f"Recorded {len(manifest)} entries; {len(result['unresolved'])} retrieval/parse failures")
    return int(bool(result["unresolved"]))


if __name__ == "__main__":
    raise SystemExit(main())
