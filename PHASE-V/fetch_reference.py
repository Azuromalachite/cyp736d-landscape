# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Stage and QC reference candidates from PHASE-V/reference-targets.tsv; not automatic functional classification."""

import argparse
import csv
import hashlib
import json
import re
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path


def accession_in_header(acc: str, header: str) -> bool:
    pattern = rf"(?:^|[|>\s]){re.escape(acc)}(?:[.\s|]|$)"
    return re.search(pattern, header) is not None


def organism_matches(expected_spec: str, header: str) -> tuple[bool, str]:
    synonyms = [x.strip() for x in expected_spec.split("|") if x.strip()]
    hl = header.casefold()
    for syn in synonyms:
        if syn.casefold() in hl:
            return True, syn
    return False, ""


def main():
    p = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description="Retrieve and QC reference candidates from reference-targets.tsv.")
    ap.add_argument("--out", required=True, type=Path, help="Output directory for candidate FASTAs and manifest.json")
    ap.add_argument("--targets", type=Path, default=p / "reference-targets.tsv")
    ap.add_argument("--manifest-out", type=Path, default=None, help="Optional extra path to mirror manifest JSON (e.g. PHASE-V/reference_retrieval_manifest.json)")
    args = ap.parse_args()
    o = args.out
    o.mkdir(parents=True, exist_ok=True)

    log = []
    verified_fasta = []
    candidate_fasta = []
    with args.targets.open(encoding="utf-8") as f:
        targets = list(csv.DictReader(f, delimiter="\t"))

    for r in targets:
        a = r["accession"]
        db = r["database"]
        now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        if db not in ("UniProt", "NCBI"):
            log.append(dict(r, retrieved_at_utc=now_utc, cache_reused=False, status="manual_pending"))
            continue
        url = (
            f"https://rest.uniprot.org/uniprotkb/{a}.fasta"
            if db == "UniProt"
            else f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id={a}&rettype=fasta&retmode=text"
        )
        try:
            fa_path = o / f"{a}.fasta"
            if fa_path.is_file():
                raw = fa_path.read_bytes()
                ts_utc = datetime.fromtimestamp(fa_path.stat().st_mtime, tz=timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
                reused = True
            else:
                req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
                with urllib.request.urlopen(req, timeout=45) as resp:
                    raw = resp.read()
                ts_utc = now_utc
                reused = False
                time.sleep(0.35)

            # Validate BEFORE writing cache to avoid cache poisoning
            h, *lines = raw.decode("utf-8").strip().splitlines()
            if not h.startswith(">") or any(x.startswith(">") for x in lines):
                raise ValueError("expected one FASTA record")
            s = "".join(lines).upper().rstrip("*")
            if not accession_in_header(a, h) or not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", s):
                raise ValueError("accession token or alphabet mismatch")
            if not 450 <= len(s) <= 600:
                raise ValueError(f"outside operational length range (len={len(s)})")
            if not reused:
                fa_path.write_bytes(raw)

            org_ok, matched_org = organism_matches(r["expected_organism"], h)
            mc = re.search(r"([A-Z]F..G.R.C.G)", s)
            heme_motif = f"{mc.start() + 1}:{mc.group(1)}" if mc else "none"
            rec_status = "retrieved_verified_header_organism" if org_ok else "retrieved_manual_taxon_alias_review_pending"
            log.append(
                dict(
                    r,
                    retrieved_at_utc=ts_utc,
                    cache_reused=reused,
                    status=rec_status,
                    organism_header_match=org_ok,
                    matched_organism_term=matched_org,
                    heme_motif=heme_motif,
                    header=h,
                    length=len(s),
                    sha256=hashlib.sha256(s.encode("ascii")).hexdigest(),
                    raw_sha256=hashlib.sha256(raw).hexdigest(),
                    url=url,
                )
            )
            candidate_fasta.append(f">{a}\n{s}\n")
            if org_ok:
                verified_fasta.append(f">{a}\n{s}\n")
        except Exception as e:
            log.append(dict(r, retrieved_at_utc=now_utc, cache_reused=False, status="unresolved", error=str(e), url=url))

    manifest_txt = json.dumps(log, indent=2) + "\n"
    (o / "manifest.json").write_text(manifest_txt, encoding="utf-8", newline="\n")
    if args.manifest_out is not None:
        args.manifest_out.parent.mkdir(parents=True, exist_ok=True)
        args.manifest_out.write_text(manifest_txt, encoding="utf-8", newline="\n")
    (o / "candidate_reference.fasta").write_text("".join(candidate_fasta), encoding="utf-8", newline="\n")
    (o / "verified_reference.fasta").write_text("".join(verified_fasta), encoding="utf-8", newline="\n")

    n_ver = sum(1 for x in log if x["status"] == "retrieved_verified_header_organism")
    n_rev = sum(1 for x in log if x["status"] == "retrieved_manual_taxon_alias_review_pending")
    n_pend = sum(1 for x in log if x["status"] == "manual_pending")
    n_err = sum(1 for x in log if x["status"] == "unresolved")
    print(f"[fetch_reference] verified={n_ver}, review_pending={n_rev}, manual_pending={n_pend}, unresolved={n_err}")
    if n_err:
        raise SystemExit("Partial retrieval; inspect manifest.json")


if __name__ == "__main__":
    main()
