# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "biopython",
# ]
# ///
"""CYP71F-R01: Recover and verify CDS translation and SHA-256 checksums for TaCYP71F53 (ON108661) and TaCYP71C164 (ON108660) from NCBI GenBank + UniProt SPARQL."""

import argparse
import csv
import hashlib
import io
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

from Bio import SeqIO

TARGETS = [
    ("TaCYP71F53", "ON108661", "Triticum aestivum", "Polturak et al. 2023 (DOI 10.1038/s41467-023-42464-3); artocarpanone A aryl migration + desaturation"),
    ("TaCYP71C164", "ON108660", "Triticum aestivum", "Polturak et al. 2023 (DOI 10.1038/s41467-023-42464-3); pathway partner in wheat triticein BGC4"),
]


def sparql_uniprot_exact(seq: str, retries: int = 3) -> list[str]:
    q = (
        "PREFIX up: <http://purl.uniprot.org/core/> "
        "PREFIX rdf: <http://www.w3.org/1999/02/22-rdf-syntax-ns#> "
        f'SELECT ?protein WHERE {{ ?protein a up:Protein ; up:sequence/rdf:value "{seq}" . }} LIMIT 10'
    )
    url = "https://sparql.uniprot.org/sparql?" + urllib.parse.urlencode({"query": q, "format": "json"})
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url,
                headers={"Accept": "application/sparql-results+json", "User-Agent": "CYP736D-Landscape/1.0"},
            )
            with urllib.request.urlopen(req, timeout=25) as r:
                d = json.loads(r.read().decode("utf-8"))
            return sorted({b["protein"]["value"].rsplit("/", 1)[-1] for b in d.get("results", {}).get("bindings", [])})
        except Exception as e:
            last_err = e
            if attempt + 1 < retries:
                time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"UniProt SPARQL exact-sequence lookup failed after {retries} attempts: {last_err}")


def main():
    default_out = Path(__file__).resolve().parents[1] / "results"
    ap = argparse.ArgumentParser(description="Verify ON108661 (TaCYP71F53) and ON108660 (TaCYP71C164).")
    ap.add_argument("--out-dir", type=Path, default=default_out)
    ap.add_argument("--raw-dir", type=Path, default=None, help="Optional dir for raw GenBank records")
    ap.add_argument("--skip-sparql", action="store_true", help="Skip live UniProt SPARQL query (offline check)")
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    raw_dir = args.raw_dir or (args.out_dir.parent / "raw_cache")
    raw_dir.mkdir(parents=True, exist_ok=True)

    rows = []
    fasta_lines = []
    for name, acc, exp_org, role in TARGETS:
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=gb&retmode=text"
        gb_path = raw_dir / f"{acc}.gb"
        if gb_path.is_file():
            raw = gb_path.read_bytes()
        else:
            req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                raw = resp.read()
            gb_path.write_bytes(raw)

        rec = SeqIO.read(io.StringIO(raw.decode("utf-8")), "genbank")
        if rec.id.split(".")[0] != acc:
            raise ValueError(f"Accession mismatch: {rec.id} != {acc}")
        org = rec.annotations.get("organism", "")
        if org.casefold() != exp_org.casefold():
            raise ValueError(f"Organism mismatch: {org} != {exp_org}")
        cds_feats = [f for f in rec.features if f.type == "CDS"]
        if len(cds_feats) != 1:
            raise ValueError(f"Expected 1 CDS, found {len(cds_feats)}")
        cds = cds_feats[0]
        codon_start = int(cds.qualifiers.get("codon_start", ["1"])[0])
        transl_table = int(cds.qualifiers.get("transl_table", ["1"])[0])
        seq = str(cds.extract(rec.seq)[codon_start - 1:].translate(table=transl_table, cds=True))
        if cds.qualifiers.get("translation") != [seq]:
            raise ValueError(f"CDS translation mismatch for {acc}")

        prot_id = (cds.qualifiers.get("protein_id") or [""])[0]
        if args.skip_sparql:
            uniprot_exact = []
            uniprot_field = "skipped_offline"
        else:
            uniprot_exact = sparql_uniprot_exact(seq)
            uniprot_field = ";".join(uniprot_exact) if uniprot_exact else "none_in_uniprotkb"
        mc = re.search(r"([A-Z]F..G.R.C.G)", seq)
        heme_motif = f"{mc.start() + 1}:{mc.group(1)}" if mc else "none"
        cys_i = mc.start() + 8 if mc else -1
        ex = [m.start() for m in re.finditer(r"E[A-Z]{2}R", seq) if cys_i > 0 and 60 <= (cys_i - m.start()) <= 105]
        exxr_str = f"{ex[-1] + 1}:{seq[ex[-1]:ex[-1] + 4]}" if ex else "none"
        exxr_p8 = seq[ex[-1] + 8] if (ex and ex[-1] + 8 < len(seq)) else "-"

        prot_sha = hashlib.sha256(seq.encode("ascii")).hexdigest()
        raw_sha = hashlib.sha256(raw).hexdigest()
        rows.append({
            "enzyme": name,
            "nucleotide_accession": rec.id,
            "protein_accession": prot_id,
            "uniprot_exact_match": uniprot_field,
            "organism": org,
            "cds_bp": len(cds.extract(rec.seq)),
            "aa_length": len(seq),
            "translation_verified": "exact_match",
            "heme_motif": heme_motif,
            "exxr_motif": exxr_str,
            "exxr_p8": exxr_p8,
            "protein_sha256": prot_sha,
            "genbank_raw_sha256": raw_sha,
            "source_url": url,
            "role": role,
        })
        uniprot_hdr = ",".join(uniprot_exact) if uniprot_exact else uniprot_field
        fasta_lines.append(
            f">{name}|{prot_id}|{rec.id}|uniprot={uniprot_hdr}|len={len(seq)}|sha256={prot_sha[:12]}\n{seq}\n"
        )
        print(
            f"[VERIFIED] {name}: {rec.id} -> {prot_id} (UniProt={uniprot_field}) "
            f"len={len(seq)} heme={heme_motif} EXXR+8={exxr_p8} sha256={prot_sha[:12]}"
        )

    with (args.out_dir / "cyp71f_r01_crosswalk.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (args.out_dir / "cyp71f_r01_verified.fasta").write_text("".join(fasta_lines), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
