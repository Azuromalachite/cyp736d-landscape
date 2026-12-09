# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""CYP71F-R02 / R03: Audit named CYP71F inventory & taxonomic distribution across UniProtKB, Plant P450 DB (erda.dk), and NCBI Protein.

Strictly separates single-letter subfamily CYP71F (CYP71F1..53) from two-letter subfamilies (CYP71FB, CYP71FL, etc.).
Taxon proteome screening (CYP71F-R05) is handled separately by build_package_viii_all.py.
"""

import argparse
import csv
import hashlib
import json
import re
import urllib.parse
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

UNIPROT_STREAM = "https://rest.uniprot.org/uniprotkb/stream"
PLANT_P450_URL = "https://erda.dk/public/vgrid/PlantP450/table.html"
NCBI_ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
NCBI_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

STRICT_CYP71F_RE = re.compile(r"\b(?:CYP\s*|P450\s+)71F(\d+)[A-Za-z0-9]*\b", re.I)
TWO_LETTER_71F_RE = re.compile(r"\b(?:CYP\s*|P450\s+)71F([A-Z]\d+[A-Za-z0-9]*)\b", re.I)


def uniprot_stream_tsv(query: str, fields: str, cache_path: Path):
    if cache_path.is_file():
        txt = cache_path.read_text(encoding="utf-8")
    else:
        url = UNIPROT_STREAM + "?" + urllib.parse.urlencode({"query": query, "format": "tsv", "fields": fields})
        req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
        with urllib.request.urlopen(req, timeout=90) as r:
            txt = r.read().decode("utf-8").replace("\r\n", "\n")
        cache_path.write_text(txt, encoding="utf-8", newline="\n")
    return list(csv.DictReader(txt.splitlines(), delimiter="\t"))


def fetch_plant_p450_cyp71f(cache_path: Path):
    """Fetch Plant P450 Database HTML table and parse single-letter CYP71F vs two-letter CYP71F[A-Z] rows."""
    try:
        if cache_path.is_file():
            html = cache_path.read_text(encoding="utf-8", errors="replace")
        else:
            req = urllib.request.Request(PLANT_P450_URL, headers={"User-Agent": "CYP736D-Landscape/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                html = r.read().decode("utf-8", errors="replace")
            cache_path.write_text(html, encoding="utf-8", newline="\n")
        rows = re.findall(r"<tr[^>]*>(.*?)</tr>", html, flags=re.S | re.I)
        strict_hits, two_letter_hits = [], []
        for tr in rows:
            cells = [
                re.sub(r"<[^>]+>", "", c).strip()
                for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", tr, flags=re.S | re.I)
            ]
            if not cells:
                continue
            joined = " ".join(cells)
            if STRICT_CYP71F_RE.search(joined):
                strict_hits.append(cells)
            elif TWO_LETTER_71F_RE.search(joined):
                two_letter_hits.append(cells)
        return {
            "status": "retrieved",
            "url": PLANT_P450_URL,
            "n_strict_cyp71f_rows": len(strict_hits),
            "strict_cyp71f_rows": strict_hits,
            "n_two_letter_cyp71fx_rows": len(two_letter_hits),
            "two_letter_cyp71fx_rows": two_letter_hits,
        }
    except Exception as e:
        return {
            "status": "failed",
            "url": PLANT_P450_URL,
            "error": str(e),
            "n_strict_cyp71f_rows": 0,
            "strict_cyp71f_rows": [],
            "n_two_letter_cyp71fx_rows": 0,
            "two_letter_cyp71fx_rows": [],
        }


def fetch_ncbi_cyp71f_named(cache_path: Path):
    """Query NCBI Protein for named CYP71F records and separate single-letter CYP71F from two-letter CYP71F[A-Z]."""
    term = '("CYP71F*"[All Fields] OR "CYP71F"[Title]) AND ("cytochrome P450"[All Fields] OR "CYP71F"[All Fields])'
    try:
        if cache_path.is_file():
            fa_txt = cache_path.read_text(encoding="utf-8", errors="replace")
        else:
            s_url = NCBI_ESEARCH + "?" + urllib.parse.urlencode({
                "db": "protein", "term": term, "retmax": "200", "retmode": "json",
            })
            req = urllib.request.Request(s_url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                ids = json.loads(r.read().decode("utf-8")).get("esearchresult", {}).get("idlist", [])
            if ids:
                f_url = NCBI_EFETCH + "?" + urllib.parse.urlencode({
                    "db": "protein", "id": ",".join(ids), "rettype": "fasta", "retmode": "text",
                })
                freq = urllib.request.Request(f_url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
                with urllib.request.urlopen(freq, timeout=45) as r:
                    fa_txt = r.read().decode("utf-8", errors="replace").replace("\r\n", "\n")
            else:
                fa_txt = ""
            cache_path.write_text(fa_txt, encoding="utf-8", newline="\n")

        strict_hits, two_letter_hits = [], []
        cur_hdr, cur_seq = None, []

        def flush_rec():
            if cur_hdr is None:
                return
            seq = "".join(cur_seq).upper()
            acc = cur_hdr.split()[0]
            m_org = re.findall(r"\[([^\[\]]+)\]", cur_hdr)
            org = m_org[-1] if m_org else "unknown"
            rec_obj = {
                "accession": acc,
                "organism": org,
                "length": len(seq),
                "header": cur_hdr[:140],
                "sha256_12": hashlib.sha256(seq.encode("ascii")).hexdigest()[:12],
            }
            if STRICT_CYP71F_RE.search(cur_hdr):
                rec_obj["matched_name"] = STRICT_CYP71F_RE.search(cur_hdr).group(0)
                strict_hits.append(rec_obj)
            elif TWO_LETTER_71F_RE.search(cur_hdr):
                rec_obj["matched_name"] = TWO_LETTER_71F_RE.search(cur_hdr).group(0)
                two_letter_hits.append(rec_obj)

        for ln in fa_txt.splitlines():
            if ln.startswith(">"):
                flush_rec()
                cur_hdr = ln[1:].strip()
                cur_seq = []
            elif cur_hdr is not None:
                cur_seq.append(ln.strip())
        flush_rec()
        return {
            "status": "retrieved",
            "query": term,
            "n_strict_cyp71f_records": len(strict_hits),
            "strict_cyp71f_records": strict_hits,
            "n_two_letter_cyp71fx_records": len(two_letter_hits),
            "two_letter_cyp71fx_records": two_letter_hits,
        }
    except Exception as e:
        return {
            "status": "failed",
            "query": term,
            "error": str(e),
            "n_strict_cyp71f_records": 0,
            "strict_cyp71f_records": [],
            "n_two_letter_cyp71fx_records": 0,
            "two_letter_cyp71fx_records": [],
        }


def main():
    default_base = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser(description="Audit named CYP71F inventory across UniProtKB, Plant P450 DB, and NCBI Protein.")
    ap.add_argument("--base-dir", type=Path, default=default_base)
    ap.add_argument("--out-dir", type=Path, default=None)
    args = ap.parse_args()
    base = args.base_dir
    out_dir = args.out_dir or (base / "CYP71F" / "results")
    raw_dir = base / "CYP71F" / "raw_cache"
    out_dir.mkdir(parents=True, exist_ok=True)
    raw_dir.mkdir(parents=True, exist_ok=True)

    fields = "accession,reviewed,gene_names,protein_name,organism_name,lineage,length,sequence"
    cyp71f_rows = uniprot_stream_tsv(
        '(gene:CYP71F* OR protein_name:"71F") AND xref:pfam-PF00067',
        fields,
        raw_dir / "uniprot_cyp71f_pf00067.tsv",
    )
    strict_rows, two_letter_rows = [], []
    uniq_strict, uniq_two = {}, {}
    clade_counts = Counter()
    for r in cyp71f_rows:
        txt = f"{r['Gene Names']} {r['Protein names']}"
        m_strict = STRICT_CYP71F_RE.search(txt)
        m_two = TWO_LETTER_71F_RE.search(txt) if not m_strict else None
        if not m_strict and not m_two:
            continue
        seq = r["Sequence"]
        sha = hashlib.sha256(seq.encode("ascii")).hexdigest()
        L = int(r["Length"])
        lin = r.get("Taxonomic lineage", "")
        clade = (
            "Poaceae" if "Poaceae" in lin else
            "Liliopsida_other" if "Liliopsida" in lin else
            "Pentapetalae_eudicot" if "eudicotyledons" in lin else
            "other_viridiplantae"
        )
        row = {
            "accession": r["Entry"],
            "reviewed": r["Reviewed"],
            "matched_name": (m_strict or m_two).group(0),
            "subfamily_class": "CYP71F_single_letter" if m_strict else "CYP71FX_two_letter",
            "organism": r["Organism"],
            "clade": clade,
            "length": L,
            "seq_sha256_12": sha[:12],
            "protein_name": r["Protein names"][:80],
        }
        if m_strict:
            uniq_strict[sha] = r["Entry"]
            clade_counts[clade] += 1
            strict_rows.append(row)
        else:
            uniq_two[sha] = r["Entry"]
            two_letter_rows.append(row)

    plant_p450 = fetch_plant_p450_cyp71f(raw_dir / "plant_p450_table.html")
    ncbi_named = fetch_ncbi_cyp71f_named(raw_dir / "ncbi_cyp71f_named.fasta")

    summary = {
        "analysis_date_utc": datetime.now(timezone.utc).strftime("%Y-%m-%d"),
        "scope": "CYP71F-R02 and CYP71F-R03 named-database inventory (single-letter CYP71F vs two-letter CYP71F[A-Z] subfamilies)",
        "uniprotkb_pf00067": {
            "strict_cyp71f_named_records": len(strict_rows),
            "strict_cyp71f_exact_unique": len(uniq_strict),
            "two_letter_cyp71fx_named_records": len(two_letter_rows),
            "two_letter_cyp71fx_exact_unique": len(uniq_two),
            "clades": dict(clade_counts),
            "records": strict_rows + two_letter_rows,
        },
        "plant_p450_db": plant_p450,
        "ncbi_protein_named": ncbi_named,
        "p450atlas_blocker": "p450atlas.org bulk CYP71F sequence dump is not exposed via an open public REST API; sequence-based proteome mining (CYP71F-R05 / ORTH-R03) is used instead.",
    }
    (out_dir / "cyp71f_r02_r03_inventory_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    print(
        f"[CYP71F-R02/03] UniProtKB PF00067: strict CYP71F={len(strict_rows)}, two-letter CYP71FX={len(two_letter_rows)} | "
        f"PlantP450DB: strict={plant_p450['n_strict_cyp71f_rows']}, two-letter={plant_p450['n_two_letter_cyp71fx_rows']} | "
        f"NCBI Protein: strict={ncbi_named['n_strict_cyp71f_records']}, two-letter={ncbi_named['n_two_letter_cyp71fx_records']}"
    )


if __name__ == "__main__":
    main()
