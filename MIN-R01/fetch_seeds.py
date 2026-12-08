"""MIN-R01 Step 1: Query UniProtKB REST API for PF00067-filtered CYP736 & CYP93C families.

Pure-Python (stdlib only). Enforces PF00067 (Cytochrome P450) domain filtering so
non-P450 proteins (e.g., 2-OG dioxygenases, proteases) cannot contaminate seed hits.
Also produces a compact 250-entry UniProt CYP736 sequence set for MIN-R02 motif scans.
"""

import argparse
import json
import pathlib
import re
import urllib.parse
import urllib.request

HERE = pathlib.Path(__file__).resolve().parent
UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
HEME_RE = re.compile(r"(.)F..G.R.C.G")

QUERIES = [
    ("CYP736D_or_Iridaceae", "(CYP736D OR taxonomy_id:26313) AND xref:pfam-PF00067"),
    ("CYP736A_family", "(gene:CYP736A* OR protein_name:CYP736A*) AND xref:pfam-PF00067"),
    (
        "CYP93C_family",
        '(gene:CYP93C* OR protein_name:"2-hydroxyisoflavanone synthase" OR protein_name:"isoflavone synthase") AND xref:pfam-PF00067',
    ),
    ("Triticum_CYP71F", "(CYP71F53 OR (taxonomy_id:4565 AND CYP71F*)) AND xref:pfam-PF00067"),
    ("Carthamus_P450", "taxonomy_id:4222 AND xref:pfam-PF00067"),
]


def uniprot_search(query: str, size: int = 25) -> list:
    params = urllib.parse.urlencode({"query": query, "format": "json", "size": str(size)})
    url = f"{UNIPROT_SEARCH}?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "cyp736d-landscape/1.0"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return json.loads(resp.read().decode("utf-8")).get("results", [])


def extract_name(r: dict) -> str:
    pd = r.get("proteinDescription") or {}
    rec = (pd.get("recommendedName") or {}).get("fullName", {}).get("value")
    if rec:
        return rec
    subs = pd.get("submissionNames") or []
    if subs:
        return (subs[0].get("fullName") or {}).get("value") or ""
    return ""


def compact_record(r: dict) -> dict:
    seq = (r.get("sequence") or {}).get("value", "")
    genes = [
        g["geneName"]["value"]
        for g in (r.get("genes") or [])
        if g.get("geneName") and g["geneName"].get("value")
    ]
    return {
        "accession": r.get("primaryAccession"),
        "id": r.get("uniProtkbId"),
        "organism": (r.get("organism") or {}).get("scientificName"),
        "genes": genes,
        "length": len(seq),
        "reviewed": r.get("entryType") == "UniProtKB reviewed (Swiss-Prot)",
        "name": extract_name(r),
        "has_heme_motif": bool(HEME_RE.search(seq)),
        "sequence": seq,
    }


def main():
    parser = argparse.ArgumentParser(description="Fetch PF00067-filtered UniProtKB seed hits and CYP736 background.")
    parser.add_argument("--out-dir", type=pathlib.Path, default=HERE)
    parser.add_argument("--local-cyp736-json", type=pathlib.Path, default=None, help="Optional cached full UniProt CYP736 JSON to compact offline.")
    args = parser.parse_args()

    summary = {}
    for name, q in QUERIES:
        results = uniprot_search(q, size=25)
        summary[name] = [
            {k: v for k, v in compact_record(r).items() if k != "sequence"}
            for r in results
        ]
        print(f"[OK] {name}: {len(results)} PF00067 hits")

    out_hits = args.out_dir / "min_r01_seed_hits.json"
    out_hits.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n")
    print("Saved:", out_hits)

    # Compact 250-entry UniProt CYP736 set for MIN-R02
    if args.local_cyp736_json and args.local_cyp736_json.exists():
        raw_cyp736 = json.loads(args.local_cyp736_json.read_text(encoding="utf-8")).get("results", [])
    else:
        raw_cyp736 = uniprot_search("CYP736 AND xref:pfam-PF00067", size=250)
    compact_250 = [compact_record(r) for r in raw_cyp736]
    out_250 = args.out_dir / "uniprot_cyp736_250.json"
    out_250.write_text(json.dumps({"count": len(compact_250), "results": compact_250}, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"Saved: {out_250} ({len(compact_250)} entries)")


if __name__ == "__main__":
    main()
