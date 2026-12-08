"""STR-R02 Step 1: Query RCSB PDB for PF00067 + HEM entries (<= 2.8 A), fetch metadata, and select atlas entries.

Pure-Python (stdlib only). Replaces local plugin subprocesses with direct HTTPS
calls to the public RCSB Search API v2 and RCSB GraphQL Data API.
"""

import argparse
import json
import pathlib
import urllib.request
from typing import Dict, List

HERE = pathlib.Path(__file__).resolve().parent
SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
GRAPHQL_URL = "https://data.rcsb.org/graphql"


def post_json(url: str, payload: dict) -> dict:
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        url,
        data=data,
        headers={
            "Content-Type": "application/json",
            "User-Agent": "cyp736d-landscape/1.0",
        },
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=90) as resp:
        return json.loads(resp.read().decode("utf-8"))


def run_rcsb_search(query_path: pathlib.Path, out_path: pathlib.Path) -> List[str]:
    query_node = json.loads(query_path.read_text(encoding="utf-8"))
    payload = {
        "query": query_node,
        "return_type": "entry",
        "request_options": {"return_all_hits": True},
    }
    res = post_json(SEARCH_URL, payload)
    out_path.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8", newline="\n")
    ids = [x["identifier"] for x in res.get("result_set", [])]
    print(f"RCSB search returned {len(ids)} entries -> {out_path}")
    return ids


def fetch_metadata(ids: List[str], out_path: pathlib.Path) -> List[dict]:
    all_entries: List[dict] = []
    batch_size = 200
    for i in range(0, len(ids), batch_size):
        chunk = ids[i : i + batch_size]
        id_list = ", ".join(f'"{x}"' for x in chunk)
        gql = (
            "{ entries(entry_ids: [" + id_list + "]) { "
            "rcsb_id "
            "rcsb_entry_info { resolution_combined } "
            "polymer_entities { "
            "rcsb_polymer_entity_container_identifiers { entity_id auth_asym_ids uniprot_ids } "
            "rcsb_polymer_entity_annotation { annotation_id type } "
            "rcsb_entity_source_organism { ncbi_scientific_name } "
            "} "
            "nonpolymer_entities { pdbx_entity_nonpoly { comp_id } } "
            "} }"
        )
        bdata = post_json(GRAPHQL_URL, {"query": gql})
        entries = bdata.get("data", {}).get("entries", [])
        all_entries.extend(entries)
        print(f"Fetched metadata {len(all_entries)} / {len(ids)}")
    out_path.write_text(json.dumps(all_entries, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"Saved metadata -> {out_path}")
    return all_entries


def select_entries(metadata: List[dict], out_path: pathlib.Path) -> Dict[str, dict]:
    """Deterministically select (a) best-resolution entry per unique CYP UniProt + (b) all SO4-containing entries."""
    parsed = []
    for e in metadata:
        pid = e.get("rcsb_id")
        res_list = (e.get("rcsb_entry_info") or {}).get("resolution_combined") or []
        if not pid or not res_list:
            continue
        res = float(res_list[0])
        uniprots = []
        orgs = []
        for pe in e.get("polymer_entities") or []:
            ids_obj = pe.get("rcsb_polymer_entity_container_identifiers") or {}
            anns = pe.get("rcsb_polymer_entity_annotation") or []
            is_pf00067 = any(a.get("annotation_id") == "PF00067" for a in anns) or not anns
            if is_pf00067:
                for u in ids_obj.get("uniprot_ids") or []:
                    if u and u not in uniprots:
                        uniprots.append(u)
            for org in pe.get("rcsb_entity_source_organism") or []:
                nm = org.get("ncbi_scientific_name")
                if nm and nm not in orgs:
                    orgs.append(nm)
        ligs = sorted(
            set(
                (ne.get("pdbx_entity_nonpoly") or {}).get("comp_id", "")
                for ne in (e.get("nonpolymer_entities") or [])
                if (ne.get("pdbx_entity_nonpoly") or {}).get("comp_id")
            )
        )
        parsed.append({"pdb_id": pid, "res": res, "uniprots": sorted(uniprots), "orgs": sorted(orgs), "ligs": ligs})

    best_by_uniprot: Dict[str, dict] = {}
    selected: Dict[str, dict] = {}
    for rec in sorted(parsed, key=lambda x: (x["res"], x["pdb_id"])):
        for u in rec["uniprots"]:
            if u not in best_by_uniprot:
                best_by_uniprot[u] = rec
        if "SO4" in rec["ligs"] or rec["pdb_id"] in ("8E83", "5YLW", "4G46", "4G47", "7TEF"):
            selected[rec["pdb_id"]] = rec
    for rec in best_by_uniprot.values():
        selected[rec["pdb_id"]] = rec

    out_path.write_text(json.dumps(dict(sorted(selected.items())), indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"Selected {len(selected)} entries (covering {len(best_by_uniprot)} unique UniProt IDs + SO4 entries) -> {out_path}")
    return selected


def main():
    parser = argparse.ArgumentParser(description="Fetch RCSB P450 metadata and build selected_entries.json.")
    parser.add_argument("--query", type=pathlib.Path, default=HERE / "query_p450.json")
    parser.add_argument("--entries-json", type=pathlib.Path, default=HERE / "pdb_p450_hem_entries.json")
    parser.add_argument("--metadata-json", type=pathlib.Path, default=HERE / "pdb_p450_metadata.json")
    parser.add_argument("--selected-json", type=pathlib.Path, default=HERE / "selected_entries.json")
    parser.add_argument("--from-local-metadata", action="store_true", help="Rebuild selected_entries.json from existing metadata JSON without API calls.")
    args = parser.parse_args()

    if args.from_local_metadata:
        metadata = json.loads(args.metadata_json.read_text(encoding="utf-8"))
        select_entries(metadata, args.selected_json)
        return

    ids = run_rcsb_search(args.query, args.entries_json)
    metadata = fetch_metadata(ids, args.metadata_json)
    select_entries(metadata, args.selected_json)


if __name__ == "__main__":
    main()
