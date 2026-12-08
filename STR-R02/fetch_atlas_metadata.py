"""Fetch resolution, UniProt IDs, organism, and nonpolymer ligands for all 1148 PF00067+HEM PDB entries."""

import json
import pathlib
import subprocess

ENTRIES_JSON = pathlib.Path(r"C:\Users\user\Documents\antigravity\intelligent-mendel\cyp_atlas\STR-R02\pdb_p450_hem_entries.json")
OUT_JSON = pathlib.Path(r"C:\Users\user\Documents\antigravity\intelligent-mendel\cyp_atlas\STR-R02\pdb_p450_metadata.json")
SCRIPT = r"C:\Users\user\.gemini\config\plugins\structural-biology\skills\pdb_database\scripts\fetch_pdb_metadata.py"
TMP_BATCH = pathlib.Path(r"C:\Users\user\Documents\antigravity\intelligent-mendel\cyp_atlas\STR-R02\_batch_meta.json")

raw = json.loads(ENTRIES_JSON.read_text(encoding="utf-8"))
ids = [x["identifier"] for x in raw["result_set"]]

all_entries = []
batch_size = 200
for i in range(0, len(ids), batch_size):
    chunk = ids[i : i + batch_size]
    id_list = ", ".join(f'"{x}"' for x in chunk)
    q = (
        "{ entries(entry_ids: [" + id_list + "]) { "
        "rcsb_id "
        "rcsb_entry_info { resolution_combined } "
        "polymer_entities { "
        "rcsb_polymer_entity_container_identifiers { uniprot_ids } "
        "rcsb_entity_source_organism { ncbi_scientific_name } "
        "} "
        "nonpolymer_entities { pdbx_entity_nonpoly { comp_id } } "
        "} }"
    )
    cmd = ["uv", "run", SCRIPT, "--query", q, "--output", str(TMP_BATCH)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        print(f"Batch {i} failed:", res.stderr)
        continue
    bdata = json.loads(TMP_BATCH.read_text(encoding="utf-8"))
    entries = bdata.get("data", {}).get("entries", [])
    all_entries.extend(entries)
    print(f"Fetched {len(all_entries)} / {len(ids)}")

if TMP_BATCH.exists():
    TMP_BATCH.unlink()
OUT_JSON.write_text(json.dumps(all_entries, indent=2), encoding="utf-8")
print("Saved:", OUT_JSON)
