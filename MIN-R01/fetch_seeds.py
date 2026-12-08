"""MIN-R01: Query UniProtKB via uniprot_tools.py for CYP736, CYP93C, CYP71F53, and F6H seeds."""

import json
import pathlib
import subprocess

OUT_DIR = pathlib.Path(r"C:\Users\user\Documents\antigravity\intelligent-mendel\cyp_atlas\MIN-R01")
OUT_DIR.mkdir(parents=True, exist_ok=True)
SCRIPT = r"C:\Users\user\.gemini\config\plugins\structural-biology\skills\uniprot_database\scripts\uniprot_tools.py"

QUERIES = [
    ("CYP736D_or_Iridaceae", "CYP736D OR (taxonomy_id:26313 AND PF00067)"),
    ("CYP736A_family", "gene:CYP736A* OR protein_name:CYP736A*"),
    ("CYP93C_family", "gene:CYP93C* OR protein_name:\"isoflavone synthase\" OR (protein_name:\"2-hydroxyisoflavanone synthase\")"),
    ("CYP71F53_Beta", "CYP71F53 OR (taxonomy_id:3555 AND \"isoflavone\")"),
    ("CtF6H", "\"flavanone 6-hydroxylase\" AND Carthamus"),
]

summary = {}
for name, q in QUERIES:
    out_file = OUT_DIR / f"{name}.json"
    cmd = ["uv", "run", SCRIPT, "search", q, "--format", "json", "--limit", "25"]
    res = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8")
    if res.returncode != 0:
        print(f"[ERR] {name}:", res.stderr[:250])
        continue
    out_file.write_text(res.stdout, encoding="utf-8")
    data = json.loads(res.stdout)
    results = data.get("results", [])
    summary[name] = [
        {
            "accession": r.get("primaryAccession"),
            "id": r.get("uniProtkbId"),
            "organism": (r.get("organism") or {}).get("scientificName"),
            "length": (r.get("sequence") or {}).get("length"),
            "reviewed": r.get("entryType") == "UniProtKB reviewed (Swiss-Prot)",
            "name": (r.get("proteinDescription") or {}).get("recommendedName", {}).get("fullName", {}).get("value")
            or ((r.get("proteinDescription") or {}).get("submissionNames") or [{}])[0].get("fullName", {}).get("value"),
        }
        for r in results
    ]
    print(f"[OK] {name}: {len(results)} hits")

(OUT_DIR / "min_r01_seed_hits.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
print("Saved:", OUT_DIR / "min_r01_seed_hits.json")
