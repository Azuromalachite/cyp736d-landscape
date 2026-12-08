import pathlib
import subprocess

SCRIPT = r"C:\Users\user\.gemini\config\plugins\structural-biology\skills\uniprot_database\scripts\uniprot_tools.py"
OUT = pathlib.Path(r"C:\Users\user\Documents\antigravity\intelligent-mendel\cyp_atlas\MIN-R01\seed_sequences.fasta")

queries = [
    ("BcIFS_LC177363", "LC177363"),
    ("CYP736D1_AB538229", "AB538229"),
    ("CYP736A107_AHN09742", "AHN09742"),
    ("CYP736A163_Malus", "A0A0E3SY51"),
    ("CYP736A2_Lotus", "CYP736A2"),
    ("CYP736A167_Santalum", "A0A142I6X1"),
    ("CYP736A61", "CYP736A61"),
    ("CYP93C2", "gene:CYP93C2"),
    ("MtCYP93C", 'Medicago AND "2-hydroxyisoflavanone synthase"'),
    ("TaCYP71F53", 'CYP71F53 OR (Triticum AND "isoflavone")'),
    ("CtF6H", 'Carthamus AND "flavanone"'),
]

fastas = []
for lbl, q in queries:
    res = subprocess.run(["uv", "run", SCRIPT, "search", q, "--format", "fasta", "--limit", "3"], capture_output=True, text=True, encoding="utf-8")
    hits = [x for x in res.stdout.strip().split(">") if x.strip()]
    print(f"{lbl}: {len(hits)} fasta hit(s)")
    if hits:
        fastas.append(f">{lbl}|" + hits[0].strip())

OUT.write_text("\n".join(fastas) + "\n", encoding="utf-8")
print("Wrote:", OUT)
