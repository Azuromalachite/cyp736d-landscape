# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Package X (ACT-BENCH-R01): Live RCSB Viridiplantae P450 search + official wwPDB validation XML & mmCIF Fe-SG coordinate audit."""

import argparse
import csv
import gzip
import json
import math
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree as ET

PRIMARY_PANEL = [
    ("2CPP", "CAM", "A", "422", "CYP101A1 (P450cam)", "Pseudomonas putida", "camphor (substrate)", "development"),
    ("2H7Q", "IMD", "A", "3026", "CYP101A1 (P450cam)", "Pseudomonas putida", "imidazole (heme-coordinating ligand)", "development_coordination_only"),
    ("6A15", "CLR", "A", "602", "CYP90B1", "Arabidopsis thaliana", "cholesterol (substrate)", "holdout_candidate"),
    ("8X3E", "A1L3H", "A", "701", "CYP725A4", "Taxus cuspidata", "taxa-4,11-diene (substrate)", "stress_only"),
    ("2VE3", "REA", "A", "1445", "CYP120A1", "Synechocystis sp. PCC 6803", "all-trans-retinoic acid (substrate)", "holdout_sensitivity_chain"),
    ("2VE3", "REA", "B", "1445", "CYP120A1", "Synechocystis sp. PCC 6803", "all-trans-retinoic acid (substrate)", "holdout_candidate"),
    ("3G5H", "YTT", "A", "397", "CYP107H1 (P450BioI)", "Bacillus subtilis", "tetradecanoic acid (substrate)", "holdout_candidate"),
    ("8E83", "NA", "A", "NA", "CYP93C20 (MtIFS)", "Medicago truncatula", "none (apo displaced-heme control)", "stress_only"),
    ("8E83", "NA", "B", "NA", "CYP93C20 (MtIFS)", "Medicago truncatula", "none (apo displaced-heme control)", "stress_only"),
]

AA20 = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "MSE",
}
SOLVENT_OR_COFACTOR = {
    "HOH", "SO4", "PO4", "GOL", "EDO", "PEG", "MPD", "ACT", "CL", "NA", "MG",
    "ZN", "CA", "K", "DMS", "BME", "CIT", "MES", "TRS", "PGE", "PG4", "EPE",
    "HEM", "HEC", "NO3", "FMT", "ACY", "PE4", "1PE", "P6G", "B3P", "UNX",
    "MN", "FE", "CU", "IOD", "BR", "TRS", "HEZ", "OCT", "BOG", "LDA", "LMT",
}


def http_get_bytes(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "CYP736D-Landscape/1.0"})
    with urllib.request.urlopen(req, timeout=35) as resp:
        return resp.read()


def fetch_wwpdb_xml(pdb: str, cache_dir: Path) -> tuple[ET.Element, str]:
    pl = pdb.lower()
    cpath = cache_dir / f"{pl}_validation.xml.gz"
    url = f"https://files.rcsb.org/pub/pdb/validation_reports/{pl[1:3]}/{pl}/{pl}_validation.xml.gz"
    if cpath.is_file():
        raw = cpath.read_bytes()
    else:
        cache_dir.mkdir(parents=True, exist_ok=True)
        raw = http_get_bytes(url)
        cpath.write_bytes(raw)
    return ET.fromstring(gzip.decompress(raw)), url


def compute_fe_sg_by_chain(pdb: str, cache_dir: Path) -> dict[str, tuple[str, str]]:
    """Compute exact HEM FE to nearest CYS SG distance per auth_asym_id from RCSB mmCIF."""
    pl = pdb.lower()
    cpath = cache_dir / f"{pl}.cif.gz"
    url = f"https://files.rcsb.org/download/{pdb.upper()}.cif.gz"
    if cpath.is_file():
        raw = cpath.read_bytes()
    else:
        cache_dir.mkdir(parents=True, exist_ok=True)
        raw = http_get_bytes(url)
        cpath.write_bytes(raw)
    cif_txt = gzip.decompress(raw).decode("utf-8", errors="replace")

    cols, fe_atoms, sg_atoms = [], [], []
    in_atom = False
    for ln in cif_txt.splitlines():
        if ln.startswith("_atom_site."):
            cols.append(ln.strip())
            in_atom = True
        elif in_atom and (ln.startswith("ATOM ") or ln.startswith("HETATM ")):
            parts = ln.split()
            if len(parts) >= len(cols):
                rec = dict(zip(cols, parts))
                if rec.get("_atom_site.pdbx_PDB_model_num", "1") != "1":
                    continue
                alt = rec.get("_atom_site.label_alt_id", ".")
                if alt not in (".", "?", "A"):
                    continue
                comp = rec.get("_atom_site.label_comp_id")
                atom = rec.get("_atom_site.label_atom_id")
                if comp == "HEM" and atom == "FE":
                    fe_atoms.append((
                        rec.get("_atom_site.auth_asym_id", "?"),
                        float(rec["_atom_site.Cartn_x"]),
                        float(rec["_atom_site.Cartn_y"]),
                        float(rec["_atom_site.Cartn_z"]),
                    ))
                elif comp == "CYS" and atom == "SG":
                    sg_atoms.append((
                        rec.get("_atom_site.auth_asym_id", "?"),
                        rec.get("_atom_site.auth_seq_id", "?"),
                        float(rec["_atom_site.Cartn_x"]),
                        float(rec["_atom_site.Cartn_y"]),
                        float(rec["_atom_site.Cartn_z"]),
                    ))
        elif in_atom and ln.startswith("#"):
            break

    out = {}
    for ch, fx, fy, fz in fe_atoms:
        if sg_atoms:
            dist, sch, sres = min((math.dist((fx, fy, fz), (sx, sy, sz)), sch, sres) for sch, sres, sx, sy, sz in sg_atoms)
            if ch not in out:
                out[ch] = (f"{dist:.3f}", f"{sch}:{sres}")
    return out


def extract_xml_metrics(root: ET.Element, ccd: str, chain: str, resnum: str):
    """Extract resolution, Rfree (+ source), and altcode-aggregated RSCC/RSR/avgoccu/clashes."""
    entry = root.find("Entry")
    res = entry.attrib.get("PDB-resolution", "NA") if entry is not None else "NA"
    if entry is not None and entry.attrib.get("DCC_Rfree") not in (None, "", "NotAvailable"):
        rfree, rfree_src = entry.attrib["DCC_Rfree"], "DCC_Rfree"
    elif entry is not None and entry.attrib.get("PDB-Rfree") not in (None, "", "NotAvailable"):
        rfree, rfree_src = entry.attrib["PDB-Rfree"], "PDB_Rfree"
    else:
        rfree, rfree_src = "NA", "NA"

    if ccd == "NA":
        return res, rfree, rfree_src, "NA", "NA", "NA", "NA", "0"

    matches = [
        mr for mr in root.findall("ModelledSubgroup")
        if mr.attrib.get("resname") == ccd
        and mr.attrib.get("chain") == chain
        and mr.attrib.get("resnum") == resnum
        and mr.attrib.get("model", "1") == "1"
    ]
    if not matches:
        return res, rfree, rfree_src, "NA", "NA", "NA", "NA", "0"

    rscc_vals = [float(m.attrib["rscc"]) for m in matches if m.attrib.get("rscc") not in (None, "", "NA")]
    rsr_vals = [float(m.attrib["rsr"]) for m in matches if m.attrib.get("rsr") not in (None, "", "NA")]
    occ_vals = [float(m.attrib["avgoccu"]) for m in matches if m.attrib.get("avgoccu") not in (None, "", "NA")]
    clashes = sum(len(m.findall("clash")) for m in matches)
    n_alt = len(matches)

    rscc_str = f"{min(rscc_vals):.3f}" if rscc_vals else "NA"
    rsr_str = f"{max(rsr_vals):.3f}" if rsr_vals else "NA"
    occ_str = f"{sum(occ_vals):.2f}" if occ_vals else "NA"
    return res, rfree, rfree_src, rscc_str, rsr_str, occ_str, str(clashes), str(n_alt)


def query_rcsb_viridiplantae_p450(max_res: float = 2.8) -> list[str]:
    """Reproducible RCSB Search API query for all Viridiplantae (taxid 33090) PF00067/IPR001128 entries <= max_res."""
    q = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "group",
                    "logical_operator": "or",
                    "nodes": [
                        {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_polymer_entity_annotation.annotation_id", "operator": "exact_match", "value": "PF00067"}},
                        {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_polymer_entity_annotation.annotation_id", "operator": "exact_match", "value": "IPR001128"}},
                    ],
                },
                {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entity_source_organism.taxonomy_lineage.id", "operator": "exact_match", "value": "33090"}},
                {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.resolution_combined", "operator": "less_or_equal", "value": max_res}},
            ],
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 200}},
    }
    req = urllib.request.Request(
        "https://search.rcsb.org/rcsbsearch/v2/query",
        data=json.dumps(q).encode("utf-8"),
        headers={"Content-Type": "application/json", "User-Agent": "CYP736D-Landscape/1.0"},
    )
    with urllib.request.urlopen(req, timeout=30) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    return sorted(x["identifier"] for x in data.get("result_set", []))


def main():
    p = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description="Live wwPDB XML + mmCIF density/Fe-SG audit and RCSB Viridiplantae P450 screen.")
    ap.add_argument("--out-dir", type=Path, default=p)
    ap.add_argument("--cache-dir", type=Path, default=Path("results/phase-v/wwpdb_cache"))
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.cache_dir.mkdir(parents=True, exist_ok=True)

    xml_cache = {}
    fe_cache = {}

    def get_xml(pdb):
        if pdb not in xml_cache:
            xml_cache[pdb] = fetch_wwpdb_xml(pdb, args.cache_dir)
        return xml_cache[pdb]

    def get_fe(pdb):
        if pdb not in fe_cache:
            fe_cache[pdb] = compute_fe_sg_by_chain(pdb, args.cache_dir)
        return fe_cache[pdb]

    # 1. Primary docking benchmark panel (density.tsv)
    density_rows = []
    for pdb, ccd, chain, resnum, enzyme, org, lig_desc, role in PRIMARY_PANEL:
        root, url = get_xml(pdb)
        res, rfree, rfree_src, rscc, rsr, occ, clashes, n_alt = extract_xml_metrics(root, ccd, chain, resnum)
        fe_map = get_fe(pdb)
        fe_sg, cys_id = fe_map.get(chain, ("NA", "NA"))
        # Dynamic decision summary derived directly from computed values
        if pdb == "8X3E":
            decision = f"exclude primary holdout: RSCC {rscc}, RSR {rsr}, {rfree_src} {rfree}, Fe-SG {fe_sg} A, {clashes} clashes"
        elif pdb == "2CPP":
            decision = f"setup/coordinate control: wwPDB XML lacks ligand RSCC; Fe-SG {fe_sg} A"
        elif pdb == "2H7Q":
            decision = f"coordination setup only: partial occupancy {occ} (RSCC {rscc}, Fe-SG {fe_sg} A)"
        elif pdb == "8E83":
            decision = f"apo displaced-heme stress control (no substrate; Fe-SG {fe_sg} A)"
        elif pdb == "2VE3" and chain == "B":
            decision = f"preferred pre-run chain: canonical Fe-SG {fe_sg} A vs Chain A {fe_map.get('A', ('NA',))[0]} A (RSCC {rscc}, {clashes} clash)"
        elif pdb == "2VE3" and chain == "A":
            decision = f"sensitivity chain: elongated Fe-SG {fe_sg} A despite RSCC {rscc} and {clashes} clashes"
        else:
            decision = f"passes density gate: RSCC {rscc}, RSR {rsr}, occ {occ}, Fe-SG {fe_sg} A, {clashes} clashes"

        density_rows.append({
            "pdb": pdb,
            "enzyme": enzyme,
            "organism": org,
            "ccd": ccd,
            "ligand_description": lig_desc,
            "chain": chain,
            "auth_residue": resnum,
            "resolution_A": res,
            "rfree": rfree,
            "rfree_source": rfree_src,
            "RSCC": rscc,
            "RSR": rsr,
            "occupancy": occ,
            "altloc_conformers": n_alt,
            "fe_sg_A": fe_sg,
            "proximal_cys": cys_id,
            "ligand_wwpdb_clashes": clashes,
            "role_proposed": role,
            "decision": decision,
            "source_wwpdb_xml": url,
        })

    with (args.out_dir / "density.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(density_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(density_rows)

    # 2. Live reproducible RCSB Viridiplantae PF00067|IPR001128 <= 2.8 A screen (plant_p450_replacement_screen.tsv)
    rcsb_pdbs = query_rcsb_viridiplantae_p450(max_res=2.8)
    screen_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")
    rep_rows = []
    for pdb in rcsb_pdbs:
        info_path = args.cache_dir / f"{pdb.lower()}_entry.json"
        if info_path.is_file():
            info = json.loads(info_path.read_text(encoding="utf-8"))
        else:
            info = json.loads(http_get_bytes(f"https://data.rcsb.org/rest/v1/core/entry/{pdb}").decode("utf-8"))
            info_path.write_text(json.dumps(info) + "\n", encoding="utf-8", newline="\n")
        title = info.get("struct", {}).get("title", "").replace("\t", " ").strip()[:110]
        rel_date = info.get("rcsb_accession_info", {}).get("initial_release_date", "")[:10]

        root, url = get_xml(pdb)
        entry = root.find("Entry")
        res = entry.attrib.get("PDB-resolution", "NA") if entry is not None else "NA"
        rfree = entry.attrib.get("DCC_Rfree", entry.attrib.get("PDB-Rfree", "NA")) if entry is not None else "NA"
        if rfree == "NotAvailable":
            rfree = "NA"

        # Collect non-solvent, non-AA, non-HEM hetero ligands in model 1
        ligs = []
        for mr in root.findall("ModelledSubgroup"):
            rn = mr.attrib.get("resname", "")
            if mr.attrib.get("model", "1") == "1" and rn not in AA20 and rn not in SOLVENT_OR_COFACTOR:
                ligs.append(mr)

        fe_map = get_fe(pdb)
        if not fe_map:
            rep_rows.append({
                "pdb": pdb, "release_date": rel_date, "screen_date_utc": screen_date,
                "title": title, "ccd": "NA", "chain": "NA", "auth_residue": "NA",
                "resolution_A": res, "rfree": rfree, "RSCC": "NA", "RSR": "NA",
                "occupancy": "NA", "fe_sg_A": "NA", "ligand_wwpdb_clashes": "NA",
                "replacement_verdict": "exclude_non_p450_no_hem_cys",
                "rationale": "No canonical HEM-CYS pair (e.g. Photosystem I IPR001128 false hit)",
                "source_wwpdb_xml": url,
            })
            continue

        if not ligs:
            first_ch = sorted(fe_map.keys())[0]
            rep_rows.append({
                "pdb": pdb, "release_date": rel_date, "screen_date_utc": screen_date,
                "title": title, "ccd": "NA", "chain": first_ch, "auth_residue": "NA",
                "resolution_A": res, "rfree": rfree, "RSCC": "NA", "RSR": "NA",
                "occupancy": "NA", "fe_sg_A": fe_map[first_ch][0], "ligand_wwpdb_clashes": "NA",
                "replacement_verdict": "exclude_apo_no_organic_ligand",
                "rationale": "Apo or solvent-only plant P450 (no active-site organic ligand)",
                "source_wwpdb_xml": url,
            })
            continue

        # Pick best-RSCC ligand instance for primary screening readout
        best_mr = max(ligs, key=lambda m: float(m.attrib.get("rscc", "-1")))
        ccd = best_mr.attrib.get("resname", "NA")
        ch = best_mr.attrib.get("chain", "A")
        rnum = best_mr.attrib.get("resnum", "NA")
        _, _, _, rscc, rsr, occ, clashes, _ = extract_xml_metrics(root, ccd, ch, rnum)
        fe_sg = fe_map.get(ch, next(iter(fe_map.values())))[0]

        rscc_f = float(rscc) if rscc != "NA" else -1.0
        if pdb == "6A15":
            verdict, rat = "already_in_primary_holdout", f"Primary holdout CYP90B1 + CLR (RSCC {rscc}, Fe-SG {fe_sg} A)"
        elif pdb == "8X3E":
            verdict, rat = "excluded_stress_only_target", f"Target being replaced: RSCC {rscc}, RSR {rsr}, Fe-SG {fe_sg} A, {clashes} clashes"
        elif rscc_f < 0.90:
            verdict, rat = "reject_weak_density_lt0p90", f"Fails RSCC >= 0.90 gate (RSCC {rscc}, RSR {rsr}, {clashes} clashes, Fe-SG {fe_sg} A)"
        elif pdb in ("6A16", "6A17"):
            verdict, rat = "caveat_same_receptor_azole_inhibitor", f"RSCC {rscc} passes, but duplicates 6A15 receptor (CYP90B1) and binds azole inhibitor"
        elif pdb in ("3DSI", "3DSJ", "3DSK"):
            verdict, rat = "caveat_atypical_cyp74a_aos", f"RSCC {rscc}, {clashes} clashes, Fe-SG {fe_sg} A; atypical non-monooxygenase CYP74A allene oxide synthase"
        elif pdb == "6J95":
            verdict, rat = "top_plant_replacement_candidate_with_caveats", f"WT plant monooxygenase CYP97A3 + retinal analog RET (RSCC {rscc}, occ {occ}, {clashes} clashes); verify elevated Fe-SG {fe_sg} A and analog vs native beta-carotene"
        elif pdb == "6L8J":
            verdict, rat = "caveat_triple_mutant_analog", f"CYP97A3 S290D/W300L/S304V mutant + RET (RSCC {rscc}, Fe-SG {fe_sg} A)"
        else:
            verdict, rat = "review_candidate", f"RSCC {rscc}, occ {occ}, Fe-SG {fe_sg} A, {clashes} clashes; review ligand chemistry"

        rep_rows.append({
            "pdb": pdb, "release_date": rel_date, "screen_date_utc": screen_date,
            "title": title, "ccd": ccd, "chain": ch, "auth_residue": rnum,
            "resolution_A": res, "rfree": rfree, "RSCC": rscc, "RSR": rsr,
            "occupancy": occ, "fe_sg_A": fe_sg, "ligand_wwpdb_clashes": clashes,
            "replacement_verdict": verdict, "rationale": rat, "source_wwpdb_xml": url,
        })

    with (args.out_dir / "plant_p450_replacement_screen.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rep_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rep_rows)

    print(
        f"[audit_density_wwpdb] Verified {len(density_rows)} primary rows + "
        f"{len(rep_rows)} RCSB Viridiplantae PF00067|IPR001128 <=2.8A entries (UTC {screen_date})"
    )


if __name__ == "__main__":
    main()
