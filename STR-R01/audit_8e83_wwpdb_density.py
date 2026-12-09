# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "numpy",
# ]
# ///
"""Download and audit official wwPDB validation XML reports for 8E83 (CYP93C20) and 5YLW (canonical plant P450)."""

import argparse
import gzip
import json
import os
import urllib.request
import xml.etree.ElementTree as ET
import numpy as np

STD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "MSE",
}

TARGETS = {
    "8e83": {
        "url": "https://files.rcsb.org/pub/pdb/validation_reports/e8/8e83/8e83_validation.xml.gz",
        "cys_num": 449,
        "prox_loop": (441, 451),
        "key_res": [441, 442, 443, 444, 445, 446, 447, 448, 449, 450, 451, 307, 308, 369],
    },
    "5ylw": {
        "url": "https://files.rcsb.org/pub/pdb/validation_reports/yl/5ylw/5ylw_validation.xml.gz",
        "cys_num": 437,
        "prox_loop": (429, 439),
        "key_res": [429, 430, 431, 432, 433, 434, 435, 436, 437, 438, 439],
    },
}


def fetch_xml(pdb_id: str, url: str, cache_dir: str) -> str:
    os.makedirs(cache_dir, exist_ok=True)
    gz_path = os.path.join(cache_dir, f"{pdb_id}_validation.xml.gz")
    xml_path = os.path.join(cache_dir, f"{pdb_id}_validation.xml")
    if not os.path.exists(xml_path):
        req = urllib.request.Request(url, headers={"User-Agent": "cyp736d-landscape-audit/1.0"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            raw = resp.read()
        with open(gz_path, "wb") as f:
            f.write(raw)
        with gzip.open(gz_path, "rb") as gz, open(xml_path, "wb") as out:
            out.write(gz.read())
    return xml_path


def parse_validation(pdb_id: str, xml_path: str, cfg: dict) -> dict:
    tree = ET.parse(xml_path)
    root = tree.getroot()
    entry = root.find("Entry")
    entry_attrs = dict(entry.attrib) if entry is not None else {}

    global_metrics = {
        "pdb_id": pdb_id.upper(),
        "resolution_A": entry_attrs.get("PDB-resolution"),
        "DCC_R": entry_attrs.get("DCC_R"),
        "DCC_Rfree": entry_attrs.get("DCC_Rfree"),
        "PDB_R": entry_attrs.get("PDB-R"),
        "PDB_Rfree": entry_attrs.get("PDB-Rfree"),
        "percent_RSRZ_outliers": entry_attrs.get("percent-RSRZ-outliers"),
        "clashscore": entry_attrs.get("clashscore"),
        "percent_rama_outliers": entry_attrs.get("percent-rama-outliers"),
        "percent_rota_outliers": entry_attrs.get("percent-rota-outliers"),
        "Fo_Fc_correlation": entry_attrs.get("Fo_Fc_correlation"),
    }

    ligands = []
    key_residues = []
    all_prot_rscc = []
    all_prot_rsr = []
    prox_loop_rows = []
    lo, hi = cfg["prox_loop"]

    for elem in root.findall("ModelledSubgroup"):
        a = elem.attrib
        ch = a.get("chain")
        resname = a.get("resname")
        resnum = int(a.get("resnum", "0"))
        rscc = float(a["rscc"]) if "rscc" in a else None
        rsr = float(a["rsr"]) if "rsr" in a else None
        rsrz = float(a["rsrz"]) if "rsrz" in a else None
        owab = float(a["owab"]) if "owab" in a else None
        avgoccu = float(a["avgoccu"]) if "avgoccu" in a else None

        is_lig = a.get("ligand_is_interested") == "yes" or resname in ("HEM", "HEC", "SO4", "NAR", "GEN", "GOL", "EDO", "CL", "NA", "MG")
        if is_lig:
            ligands.append({
                "chain": ch,
                "resname": resname,
                "resnum": resnum,
                "rscc": rscc,
                "rsr": rsr,
                "owab_Bfactor": owab,
                "avgoccu": avgoccu,
                "mogul_bonds_rmsz": a.get("mogul_bonds_rmsz"),
                "mogul_angles_rmsz": a.get("mogul_angles_rmsz"),
                "clashes": [dict(c.attrib) for c in elem.findall("clash")],
                "bond_outliers": [dict(b.attrib) for b in elem.findall("mog-bond-outlier")],
            })
        elif resname in STD_AA:
            if rscc is not None:
                all_prot_rscc.append(rscc)
            if rsr is not None:
                all_prot_rsr.append(rsr)
            if resnum in cfg["key_res"]:
                row = {
                    "chain": ch,
                    "residue": f"{resname}{resnum}",
                    "resnum": resnum,
                    "rscc": rscc,
                    "rsr": rsr,
                    "rsrz": rsrz,
                    "owab_Bfactor": owab,
                    "avgoccu": avgoccu,
                    "rama": a.get("rama"),
                    "rota": a.get("rota"),
                }
                key_residues.append(row)
                if lo <= resnum <= hi:
                    prox_loop_rows.append(row)

    loop_summary = {}
    for ch in sorted({r["chain"] for r in prox_loop_rows}):
        sub = [r for r in prox_loop_rows if r["chain"] == ch]
        rsccs = [r["rscc"] for r in sub if r["rscc"] is not None]
        rsrzs = [r["rsrz"] for r in sub if r["rsrz"] is not None]
        bfacs = [r["owab_Bfactor"] for r in sub if r["owab_Bfactor"] is not None]
        loop_summary[ch] = {
            "n_res": len(sub),
            "rscc_mean": round(float(np.mean(rsccs)), 3) if rsccs else None,
            "rscc_min": round(float(np.min(rsccs)), 3) if rsccs else None,
            "rsrz_max": round(float(np.max(rsrzs)), 2) if rsrzs else None,
            "rsrz_outliers_gt2": [r["residue"] for r in sub if (r["rsrz"] or 0) > 2.0],
            "owab_mean": round(float(np.mean(bfacs)), 1) if bfacs else None,
        }

    return {
        "global_metrics": global_metrics,
        "protein_rscc_median": round(float(np.median(all_prot_rscc)), 3) if all_prot_rscc else None,
        "protein_rscc_p10": round(float(np.percentile(all_prot_rscc, 10)), 3) if all_prot_rscc else None,
        "protein_rsr_median": round(float(np.median(all_prot_rsr)), 3) if all_prot_rsr else None,
        "proximal_loop_summary": loop_summary,
        "ligands": ligands,
        "key_residues": key_residues,
    }


def main():
    parser = argparse.ArgumentParser(description="Audit official wwPDB validation XML reports for 8E83 and 5YLW.")
    parser.add_argument("--cache-dir", default="STR-R01/wwpdb_validation", help="Directory to cache downloaded XML reports.")
    parser.add_argument("--out-json", default="STR-R01/wwpdb_density_audit_8e83_vs_5ylw.json", help="Output JSON summary path.")
    args = parser.parse_args()

    out = {}
    for pdb_id, cfg in TARGETS.items():
        xml_path = fetch_xml(pdb_id, cfg["url"], args.cache_dir)
        out[pdb_id.upper()] = parse_validation(pdb_id, xml_path, cfg)

    os.makedirs(os.path.dirname(os.path.abspath(args.out_json)), exist_ok=True)
    with open(args.out_json, "w", encoding="utf-8", newline="\n") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(f"Wrote wwPDB density audit -> {args.out_json}")


if __name__ == "__main__":
    main()
