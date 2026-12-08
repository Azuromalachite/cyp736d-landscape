"""MIN-R01 Step 2: Fetch explicitly verified functional seed sequences and enforce P450 validation gates.

Pure-Python (stdlib only). Replaces blind keyword hits[0] lookups with an
explicit accession manifest, validates canonical P450 motifs (FxxGxRxCxG, ExxR,
N-terminal Pro-rich PPGP/PxxP hinge, length 450-560 aa), deduplicates 100%-identical
sequences, and writes min_r01_curated_seeds.fasta + min_r01_seed_manifest.csv.
"""

import argparse
import csv
import pathlib
import re
import time
import urllib.request
from typing import Dict, List, Optional

HERE = pathlib.Path(__file__).resolve().parent
HEME_RE = re.compile(r"(.)F..G.R.C.G")
EXXR_RE = re.compile(r"E..R")
PRO_HINGE_RE = re.compile(r"P.{0,2}P.{0,2}P|PPGP|PLPP")

# Explicitly verified functional seed panel + tracked external-deposit targets
SEED_SPECS = [
    {
        "seed_id": "BcIFS_CYP736D",
        "source": "ncbi_protein",
        "accession": "WYV92565.1",
        "species": "Iris domestica",
        "cyp_family": "CYP736D",
        "role": "Primary target (isoflavone synthase, monocot aryl migration)",
        "reference": "NCBI WYV92565.1 (Iris domestica / Belamcanda chinensis IFS)",
    },
    {
        "seed_id": "IgCYP736D1",
        "source": "pending_external",
        "accession": "AB538229",
        "species": "Iris germanica",
        "cyp_family": "CYP736D1",
        "role": "Primary target (oxidative aryl migration; DDBJ/GenBank CDS not yet resolved via E-utilities/UniProt)",
        "reference": "Akashi et al. / Plant Cell Physiol. (AB538229)",
    },
    {
        "seed_id": "CYP736A107_Sorbus",
        "source": "ncbi_protein",
        "accession": "AHN09742.1",
        "species": "Sorbus aucuparia",
        "cyp_family": "CYP736A107",
        "role": "Aromatic oxidation control (biphenyl 4-hydroxylase; identical to UniProt A0A0E3D9Z8)",
        "reference": "Sircar et al. 2015 (AHN09742.1 / A0A0E3D9Z8)",
    },
    {
        "seed_id": "CYP736A163_Malus",
        "source": "uniprot",
        "accession": "A0A0E3SY51",
        "species": "Malus domestica",
        "cyp_family": "CYP736A163",
        "role": "Aromatic oxidation control (biphenyl 4-hydroxylase)",
        "reference": "Sircar et al. 2015 (UniProt A0A0E3SY51)",
    },
    {
        "seed_id": "CYP736A167_Santalum",
        "source": "uniprot",
        "accession": "A0A142I6X1",
        "species": "Santalum album",
        "cyp_family": "CYP736A167",
        "role": "Divergent substrate control (sesquiterpene hydroxylase)",
        "reference": "Srivastava et al. 2015 (UniProt A0A142I6X1)",
    },
    {
        "seed_id": "CYP736A61_Solanum",
        "source": "ncbi_protein",
        "accession": "XOD31304.1",
        "species": "Solanum lycopersicum",
        "cyp_family": "CYP736A61",
        "role": "Substrate diversity control (CYP736A paralog)",
        "reference": "NCBI XOD31304.1",
    },
    {
        "seed_id": "LjCYP736A2",
        "source": "pending_external",
        "accession": "chr3.CM0241.850",
        "species": "Lotus japonicus",
        "cyp_family": "CYP736A2",
        "role": "Divergent chemistry control (oxime metabolism; Lotus genome locus pending UniProtKB deposit)",
        "reference": "Takos et al. 2011, Plant J. 68:273-286",
    },
    {
        "seed_id": "CYP93C2_Glycyrrhiza",
        "source": "uniprot",
        "accession": "Q9SXS3",
        "species": "Glycyrrhiza echinata",
        "cyp_family": "CYP93C2",
        "role": "Functional convergence control (legume isoflavone synthase, Swiss-Prot reviewed)",
        "reference": "Akashi et al. 1999 (UniProt Q9SXS3)",
    },
    {
        "seed_id": "MtCYP93C20_8E83",
        "source": "uniprot",
        "accession": "A0A072UMR6",
        "species": "Medicago truncatula",
        "cyp_family": "CYP93C20",
        "role": "Experimental structure seed (PDB 8E83 SIFTS UniProt mapping)",
        "reference": "PDB 8E83 / UniProt A0A072UMR6",
    },
    {
        "seed_id": "MtCYP93C_IFS1",
        "source": "uniprot",
        "accession": "Q49BZ0",
        "species": "Medicago truncatula",
        "cyp_family": "CYP93C",
        "role": "Experimental structure seed (PDB 8E83 _struct_ref UNP accession, IFS1)",
        "reference": "PDB 8E83 / UniProt Q49BZ0",
    },
    {
        "seed_id": "TaCYP71F53",
        "source": "pending_external",
        "accession": "TraesCS5D (TaCYP71F53)",
        "species": "Triticum aestivum",
        "cyp_family": "CYP71F53",
        "role": "Functional convergence control (wheat isoflavone synthase; pending verified sequence deposit)",
        "reference": "Polturak et al. / wheat chr 5D triticein cluster",
    },
    {
        "seed_id": "CtF6H_CYP706S4",
        "source": "pending_external",
        "accession": "CtAH11T0228700.1",
        "species": "Carthamus tinctorius",
        "cyp_family": "CYP706S4",
        "role": "Same-substrate control (flavanone 6-hydroxylase / CtCYP296; safflower genome locus pending UniProtKB deposit)",
        "reference": "Safflower HSYA pathway (CtAH11T0228700.1; replaces misassigned ANS A0A1B0NUI6)",
    },
]


def fetch_fasta_seq(source: str, accession: str) -> str:
    if source == "uniprot":
        url = f"https://rest.uniprot.org/uniprotkb/{accession}.fasta"
    elif source == "ncbi_protein":
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id={accession}&rettype=fasta&retmode=text"
        time.sleep(0.4)
    else:
        return ""
    req = urllib.request.Request(url, headers={"User-Agent": "cyp736d-landscape/1.0"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        text = resp.read().decode("utf-8")
    lines = [ln.strip() for ln in text.splitlines() if ln.strip() and not ln.startswith(">")]
    seq = "".join(lines)
    if not seq:
        raise ValueError(f"Empty FASTA sequence returned for {source}:{accession}")
    return seq


def validate_p450(seq: str) -> Dict:
    m_heme = HEME_RE.search(seq)
    m_exxr = EXXR_RE.search(seq[280:440]) if len(seq) > 300 else None
    m_hinge = PRO_HINGE_RE.search(seq[:80])
    length_ok = 450 <= len(seq) <= 560
    passed = bool(m_heme and m_exxr and m_hinge and length_ok)
    return {
        "length": len(seq),
        "heme_motif": m_heme.group(0) if m_heme else "",
        "pre_heme_res": m_heme.group(1) if m_heme else "",
        "has_exxr": bool(m_exxr),
        "has_pro_hinge": bool(m_hinge),
        "validation_passed": passed,
    }


def wrap_fasta(header: str, seq: str, width: int = 60) -> str:
    lines = [f">{header}"] + [seq[i : i + width] for i in range(0, len(seq), width)]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description="Fetch and validate MIN-R01 functional seed panel.")
    parser.add_argument("--out-dir", type=pathlib.Path, default=HERE)
    args = parser.parse_args()

    seen_seqs: Dict[str, str] = {}
    fasta_blocks: List[str] = []
    manifest_rows: List[Dict] = []

    for spec in SEED_SPECS:
        row = dict(spec)
        if spec["source"] == "pending_external":
            row.update({
                "status": "pending_external_deposit",
                "length": "",
                "heme_motif": "",
                "pre_heme_res": "",
                "has_exxr": "",
                "has_pro_hinge": "",
            })
            manifest_rows.append(row)
            print(f"[PENDING] {spec['seed_id']} ({spec['accession']}) - {spec['species']}")
            continue

        seq = fetch_fasta_seq(spec["source"], spec["accession"])
        val = validate_p450(seq)
        if not val["validation_passed"]:
            raise RuntimeError(f"P450 validation gate FAILED for {spec['seed_id']} ({spec['accession']}): {val}")
        if seq in seen_seqs:
            print(f"[DEDUP] Skipping {spec['seed_id']} (100% identical to {seen_seqs[seq]})")
            continue
        seen_seqs[seq] = spec["seed_id"]
        header = f"{spec['seed_id']}|{spec['accession']}|{spec['cyp_family']} [{spec['species']}]"
        fasta_blocks.append(wrap_fasta(header, seq))
        row.update({
            "status": "verified_in_fasta",
            "length": val["length"],
            "heme_motif": val["heme_motif"],
            "pre_heme_res": val["pre_heme_res"],
            "has_exxr": val["has_exxr"],
            "has_pro_hinge": val["has_pro_hinge"],
        })
        manifest_rows.append(row)
        print(f"[VERIFIED] {spec['seed_id']} ({spec['accession']}) | len={val['length']} | motif={val['heme_motif']}")

    out_fasta = args.out_dir / "min_r01_curated_seeds.fasta"
    out_manifest = args.out_dir / "min_r01_seed_manifest.csv"
    out_fasta.write_text("\n".join(fasta_blocks) + "\n", encoding="utf-8", newline="\n")

    fieldnames = [
        "seed_id", "status", "source", "accession", "species", "cyp_family",
        "length", "heme_motif", "pre_heme_res", "has_exxr", "has_pro_hinge",
        "role", "reference",
    ]
    with out_manifest.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        w.writeheader()
        w.writerows(manifest_rows)

    print(f"Wrote: {out_fasta} ({len(fasta_blocks)} validated P450 sequences)")
    print(f"Wrote: {out_manifest} ({len(manifest_rows)} manifest entries)")


if __name__ == "__main__":
    main()
