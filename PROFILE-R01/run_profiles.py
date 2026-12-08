#!/usr/bin/env python3
"""Reproducible fixed-profile and iterative searches on an explicit protein FASTA."""
import argparse
import csv
import hashlib
import json
import re
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ANCHOR = ROOT / "MIN-R02/bcifs_wyv92565.fasta"
MIXED = ROOT / "MIN-R01/min_r01_curated_seeds.fasta"
CONTROL_PREFIX = "CYP736A"

def read_fasta(path):
    records = []
    name, parts = None, []
    def save():
        if name is None:
            return
        seq = "".join(parts).upper().rstrip("*")
        if not seq or not re.fullmatch("[ACDEFGHIKLMNPQRSTVWYBXZJUO]+", seq):
            raise ValueError(f"invalid ungapped protein sequence: {name}")
        records.append((name, seq))
    with path.open(encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                save()
                name = line[1:].split()[0]
                parts = []
            elif line:
                if name is None:
                    raise ValueError(f"sequence before header: {path}")
                parts.append(line)
    save()
    if not records or len({r[0] for r in records}) != len(records):
        raise ValueError(f"empty FASTA or duplicate IDs: {path}")
    return records

def dedup(records):
    seen, aliases = {}, {}
    for name, seq in records:
        key = hashlib.sha256(seq.encode()).hexdigest()
        if key not in seen:
            seen[key] = (name, seq)
            aliases[name] = []
        aliases[seen[key][0]].append(name)
    return list(seen.values()), aliases

def write_fasta(path, records):
    with path.open("w", encoding="utf-8", newline="\n") as f:
        for name, seq in records:
            f.write(f">{name}\n{seq}\n")

def file_sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

def default_controls():
    return [(name, seq) for name, seq in read_fasta(MIXED)
            if name.split("|")[0].startswith(CONTROL_PREFIX)]

def prepare_seeds(d, non_d, anchor):
    if anchor[1] not in {seq for _, seq in d}:
        raise ValueError("D seed set must contain the exact repository anchor sequence")
    if set(seq for _, seq in d) & set(seq for _, seq in non_d):
        raise ValueError("identical sequence in D and non-D training sets")
    # Ensure the anchor is the master / first row for iterative methods.
    d = sorted(d, key=lambda r: r[1] != anchor[1])
    d, da = dedup(d)
    non_d, na = dedup(non_d)
    if len(non_d) < 2:
        raise ValueError("at least two distinct non-D controls required")
    # Stable namespace avoids ID collisions across input seed files.
    d = [(f"D_{i:04d}", seq) for i, (_, seq) in enumerate(d, 1)]
    non_d = [(f"N_{i:04d}", seq) for i, (_, seq) in enumerate(non_d, 1)]
    aliases = dict(zip([r[0] for r in d], da.values()))
    aliases.update(zip([r[0] for r in non_d], na.values()))
    return d, non_d, aliases

def parse_tbl(path):
    scores = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) < 18:
            raise ValueError(f"malformed HMMER tblout row: {line}")
        # hmmsearch sequence table: target, accession, query, accession, E, bits...
        name = fields[0]
        if name in scores:
            raise ValueError(f"duplicate target in single-profile table: {name}")
        scores[name] = (float(fields[4]), float(fields[5]))
    return scores

def compare_scores(path, records, tables):
    maps = {label: parse_tbl(p) for label, p in tables.items()}
    known = {name for name, _ in records}
    if any(set(scores) - known for scores in maps.values()):
        raise ValueError("unexpected target identifier in search table")
    with path.open("w", encoding="utf-8", newline="\n") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["target", "length", "D_evalue", "D_bits",
                         "nonD_evalue", "nonD_bits", "family_evalue", "family_bits",
                         "D_minus_nonD_bits_diagnostic"])
        for name, seq in records:
            d = maps["D"].get(name, ("", ""))
            n = maps["nonD"].get(name, ("", ""))
            fam = maps["family"].get(name, ("", ""))
            delta = round(d[1] - n[1], 1) if d[1] != "" and n[1] != "" else ""
            writer.writerow([name, len(seq), *d, *n, *fam, delta])

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--targets", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--d-seeds", type=Path)
    p.add_argument("--non-d-seeds", type=Path)
    p.add_argument("--threads", default=16, type=int)
    p.add_argument("--iterations", default=3, type=int)
    p.add_argument("--fixed-only", action="store_true")
    a = p.parse_args()
    if a.threads < 1 or a.iterations < 1:
        p.error("threads and iterations must be positive")
    tools = ["mafft", "hmmbuild", "hmmsearch"]
    if not a.fixed_only:
        tools += ["makeblastdb", "psiblast", "jackhmmer"]
    missing = [t for t in tools if not shutil.which(t)]
    if missing:
        p.error("missing tools: " + ", ".join(missing))
    targets_path = a.targets.resolve()
    targets = read_fasta(targets_path)
    anchor_recs = read_fasta(ANCHOR)
    if len(anchor_recs) != 1:
        raise ValueError(f"expected single anchor sequence in {ANCHOR}, found {len(anchor_recs)}")
    anchor = anchor_recs[0]
    d_raw = read_fasta(a.d_seeds) if a.d_seeds else [anchor]
    n_raw = read_fasta(a.non_d_seeds) if a.non_d_seeds else default_controls()
    d, n, aliases = prepare_seeds(d_raw, n_raw, anchor)
    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    manifest = {"status": "running", "inputs": {},
                "D_unique": len(d), "nonD_unique": len(n),
                "D_model_mode": "singleton" if len(d) == 1 else "curated_multiseed_unvalidated",
                "jackhmmer_mode": "single_anchor_only",
                "nonD_panel": "user_supplied" if a.non_d_seeds else "CYP736A_only",
                "target_count": len(targets), "commands": [], "versions": {},
                "threads": a.threads, "iterations": a.iterations,
                "fixed_only": a.fixed_only}
    for path in [targets_path, ANCHOR, a.d_seeds or ANCHOR, a.non_d_seeds or MIXED]:
        manifest["inputs"][str(path.resolve())] = file_sha(path)
    def flush():
        (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8", newline="\n")
    def run(args, log):
        args = list(map(str, args))
        entry = {"argv": args, "log": log}
        manifest["commands"].append(entry)
        flush()
        with (out / log).open("wb") as stdout, (out / (log + ".stderr")).open("wb") as stderr:
            r = subprocess.run(args, cwd=out, stdout=stdout, stderr=stderr, check=False)
        entry["exit_code"] = r.returncode
        flush()
        r.check_returncode()
    try:
        for tool in tools:
            flag = "--version" if tool == "mafft" else "-version" if tool in {"makeblastdb", "psiblast"} else "-h"
            v = subprocess.run([tool, flag], capture_output=True, text=True, encoding="utf-8", errors="replace", check=False)
            manifest["versions"][tool] = (v.stdout + v.stderr).splitlines()[:5]
        flush()
        (out / "seed_aliases.json").write_text(json.dumps(aliases, indent=2) + "\n", encoding="utf-8", newline="\n")
        write_fasta(out / "anchor.faa", [d[0]])
        write_fasta(out / "training_refs.faa", d + n)
        # BLAST and HMMER use first-token target IDs; normalize for consistent reporting.
        # Full target metadata and original identifiers remain in the input FASTA.
        write_fasta(out / "targets.faa", targets)
        for label, seed in [("D", d), ("nonD", n), ("family", d + n)]:
            write_fasta(out / f"{label}.faa", seed)
            if len(seed) == 1:
                shutil.copyfile(out / f"{label}.faa", out / f"{label}.aln.faa")
            else:
                run(["mafft", "--localpair", "--maxiterate", "1000", "--thread", a.threads,
                     f"{label}.faa"], f"{label}.aln.faa")
            run(["hmmbuild", "--amino", "-n", label, f"{label}.hmm",
                 f"{label}.aln.faa"], f"{label}.build.log")
            for dataset in ["targets", "training_refs"]:
                prefix = f"{label}.{dataset}"
                run(["hmmsearch", "--cpu", a.threads, "-E", "1e-3", "--domE", "1e-3",
                     "--tblout", prefix + ".tbl", "--domtblout", prefix + ".domtbl",
                     f"{label}.hmm", f"{dataset}.faa"], prefix + ".log")
        for dataset, records in [("targets", targets), ("training_refs", d + n)]:
            compare_scores(out / f"{dataset}.scores.tsv", records,
                           {label: out / f"{label}.{dataset}.tbl" for label in ["D", "nonD", "family"]})
        if not a.fixed_only:
            run(["makeblastdb", "-in", "targets.faa", "-dbtype", "prot", "-out", "targets_db"], "makeblastdb.log")
            start = ["-query", "anchor.faa"] if len(d) == 1 else ["-in_msa", "D.aln.faa", "-msa_master_idx", "1"]
            run(["psiblast", *start, "-db", "targets_db", "-num_iterations", a.iterations,
                 "-inclusion_ethresh", "1e-5", "-evalue", "1e-3", "-num_threads", a.threads,
                 "-save_each_pssm", "-out_ascii_pssm", "D.pssm", "-outfmt", "5",
                 "-out", "psiblast.xml"], "psiblast.log")
            run(["jackhmmer", "-N", a.iterations, "--cpu", a.threads, "-E", "1e-3",
                 "--incE", "1e-5", "--incdomE", "1e-5", "--chkhmm", "jack",
                 "--chkali", "jack", "--tblout", "jack.final.tbl", "--domtblout", "jack.final.domtbl",
                 "anchor.faa", "targets.faa"], "jackhmmer.log")
        manifest["status"] = "completed"
    except BaseException:
        manifest["status"] = "failed"
        raise
    finally:
        flush()

if __name__ == "__main__":
    main()
