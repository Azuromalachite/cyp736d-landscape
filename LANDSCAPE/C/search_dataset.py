#!/usr/bin/env python3
"""Annotation-independent BLAST retrieval on an explicit local dataset (streaming, O(1) sequence memory)."""

import argparse
import hashlib
import json
import re
import shutil
import subprocess
from pathlib import Path
from typing import Iterator, Tuple

ROOT = Path(__file__).resolve().parents[2]


def sha(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for c in iter(lambda: f.read(1048576), b""):
            h.update(c)
    return h.hexdigest()


def stream_fasta_stats(p: Path) -> Tuple[int, int]:
    """Stream a potentially multi-gigabase FASTA without buffering sequences in RAM."""
    if p.suffix.lower() == ".gz":
        raise ValueError(f"compressed FASTA not supported directly; decompress first: {p}")
    count = 0
    symbols = 0
    seen_ids = set()
    cur_id = None
    cur_len = 0
    with p.open("r", encoding="utf-8") as fh:
        for raw in fh:
            s = raw.strip()
            if not s:
                continue
            if s.startswith(">"):
                if cur_id is not None:
                    if cur_len == 0:
                        raise ValueError(f"empty sequence for record: {cur_id}")
                    count += 1
                    symbols += cur_len
                cur_id = s[1:].split()[0]
                if cur_id in seen_ids:
                    raise ValueError(f"duplicate target ID: {cur_id}")
                seen_ids.add(cur_id)
                cur_len = 0
            else:
                if cur_id is None:
                    raise ValueError(f"sequence before FASTA header in {p}")
                cur_len += len(s)
    if cur_id is not None:
        if cur_len == 0:
            raise ValueError(f"empty sequence for record: {cur_id}")
        count += 1
        symbols += cur_len
    return count, symbols


def iter_small_fasta(p: Path) -> Iterator[Tuple[str, str]]:
    rid = None
    buf = []
    with p.open("r", encoding="utf-8") as fh:
        for raw in fh:
            s = raw.strip()
            if not s:
                continue
            if s.startswith(">"):
                if rid is not None:
                    yield rid, "".join(buf).upper().rstrip("*")
                rid = s[1:].split()[0]
                buf = []
            else:
                buf.append(s)
    if rid is not None:
        yield rid, "".join(buf).upper().rstrip("*")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--target", type=Path, required=True)
    p.add_argument("--kind", choices=["protein", "nucleotide"], required=True)
    p.add_argument("--dataset", required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--max-target-seqs", type=int, default=5000, help="Bounded BLAST+ -max_target_seqs limit.")
    a = p.parse_args()

    if a.threads < 1 or a.max_target_seqs < 1:
        p.error("threads and max-target-seqs must be positive")
    tool = "blastp" if a.kind == "protein" else "tblastn"
    if not all(shutil.which(x) for x in ["makeblastdb", tool]):
        p.error("install BLAST+ (makeblastdb and " + tool + ")")

    src = ROOT / "MIN-R01/min_r01_curated_seeds.fasta"
    target = a.target.resolve()
    count, symbols = stream_fasta_stats(target)
    if not count:
        raise ValueError("empty target FASTA")

    a.out.mkdir(parents=True, exist_ok=False)
    o = a.out.resolve()
    seen = {}
    query = o / "queries.faa"
    with query.open("w", encoding="utf-8", newline="\n") as f:
        for rid, s in iter_small_fasta(src):
            if not re.search(r"[A-Z]F..G.R.C.G", s):
                continue
            if s in seen:
                seen[s].append(rid)
                continue
            seen[s] = [rid]
            f.write(f">{rid}\n{s}\n")

    fmt = "6 qseqid sseqid pident length qlen slen qstart qend sstart send sframe evalue bitscore qcovhsp"
    capped_max = min(count, a.max_target_seqs)
    cmds = [
        ["makeblastdb", "-in", str(target), "-dbtype", "prot" if a.kind == "protein" else "nucl", "-out", "target_db"],
        [tool, "-query", str(query), "-db", "target_db", "-evalue", "1e-5", "-num_threads", str(a.threads),
         "-max_target_seqs", str(capped_max), "-outfmt", fmt, "-out", "hits.tsv"],
    ]
    m = dict(
        dataset=a.dataset, kind=a.kind, target=str(target), target_sha256=sha(target),
        target_records=count, target_symbols=symbols, max_target_seqs=capped_max,
        source_seed_sha256=sha(src), query_sha256=sha(query), seed_aliases=list(seen.values()),
        commands=cmds, status="running",
    )

    def save():
        (o / "manifest.json").write_text(json.dumps(m, indent=2) + "\n", encoding="utf-8", newline="\n")

    save()
    try:
        for i, cmd in enumerate(cmds):
            with (o / f"step{i}.log").open("wb") as f:
                subprocess.run(cmd, cwd=o, stdout=f, stderr=subprocess.STDOUT, check=True)
        hit_counts = {}
        total_hsps = 0
        with (o / "hits.tsv").open(encoding="utf-8") as f:
            for line in f:
                if line.strip():
                    total_hsps += 1
                    qid = line.split("\t", 1)[0]
                    hit_counts[qid] = hit_counts.get(qid, 0) + 1
        m["hsp_count"] = total_hsps
        m["hit_cap_reached_queries"] = [q for q, c in hit_counts.items() if c >= capped_max]
        m["status"] = "searched_hits" if total_hsps else "searched_no_reported_hits"
    except BaseException:
        m["status"] = "failed"
        raise
    finally:
        save()


if __name__ == "__main__":
    main()
