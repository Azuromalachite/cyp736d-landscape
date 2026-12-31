#!/usr/bin/env python3
"""Offline provenance, sequence-QC, and taxonomic-sampling audit for the 261-taxon Phase V ML panel.

Reconciles every sequence in ``PHASE-V/ml_expanded/expanded_combined.fasta`` against
committed repository source manifests and FASTAs (stdlib-only, deterministic LF output).
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
REPO_DEFAULT = HERE.parent
sys.path.insert(0, str(REPO_DEFAULT / "src"))

from cyp_landscape.provenance import (  # noqa: E402
    label_diversity,
    sha256_file,
    write_json_lf,
)
from cyp_landscape.sequence import read_fasta, sequence_sha256  # noqa: E402

SOURCE_FILES = (
    "PHASE-V/ml_expanded/expanded_combined.fasta",
    "PHASE-V/cyp736_neighborhood.fasta",
    "PHASE-V/neighborhood_manifest.tsv",
    "PHASE-V/reference_retrieval_manifest.json",
    "PHASE-V/reference-targets.tsv",
    "ORTH-3WAY/results/asparagales_cyp736d_landmarks.tsv",
    "MIN-R02/genome_pilot/iris_tsa_cyp736_candidates_msa.tsv",
    "MIN-R02/genome_pilot/wave2_iridaceae_wgs/iridaceae_wgs_cyp736_candidates.faa",
    "MIN-R02/genome_pilot/wave2_iridaceae_wgs/iridaceae_wgs_cyp736_candidates.tsv",
)

SEQUENCE_QC_FLAGS = frozenset({
    "len_lt_450",
    "frameshift_source",
    "internal_stop_source",
    "tsa_partial",
    "processing_offset_35_dispute",
})

TSV_COLUMNS = (
    "panel_index",
    "seq_id",
    "cohort",
    "in_neighborhood_219",
    "source_file",
    "source_accession",
    "organism",
    "genus",
    "source_label",
    "aa_len",
    "source_aa_len",
    "seq_sha256",
    "source_sha256_recorded",
    "verification_mode",
    "verified_exact",
    "offset_aa",
    "qc_flags",
    "notes",
)


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _read_fasta_alpha_clean(path: Path) -> dict[str, str]:
    """Read a FASTA file keeping first header token and stripping non-alpha chars."""
    records: dict[str, str] = {}
    cur: str | None = None
    parts: list[str] = []
    with path.open(encoding="utf-8") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur is not None:
                    records[cur] = re.sub(r"[^A-Za-z]", "", "".join(parts).upper())
                cur = line[1:].split()[0]
                parts = []
            else:
                if cur is None:
                    raise ValueError(f"sequence data before FASTA header: {path}")
                parts.append(line)
    if cur is not None:
        records[cur] = re.sub(r"[^A-Za-z]", "", "".join(parts).upper())
    return records


def _find_suffix_offset(seq: str, expected_sha12: str) -> int | None:
    for offset in range(1, len(seq)):
        if sequence_sha256(seq[offset:])[:12] == expected_sha12:
            return offset
    return None


def _genus_of(organism: str) -> str:
    tokens = organism.strip().split()
    if not tokens:
        raise ValueError(f"cannot extract genus from empty organism string: {organism!r}")
    return tokens[0]


def _write_tsv_lf(path: Path, columns: tuple[str, ...], rows: list[dict[str, Any]]) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(columns)]
    for row in rows:
        vals: list[str] = []
        for col in columns:
            val = str(row[col])
            if "\t" in val or "\n" in val or "\r" in val:
                raise ValueError(f"illegal control character in column {col!r}: {val!r}")
            vals.append(val)
        lines.append("\t".join(vals))
    raw = ("\n".join(lines) + "\n").encode("utf-8")
    path.write_bytes(raw)
    return sha256_file(path)


def audit_expanded_panel(repo_root: Path) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Reconcile all 261 sequences in ``expanded_combined.fasta`` against committed sources."""
    input_digests = {rel: sha256_file(repo_root / rel) for rel in SOURCE_FILES}

    expanded_records = read_fasta(repo_root / "PHASE-V/ml_expanded/expanded_combined.fasta")
    neighborhood_records = dict(read_fasta(repo_root / "PHASE-V/cyp736_neighborhood.fasta"))

    nb_manifest_rows = _read_tsv(repo_root / "PHASE-V/neighborhood_manifest.tsv")
    nb_retained = {r["accession"]: r for r in nb_manifest_rows if r["status"] == "retained"}
    if set(nb_retained.keys()) != set(neighborhood_records.keys()):
        raise ValueError("neighborhood_manifest.tsv retained accessions do not match cyp736_neighborhood.fasta")

    ref_manifest = json.loads(
        (repo_root / "PHASE-V/reference_retrieval_manifest.json").read_text(encoding="utf-8")
    )
    ref_by_acc = {r["accession"]: r for r in ref_manifest}
    ref_targets = {r["accession"]: r for r in _read_tsv(repo_root / "PHASE-V/reference-targets.tsv")}

    orth_by_acc = {
        r["accession"]: r
        for r in _read_tsv(repo_root / "ORTH-3WAY/results/asparagales_cyp736d_landmarks.tsv")
    }

    tsa_by_acc: dict[str, list[dict[str, str]]] = {}
    for row in _read_tsv(repo_root / "MIN-R02/genome_pilot/iris_tsa_cyp736_candidates_msa.tsv"):
        tsa_by_acc.setdefault(row["transcript_acc"], []).append(row)

    w2_faa = _read_fasta_alpha_clean(
        repo_root / "MIN-R02/genome_pilot/wave2_iridaceae_wgs/iridaceae_wgs_cyp736_candidates.faa"
    )
    w2_tsv = {
        r["locus_id"]: r
        for r in _read_tsv(
            repo_root / "MIN-R02/genome_pilot/wave2_iridaceae_wgs/iridaceae_wgs_cyp736_candidates.tsv"
        )
    }

    out_rows: list[dict[str, Any]] = []
    dispute_details: list[dict[str, Any]] = []
    synonym_details: list[dict[str, Any]] = []

    for idx, (seq_id, seq) in enumerate(expanded_records, 1):
        aa_len = len(seq)
        sha = sequence_sha256(seq)
        sha12 = sha[:12]
        flags: list[str] = []
        notes_parts: list[str] = []

        # Symmetric length QC applied to EVERY row (neighborhood + additions)
        if aa_len < 450:
            flags.append("len_lt_450")

        offset_aa = 0
        verified_exact = 1

        if seq_id in neighborhood_records:
            nb_seq = neighborhood_records[seq_id]
            nb_sha = sequence_sha256(nb_seq)
            if nb_sha != sha:
                raise ValueError(f"neighborhood sequence mismatch for {seq_id}")
            meta = nb_retained[seq_id]
            cohort = "neighborhood"
            in_nb = 1
            source_file = "PHASE-V/cyp736_neighborhood.fasta"
            source_accession = seq_id
            organism = meta["organism"]
            source_label = meta["source_label"]
            source_aa_len = int(meta["length"])
            if source_aa_len != aa_len:
                raise ValueError(f"neighborhood length mismatch for {seq_id}: {source_aa_len} != {aa_len}")
            source_sha_recorded = nb_sha
            verification_mode = "exact_sha256"
            if seq_id in ref_by_acc:
                ref_sha = ref_by_acc[seq_id].get("sha256")
                if ref_sha != sha:
                    raise ValueError(f"reference cross-check SHA mismatch for neighborhood seed {seq_id}")
                notes_parts.append("also_verified_in_reference_retrieval_manifest")

        elif seq_id in ref_by_acc:
            meta = ref_by_acc[seq_id]
            tmeta = ref_targets.get(seq_id, {})
            if meta.get("status") != "retrieved_verified_header_organism":
                raise ValueError(f"unverified reference status for {seq_id}: {meta.get('status')}")
            ref_sha = meta["sha256"]
            if ref_sha != sha:
                raise ValueError(f"reference SHA-256 mismatch for {seq_id}: {ref_sha} != {sha}")
            cohort = "reference"
            in_nb = 0
            source_file = "PHASE-V/reference_retrieval_manifest.json"
            source_accession = seq_id
            organism = meta.get("matched_organism_term") or meta["expected_organism"]
            source_label = meta["source_label"]
            source_aa_len = int(meta["length"])
            if source_aa_len != aa_len:
                raise ValueError(f"reference length mismatch for {seq_id}: {source_aa_len} != {aa_len}")
            source_sha_recorded = ref_sha
            verification_mode = "exact_sha256"

            expected_org = tmeta.get("expected_organism", meta.get("expected_organism", ""))
            if "|" in expected_org:
                if "Pisum sativum" in expected_org and "Lathyrus oleraceus" in expected_org:
                    flags.append("taxonomy_synonym_pisum_lathyrus")
                    notes_parts.append(
                        f"ncbi_accepted_synonym={organism};reference_targets_expected={expected_org}"
                    )
                    synonym_details.append({
                        "seq_id": seq_id,
                        "source_label": source_label,
                        "matched_organism_term": organism,
                        "reference_targets_expected_organism": expected_org,
                        "header": meta.get("header", ""),
                    })
                else:
                    raise ValueError(f"unexpected multi-organism expected field for {seq_id}: {expected_org}")

        elif seq_id in orth_by_acc:
            meta = orth_by_acc[seq_id]
            rec_sha12 = meta["sha256_12"]
            if rec_sha12 != sha12:
                raise ValueError(f"ORTH-3WAY sha256_12 mismatch for {seq_id}: {rec_sha12} != {sha12}")
            cohort = "orth_3way_asparagus"
            in_nb = 0
            source_file = "ORTH-3WAY/results/asparagales_cyp736d_landmarks.tsv"
            source_accession = seq_id
            organism = meta["organism"]
            source_label = meta["label"]
            source_aa_len = int(meta["length"])
            if source_aa_len != aa_len:
                raise ValueError(f"ORTH-3WAY length mismatch for {seq_id}: {source_aa_len} != {aa_len}")
            source_sha_recorded = rec_sha12
            verification_mode = "exact_sha256_12"

        elif seq_id.startswith("TSA_") and seq_id.removeprefix("TSA_") in tsa_by_acc:
            acc = seq_id.removeprefix("TSA_")
            candidates = tsa_by_acc[acc]
            if len(candidates) != 1:
                raise ValueError(f"ambiguous TSA manifest match for {seq_id}: {len(candidates)} rows")
            meta = candidates[0]
            cohort = "iris_tsa"
            in_nb = 0
            source_file = "MIN-R02/genome_pilot/iris_tsa_cyp736_candidates_msa.tsv"
            source_accession = acc
            organism = meta["species"]
            source_label = f"{meta['tsa_project']}_TSA"
            source_aa_len = int(meta["aa_len"])
            rec_sha12 = meta["seq_sha256_12"]
            source_sha_recorded = rec_sha12

            if meta["partial_flag"] == "1":
                flags.append("tsa_partial")
            if meta["frameshift_multi_orf_flag"] == "1":
                flags.append("frameshift_source")

            if rec_sha12 == sha12 and source_aa_len == aa_len:
                verification_mode = "exact_sha256_12"
            else:
                found_offset = _find_suffix_offset(seq, rec_sha12)
                if found_offset is None or len(seq) - found_offset != source_aa_len:
                    raise ValueError(
                        f"unreconciled TSA mismatch for {seq_id}: panel len={aa_len} sha12={sha12}, "
                        f"manifest len={source_aa_len} sha12={rec_sha12}"
                    )
                offset_aa = found_offset
                verified_exact = 0
                verification_mode = f"suffix_offset_{offset_aa}_sha256_12_match"
                if offset_aa == 35:
                    flags.append("processing_offset_35_dispute")
                else:
                    flags.append(f"processing_offset_{offset_aa}_dispute")
                prefix_aa = seq[:offset_aa]
                suffix_start = seq[offset_aa : offset_aa + 10]
                notes_parts.append(
                    f"panel_len={aa_len}_vs_manifest_len={source_aa_len};"
                    f"suffix_from_0based_{offset_aa}_matches_seq_sha256_12={rec_sha12};"
                    f"n_term_prefix={prefix_aa};trimmed_start={suffix_start}"
                )
                dispute_details.append({
                    "seq_id": seq_id,
                    "source_accession": acc,
                    "organism": organism,
                    "panel_aa_len": aa_len,
                    "source_manifest_aa_len": source_aa_len,
                    "offset_aa": offset_aa,
                    "panel_sha256": sha,
                    "panel_sha256_12": sha12,
                    "suffix_sha256": sequence_sha256(seq[offset_aa:]),
                    "suffix_sha256_12": sequence_sha256(seq[offset_aa:])[:12],
                    "source_manifest_seq_sha256_12": rec_sha12,
                    "source_manifest_raw_orf_sha256_12": meta["raw_orf_sha256_12"],
                    "n_terminal_prefix_aa": prefix_aa,
                    "trimmed_start_aa": suffix_start,
                })

        else:
            matched_lid = None
            for lid in sorted(w2_tsv.keys()):
                if seq_id == lid or seq_id.startswith(lid + "_"):
                    matched_lid = lid
                    break
            if matched_lid is None:
                raise ValueError(f"unresolved sequence in expanded_combined.fasta: {seq_id}")
            meta = w2_tsv[matched_lid]
            w2_seq = w2_faa[matched_lid]
            w2_sha = sequence_sha256(w2_seq)
            if w2_sha != sha:
                raise ValueError(f"Wave 2 WGS SHA-256 mismatch for {seq_id} ({matched_lid})")
            cohort = "wave2_iridaceae_wgs"
            in_nb = 0
            source_file = "MIN-R02/genome_pilot/wave2_iridaceae_wgs/iridaceae_wgs_cyp736_candidates.faa"
            source_accession = matched_lid
            organism = meta["organism"]
            source_label = meta["clade"]
            source_aa_len = int(meta["aa_len"])
            if source_aa_len != aa_len:
                raise ValueError(f"Wave 2 length mismatch for {seq_id}: {source_aa_len} != {aa_len}")
            source_sha_recorded = w2_sha
            verification_mode = "exact_sha256"
            if int(meta["frameshifts"]) > 0:
                flags.append("frameshift_source")
                notes_parts.append(f"miniprot_frameshifts={meta['frameshifts']}")
            if int(meta["stops"]) > 0:
                flags.append("internal_stop_source")
                notes_parts.append(f"miniprot_stops={meta['stops']}")

        sorted_flags = sorted(set(flags))
        out_rows.append({
            "panel_index": idx,
            "seq_id": seq_id,
            "cohort": cohort,
            "in_neighborhood_219": in_nb,
            "source_file": source_file,
            "source_accession": source_accession,
            "organism": organism,
            "genus": _genus_of(organism),
            "source_label": source_label,
            "aa_len": aa_len,
            "source_aa_len": source_aa_len,
            "seq_sha256": sha,
            "source_sha256_recorded": source_sha_recorded,
            "verification_mode": verification_mode,
            "verified_exact": verified_exact,
            "offset_aa": offset_aa,
            "qc_flags": ";".join(sorted_flags) if sorted_flags else "none",
            "notes": ";".join(notes_parts) if notes_parts else "none",
        })

    # Cohort & verification summaries
    cohort_counts = dict(sorted(Counter(r["cohort"] for r in out_rows).items()))
    verification_counts = dict(sorted(Counter(r["verification_mode"] for r in out_rows).items()))

    flag_counter: Counter[str] = Counter()
    flag_ids: dict[str, list[str]] = {}
    len_lt_450_by_cohort: dict[str, int] = {"neighborhood_219": 0, "additions_42": 0}
    for r in out_rows:
        r_flags = [] if r["qc_flags"] == "none" else r["qc_flags"].split(";")
        for fl in r_flags:
            flag_counter[fl] += 1
            flag_ids.setdefault(fl, []).append(r["seq_id"])
            if fl == "len_lt_450":
                bucket = "neighborhood_219" if r["in_neighborhood_219"] == 1 else "additions_42"
                len_lt_450_by_cohort[bucket] += 1

    # Diversity slices
    nb_rows = [r for r in out_rows if r["in_neighborhood_219"] == 1]
    add_rows = [r for r in out_rows if r["in_neighborhood_219"] == 0]
    non_disputed_rows = [
        r for r in out_rows if "processing_offset_35_dispute" not in r["qc_flags"].split(";")
    ]
    len_ge_450_rows = [r for r in out_rows if r["aa_len"] >= 450]
    clean_seq_qc_rows = [
        r
        for r in out_rows
        if r["qc_flags"] == "none" or not (set(r["qc_flags"].split(";")) & SEQUENCE_QC_FLAGS)
    ]
    zero_flag_rows = [r for r in out_rows if r["qc_flags"] == "none"]
    excl_synonym_rows = [
        r for r in out_rows if "taxonomy_synonym_pisum_lathyrus" not in r["qc_flags"].split(";")
    ]

    # Pisum/Lathyrus synonym sensitivity on the full 261-taxon panel
    genera_raw = [r["genus"] for r in out_rows]
    genera_pisum_relabeled = [
        "Pisum" if (r["seq_id"] == "AAG44132.1" and r["genus"] == "Lathyrus") else r["genus"]
        for r in out_rows
    ]
    organisms_raw = [r["organism"] for r in out_rows]
    organisms_pisum_relabeled = [
        "Pisum sativum" if r["seq_id"] == "AAG44132.1" else r["organism"]
        for r in out_rows
    ]

    pisum_count_other = sum(1 for r in out_rows if r["seq_id"] != "AAG44132.1" and r["genus"] == "Pisum")
    lathyrus_count_other = sum(
        1 for r in out_rows if r["seq_id"] != "AAG44132.1" and r["genus"] == "Lathyrus"
    )

    summary: dict[str, Any] = {
        "schema_version": 1,
        "audit_target": "PHASE-V/ml_expanded/expanded_combined.fasta",
        "input_files_sha256": input_digests,
        "panel_counts": {
            "total": len(out_rows),
            "neighborhood_219": len(nb_rows),
            "additions_42": len(add_rows),
            "unique_sequences": len({r["seq_sha256"] for r in out_rows}),
            "by_cohort": cohort_counts,
            "by_verification_mode": verification_counts,
            "verified_exact_count": sum(r["verified_exact"] for r in out_rows),
            "disputed_count": sum(1 - r["verified_exact"] for r in out_rows),
            "unresolved_count": 0,
        },
        "length_summary": {
            "all_261_min_aa": min(r["aa_len"] for r in out_rows),
            "all_261_max_aa": max(r["aa_len"] for r in out_rows),
            "neighborhood_219_min_aa": min(r["aa_len"] for r in nb_rows),
            "neighborhood_219_max_aa": max(r["aa_len"] for r in nb_rows),
            "additions_42_min_aa": min(r["aa_len"] for r in add_rows),
            "additions_42_max_aa": max(r["aa_len"] for r in add_rows),
            "len_lt_450_symmetric_check": {
                "total": flag_counter.get("len_lt_450", 0),
                "neighborhood_219": len_lt_450_by_cohort["neighborhood_219"],
                "additions_42": len_lt_450_by_cohort["additions_42"],
                "seq_ids": flag_ids.get("len_lt_450", []),
            },
        },
        "qc_flags": {
            "counts": dict(sorted(flag_counter.items())),
            "seq_ids_by_flag": {k: flag_ids[k] for k in sorted(flag_ids.keys())},
            "rows_with_any_sequence_qc_flag": len(out_rows) - len(clean_seq_qc_rows),
            "rows_with_any_flag": len(out_rows) - len(zero_flag_rows),
        },
        "processing_disputes": dispute_details,
        "taxonomy_synonym_sensitivity": {
            "flagged_records": synonym_details,
            "other_pisum_rows_in_panel": pisum_count_other,
            "other_lathyrus_rows_in_panel": lathyrus_count_other,
            "raw_distinct_genera_261": len(set(genera_raw)),
            "relabeled_pisum_distinct_genera_261": len(set(genera_pisum_relabeled)),
            "excluding_synonym_row_distinct_genera_260": len({r["genus"] for r in excl_synonym_rows}),
            "len_ge_450_distinct_genera_257": len({r["genus"] for r in len_ge_450_rows}),
            "clean_sequence_qc_distinct_genera_254": len({r["genus"] for r in clean_seq_qc_rows}),
            "zero_flags_distinct_genera_253": len({r["genus"] for r in zero_flag_rows}),
            "genera_dropped_by_len_ge_450": sorted(
                set(genera_raw) - {r["genus"] for r in len_ge_450_rows}
            ),
            "genera_dropped_by_clean_sequence_qc": sorted(
                set(genera_raw) - {r["genus"] for r in clean_seq_qc_rows}
            ),
            "note": (
                "AAG44132.1 is the sole Pisum/Lathyrus record in the 261-taxon panel "
                "(0 other Pisum, 0 other Lathyrus). Relabeling Lathyrus oleraceus to "
                "Pisum sativum preserves 60 genera and identical diversity metrics; "
                "excluding AAG44132.1 yields 59 genera (n=260), and applying the symmetric "
                "len>=450 or clean-sequence-QC filter removes both short Tigridia tuitensis "
                "loci (209 aa, 206 aa), reducing distinct genera from 60 to 59."
            ),
        },
        "diversity": {
            "neighborhood_219_genus": label_diversity([r["genus"] for r in nb_rows]),
            "neighborhood_219_organism": label_diversity([r["organism"] for r in nb_rows]),
            "expanded_261_genus_raw": label_diversity(genera_raw),
            "expanded_261_genus_pisum_relabeled": label_diversity(genera_pisum_relabeled),
            "expanded_261_organism_raw": label_diversity(organisms_raw),
            "expanded_261_organism_pisum_relabeled": label_diversity(organisms_pisum_relabeled),
            "expanded_260_excluding_synonym_row_genus": label_diversity(
                [r["genus"] for r in excl_synonym_rows]
            ),
            "expanded_260_non_disputed_genus": label_diversity(
                [r["genus"] for r in non_disputed_rows]
            ),
            "expanded_257_len_ge_450_genus": label_diversity(
                [r["genus"] for r in len_ge_450_rows]
            ),
            "expanded_254_clean_sequence_qc_genus": label_diversity(
                [r["genus"] for r in clean_seq_qc_rows]
            ),
            "expanded_253_zero_flags_genus": label_diversity(
                [r["genus"] for r in zero_flag_rows]
            ),
        },
    }
    return out_rows, summary


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--repo-root",
        type=Path,
        default=REPO_DEFAULT,
        help="Repository root directory (default: parent of PHASE-V/).",
    )
    ap.add_argument(
        "--out-tsv",
        type=Path,
        default=None,
        help="Output TSV path (default: <repo-root>/PHASE-V/ml_expanded/expanded_panel_provenance.tsv).",
    )
    ap.add_argument(
        "--out-json",
        type=Path,
        default=None,
        help=(
            "Output JSON summary path "
            "(default: <repo-root>/PHASE-V/ml_expanded/expanded_panel_provenance_summary.json)."
        ),
    )
    return ap.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    repo_root = args.repo_root.resolve()
    out_tsv = (
        args.out_tsv
        if args.out_tsv is not None
        else repo_root / "PHASE-V" / "ml_expanded" / "expanded_panel_provenance.tsv"
    )
    out_json = (
        args.out_json
        if args.out_json is not None
        else repo_root / "PHASE-V" / "ml_expanded" / "expanded_panel_provenance_summary.json"
    )

    rows, summary = audit_expanded_panel(repo_root)
    tsv_sha = _write_tsv_lf(out_tsv, TSV_COLUMNS, rows)
    summary["output_tsv_sha256"] = tsv_sha
    json_sha = write_json_lf(out_json, summary)

    pc = summary["panel_counts"]
    print(
        f"Audited {pc['total']} sequences ({pc['neighborhood_219']} neighborhood + "
        f"{pc['additions_42']} additions; {pc['verified_exact_count']} exact, "
        f"{pc['disputed_count']} disputed, {pc['unresolved_count']} unresolved). "
        f"TSV sha256={tsv_sha[:12]} JSON sha256={json_sha[:12]}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
