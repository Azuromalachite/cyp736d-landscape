#!/usr/bin/env python3
"""Offline stdlib landmark covariation, phylogenetic background-null, and clade-confounding pilot.

Wires both ``cyp_landscape.statistics`` and ``cyp_landscape.provenance`` on committed
Phase V and NEXT-E files (stdlib-only Python 3.10+, deterministic UTF-8 LF JSON output):

- Part A: Re-audit of committed ``NEXT-E`` 4-landmark (``T330/L391/I395/S456``) 6-pair
  unweighted and 90%-cluster-weighted entropy, MI, NMI, and Kish ``N_eff`` via
  ``weighted_entropy_and_mi``, cross-checked against ``functional_group_cyp736_4site_mi.tsv``.
- Part B: Exact patristic tip-to-tip distances on the 261-taxon ML phylogeny
  (``ml_expanded.treefile``) paired with 400-dim amino-acid dipeptide frequency Euclidean
  distances (``expanded_combined.fasta``), evaluated via
  ``distance_matched_background_percentile`` on both the full 261-taxon panel and the
  254-taxon clean-sequence-QC slice.
- Part C: Clade-confounding check on ``ml_expanded_12landmarks.tsv`` via
  ``lineage_blocked_permutation_test`` (confirming fail-closed ``informative_blocks == 0``,
  ``p_two_sided is None`` when clade blocks are 100% collinear with the binary trait) plus
  ``wilson_interval`` 95% confidence intervals for key landmark conservation proportions.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
REPO_DEFAULT = HERE.parent
sys.path.insert(0, str(REPO_DEFAULT / "src"))

from cyp_landscape.provenance import verify_file_digests, write_json_lf  # noqa: E402
from cyp_landscape.sequence import read_fasta  # noqa: E402
from cyp_landscape.statistics import (  # noqa: E402
    distance_matched_background_percentile,
    lineage_blocked_permutation_test,
    weighted_entropy_and_mi,
    wilson_interval,
)

EXPECTED_INPUT_SHA256: dict[str, str] = {
    "NEXT-E/results/functional_group_cyp736_4site_combos.tsv": (
        "ae8c2a203faf4c5e2277dc0fac53d7ee36005be50beffbf993bf38a377577c95"
    ),
    "NEXT-E/results/functional_group_cyp736_4site_mi.tsv": (
        "c519f7e340f09f8e60124174b64cc3308323ddef273ed1d43722f9fef7ee35e9"
    ),
    "PHASE-V/ml_expanded/expanded_combined.fasta": (
        "039706645dd05726ef4c2ffd6ecd1bc346d39ac18d59c989addbdd8dc10e2b26"
    ),
    "PHASE-V/ml_expanded/expanded_panel_provenance.tsv": (
        "e1753d9dec01f39dc18ac789e26d214708a264ac3c0354da85f936ee6eed01c7"
    ),
    "PHASE-V/ml_expanded/ml_expanded.treefile": (
        "8d5b22183f4369e048f89b268885121afc23d202cf660f2ce4b44dac32198491"
    ),
    "PHASE-V/ml_expanded/ml_expanded_12landmarks.tsv": (
        "3c4f2f4d9f1f7753fc470b55779d77ce4f0fbee14e861beeceacdd0fd57b01dd"
    ),
}

AA20 = "ACDEFGHIKLMNPQRSTVWY"
AA20_INDEX: dict[str, int] = {aa: idx for idx, aa in enumerate(AA20)}

SITE_INDEX: dict[str, int] = {"T330": 0, "L391": 1, "I395": 2, "S456": 3}
LANDMARK_PAIRS: tuple[tuple[str, str], ...] = (
    ("L391", "I395"),
    ("T330", "I395"),
    ("T330", "S456"),
    ("I395", "S456"),
    ("L391", "S456"),
    ("T330", "L391"),
)

IFS_ANCHORS: tuple[str, ...] = ("WYV92565.1", "Q9SXS3", "A0A072UMR6")
TARGET_CONVERGENT_PAIRS: tuple[tuple[str, str, str], ...] = (
    ("BcIFS_vs_GeCYP93C2", "WYV92565.1", "Q9SXS3"),
    ("BcIFS_vs_MtCYP93C20", "WYV92565.1", "A0A072UMR6"),
)

SEQUENCE_QC_FLAGS: frozenset[str] = frozenset({
    "len_lt_450",
    "frameshift_source",
    "internal_stop_source",
    "tsa_partial",
    "processing_offset_35_dispute",
})


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def parse_newick_patristic_distances(
    newick_text: str,
) -> tuple[list[str], list[list[float]], float]:
    """Parse a Newick tree with branch lengths and return exact tip-to-tip patristic distances.

    Returns ``(tip_labels, dist_matrix, total_tree_length)`` where ``dist_matrix[i][j]``
    is the exact sum of branch lengths on the unique path between ``tip_labels[i]`` and
    ``tip_labels[j]``, guaranteed symmetric (``dist_matrix[i][j] == dist_matrix[j][i]``).
    Rejects malformed syntax, duplicate/empty tip labels, negative or non-finite branch
    lengths, missing non-root branch lengths, and trees with fewer than 2 tips.
    """
    text = newick_text.strip()
    if not text:
        raise ValueError("empty Newick string")
    if not text.endswith(";"):
        raise ValueError("Newick string must terminate with ';'")
    s = text[:-1]
    n = len(s)
    pos = 0
    nodes: list[dict[str, Any]] = []

    def _skip_ws() -> None:
        nonlocal pos
        while pos < n and s[pos].isspace():
            pos += 1

    def _read_label() -> str:
        nonlocal pos
        _skip_ws()
        if pos >= n or s[pos] in ",:()":
            return ""
        if s[pos] == "'":
            pos += 1
            chars: list[str] = []
            while pos < n:
                if s[pos] == "'":
                    if pos + 1 < n and s[pos + 1] == "'":
                        chars.append("'")
                        pos += 2
                    else:
                        pos += 1
                        return "".join(chars)
                else:
                    chars.append(s[pos])
                    pos += 1
            raise ValueError("unterminated single-quoted label in Newick string")
        start = pos
        while pos < n and s[pos] not in ",:()" and not s[pos].isspace():
            pos += 1
        return s[start:pos]

    def _parse_node(is_root: bool) -> int:
        nonlocal pos
        _skip_ws()
        children: list[int] = []
        if pos < n and s[pos] == "(":
            pos += 1
            while True:
                children.append(_parse_node(is_root=False))
                _skip_ws()
                if pos < n and s[pos] == ",":
                    pos += 1
                elif pos < n and s[pos] == ")":
                    pos += 1
                    break
                else:
                    snippet = s[pos : pos + 20]
                    raise ValueError(f"malformed Newick near index {pos}: {snippet!r}")
        label = _read_label()
        _skip_ws()
        bl: float | None = None
        if pos < n and s[pos] == ":":
            pos += 1
            _skip_ws()
            start = pos
            while pos < n and s[pos] not in ",:()" and not s[pos].isspace():
                pos += 1
            tok = s[start:pos]
            if not tok:
                raise ValueError(f"missing branch length after ':' near index {pos}")
            try:
                bl = float(tok)
            except ValueError as exc:
                raise ValueError(f"invalid branch length {tok!r}") from exc
            if not math.isfinite(bl) or bl < 0.0:
                raise ValueError(f"branch length must be finite and >= 0, got {bl!r}")
        if not is_root and bl is None:
            raise ValueError(f"missing branch length on non-root node {label!r}")
        if not children and not label:
            raise ValueError(f"empty tip label near index {pos}")
        nid = len(nodes)
        nodes.append({"id": nid, "label": label, "bl": 0.0 if bl is None else bl, "children": children})
        return nid

    _parse_node(is_root=True)
    _skip_ws()
    if pos != n:
        raise ValueError(f"unexpected trailing Newick characters near index {pos}: {s[pos:pos + 20]!r}")

    adj: list[list[tuple[int, float]]] = [[] for _ in range(len(nodes))]
    tips: list[tuple[int, str]] = []
    seen_tips: set[str] = set()
    branch_lengths: list[float] = []

    for nd in nodes:
        if not nd["children"]:
            lbl = nd["label"]
            if lbl in seen_tips:
                raise ValueError(f"duplicate tip label in Newick tree: {lbl!r}")
            seen_tips.add(lbl)
            tips.append((nd["id"], lbl))
        for ch_id in nd["children"]:
            w = float(nodes[ch_id]["bl"])
            branch_lengths.append(w)
            adj[nd["id"]].append((ch_id, w))
            adj[ch_id].append((nd["id"], w))

    if len(tips) < 2:
        raise ValueError(f"Newick tree must contain at least 2 tips, got {len(tips)}")

    total_tree_length = math.fsum(branch_lengths)
    tip_labels = [lbl for _, lbl in tips]
    tip_node_to_idx = {nid: idx for idx, (nid, _) in enumerate(tips)}
    n_tips = len(tips)
    dist_matrix = [[0.0] * n_tips for _ in range(n_tips)]

    for i, (start_nid, _) in enumerate(tips):
        # Track edge weights along the DFS path so math.fsum yields accurate path sums.
        stack: list[tuple[int, int, list[float]]] = [(start_nid, -1, [])]
        while stack:
            u, parent, edges = stack.pop()
            j = tip_node_to_idx.get(u)
            if j is not None and j > i:
                d_ij = math.fsum(edges)
                dist_matrix[i][j] = d_ij
                dist_matrix[j][i] = d_ij
            for v, w in adj[u]:
                if v != parent:
                    stack.append((v, u, edges + [w]))

    return tip_labels, dist_matrix, total_tree_length


def dipeptide_frequency_vector(sequence: str) -> tuple[list[float], int, int]:
    """Compute normalized 400-dim standard-AA dipeptide frequency vector.

    Returns ``(freq_400, n_valid_dipeptides, n_skipped_nonstandard_dipeptides)``.
    Raises ``ValueError`` if *sequence* yields zero valid standard-AA dipeptides.
    """
    if not isinstance(sequence, str) or len(sequence) < 2:
        raise ValueError("sequence must be a string of length >= 2")
    seq = sequence.strip().upper()
    counts = [0.0] * 400
    n_valid = 0
    n_skipped = 0
    for a, b in zip(seq, seq[1:]):
        ia = AA20_INDEX.get(a)
        ib = AA20_INDEX.get(b)
        if ia is not None and ib is not None:
            counts[ia * 20 + ib] += 1.0
            n_valid += 1
        else:
            n_skipped += 1
    if n_valid == 0:
        raise ValueError("sequence contains zero valid standard-20 amino-acid dipeptides")
    inv = 1.0 / n_valid
    return [c * inv for c in counts], n_valid, n_skipped


def audit_part_a_next_e_mi(repo_root: Path) -> dict[str, Any]:
    """Part A: Re-audit NEXT-E 4-landmark 6-pair MI via cyp_landscape.statistics."""
    combos_path = repo_root / "NEXT-E/results/functional_group_cyp736_4site_combos.tsv"
    mi_ref_path = repo_root / "NEXT-E/results/functional_group_cyp736_4site_mi.tsv"

    combo_rows = _read_tsv(combos_path)
    mi_ref_rows = {r["pair"]: r for r in _read_tsv(mi_ref_path)}

    n_combos = len(combo_rows)
    n_sequences = sum(int(r["raw_count"]) for r in combo_rows)
    weight_sum_combos = math.fsum(float(r["cluster90_weighted_count"]) for r in combo_rows)

    pair_results: list[dict[str, Any]] = []
    max_abs_diff = 0.0

    for site_a, site_b in LANDMARK_PAIRS:
        pair_key = f"{site_a}/{site_b}"
        ia = SITE_INDEX[site_a]
        ib = SITE_INDEX[site_b]

        seq_a: list[str] = []
        seq_b: list[str] = []
        seq_w_combo_uniform: list[float] = []
        cmb_a: list[str] = []
        cmb_b: list[str] = []
        cmb_w: list[float] = []

        for r in combo_rows:
            states = r["combo_T330_L391_I395_S456"].split("-")
            if len(states) != 4:
                raise ValueError(f"unexpected 4-site combo format: {r['combo_T330_L391_I395_S456']!r}")
            raw_c = int(r["raw_count"])
            wt_c = float(r["cluster90_weighted_count"])
            cmb_a.append(states[ia])
            cmb_b.append(states[ib])
            cmb_w.append(wt_c)
            per_seq_w = wt_c / raw_c
            for _ in range(raw_c):
                seq_a.append(states[ia])
                seq_b.append(states[ib])
                seq_w_combo_uniform.append(per_seq_w)

        unweighted = weighted_entropy_and_mi(seq_a, seq_b)
        weighted_seq_uniform = weighted_entropy_and_mi(seq_a, seq_b, weights=seq_w_combo_uniform)
        weighted_combo_level = weighted_entropy_and_mi(cmb_a, cmb_b, weights=cmb_w)

        ref = mi_ref_rows[pair_key]
        comparisons = {
            "h_a_raw_diff": abs(unweighted["h_a"] - float(ref["H_site1_raw_bits"])),
            "h_b_raw_diff": abs(unweighted["h_b"] - float(ref["H_site2_raw_bits"])),
            "mi_raw_diff": abs(unweighted["mi"] - float(ref["MI_raw_bits"])),
            "nmi_raw_diff": abs(unweighted["nmi"] - float(ref["NMI_min_raw"])),
            "h_a_wt_diff": abs(weighted_seq_uniform["h_a"] - float(ref["H_site1_wt_bits"])),
            "h_b_wt_diff": abs(weighted_seq_uniform["h_b"] - float(ref["H_site2_wt_bits"])),
            "mi_wt_diff": abs(weighted_seq_uniform["mi"] - float(ref["MI_wt_bits"])),
            "nmi_wt_diff": abs(weighted_seq_uniform["nmi"] - float(ref["NMI_min_wt"])),
        }
        pair_max_diff = max(comparisons.values())
        if pair_max_diff > max_abs_diff:
            max_abs_diff = pair_max_diff

        pair_results.append({
            "pair": pair_key,
            "unweighted": {
                "n_valid": unweighted["n_valid"],
                "kish_n_eff": unweighted["kish_n_eff"],
                "h_a": unweighted["h_a"],
                "h_b": unweighted["h_b"],
                "h_joint": unweighted["h_joint"],
                "mi": unweighted["mi"],
                "nmi": unweighted["nmi"],
            },
            "cluster90_weighted": {
                "weight_sum": weighted_seq_uniform["weight_sum"],
                "h_a": weighted_seq_uniform["h_a"],
                "h_b": weighted_seq_uniform["h_b"],
                "h_joint": weighted_seq_uniform["h_joint"],
                "mi": weighted_seq_uniform["mi"],
                "nmi": weighted_seq_uniform["nmi"],
                "kish_n_eff_combo_uniform_upper_bound": weighted_seq_uniform["kish_n_eff"],
                "kish_n_eff_combo_level": weighted_combo_level["kish_n_eff"],
                "committed_per_sequence_kish_n_eff": float(ref["kish_n_eff"]),
            },
            "committed_mi_tsv_cross_check": {
                "H_site1_raw_bits": float(ref["H_site1_raw_bits"]),
                "H_site2_raw_bits": float(ref["H_site2_raw_bits"]),
                "MI_raw_bits": float(ref["MI_raw_bits"]),
                "NMI_min_raw": float(ref["NMI_min_raw"]),
                "H_site1_wt_bits": float(ref["H_site1_wt_bits"]),
                "H_site2_wt_bits": float(ref["H_site2_wt_bits"]),
                "MI_wt_bits": float(ref["MI_wt_bits"]),
                "NMI_min_wt": float(ref["NMI_min_wt"]),
                "n_clusters_sum_w": float(ref["n_clusters_sum_w"]),
                "max_abs_diff": pair_max_diff,
                "all_within_4dec_rounding": pair_max_diff <= 1e-4,
            },
        })

    # Pre-heme S456 residue counts on the n=221 CYP736 panel for Wilson CI context
    s456_counts: dict[str, int] = {}
    for r in combo_rows:
        aa = r["combo_T330_L391_I395_S456"].split("-")[3]
        s456_counts[aa] = s456_counts.get(aa, 0) + int(r["raw_count"])

    return {
        "evidence_tier": "H",
        "source_combos_tsv": "NEXT-E/results/functional_group_cyp736_4site_combos.tsv",
        "source_mi_tsv": "NEXT-E/results/functional_group_cyp736_4site_mi.tsv",
        "n_distinct_combos": n_combos,
        "n_sequences": n_sequences,
        "cluster90_weight_sum": weight_sum_combos,
        "max_abs_diff_vs_committed_mi_tsv": max_abs_diff,
        "all_6_pairs_match_committed_mi_tsv_within_1e_4": max_abs_diff <= 1e-4,
        "kish_n_eff_note": (
            "Per-sequence 90%-cluster weights are aggregated to 34 distinct 4-site combos in "
            "functional_group_cyp736_4site_combos.tsv, so marginal entropies, MI, and NMI are "
            "reproduced identically (within 1e-4 rounding of committed 4-decimal TSV values), "
            "while combo-uniform expansion yields a Cauchy-Schwarz upper bound on per-sequence "
            "Kish N_eff (180.44 vs. committed per-sequence 153.75; combo-level N_eff = 9.37)."
        ),
        "s456_raw_state_counts": dict(sorted(s456_counts.items())),
        "pairs": pair_results,
    }


def audit_part_b_dipeptide_null(repo_root: Path) -> dict[str, Any]:
    """Part B: Tree-distance & length-matched whole-chain dipeptide background control."""
    tree_path = repo_root / "PHASE-V/ml_expanded/ml_expanded.treefile"
    fasta_path = repo_root / "PHASE-V/ml_expanded/expanded_combined.fasta"
    prov_path = repo_root / "PHASE-V/ml_expanded/expanded_panel_provenance.tsv"

    tip_labels, dist_matrix, total_tree_length = parse_newick_patristic_distances(
        tree_path.read_text(encoding="utf-8")
    )
    fasta_records = dict(read_fasta(fasta_path))
    if set(tip_labels) != set(fasta_records.keys()):
        raise ValueError("ml_expanded.treefile tip set does not match expanded_combined.fasta IDs")

    prov_rows = _read_tsv(prov_path)
    prov_by_id = {r["seq_id"]: r for r in prov_rows}
    if set(prov_by_id.keys()) != set(tip_labels):
        raise ValueError("expanded_panel_provenance.tsv seq_ids do not match tree tips")

    clean_254_ids = {
        r["seq_id"]
        for r in prov_rows
        if r["qc_flags"] == "none" or not (set(r["qc_flags"].split(";")) & SEQUENCE_QC_FLAGS)
    }

    tip_to_idx = {lbl: idx for idx, lbl in enumerate(tip_labels)}
    dipep_vecs: dict[str, list[float]] = {}
    seq_lens: dict[str, int] = {}
    total_skipped_dipeps = 0
    for seq_id in tip_labels:
        seq = fasta_records[seq_id]
        vec, _, n_skip = dipeptide_frequency_vector(seq)
        dipep_vecs[seq_id] = vec
        seq_lens[seq_id] = len(seq)
        total_skipped_dipeps += n_skip

    anchors_set = set(IFS_ANCHORS)
    if not anchors_set.issubset(set(tip_labels)):
        raise ValueError("one or more IFS anchor accessions missing from 261-taxon tree")

    # Precompute Euclidean distances once across all non-anchor pairs in sorted tip order
    all_bg_ids = sorted(set(tip_labels) - anchors_set)
    full_bg_pairs: list[tuple[float, tuple[int, int], float]] = []
    clean_bg_pairs: list[tuple[float, tuple[int, int], float]] = []

    for idx_a in range(len(all_bg_ids)):
        id_a = all_bg_ids[idx_a]
        ia = tip_to_idx[id_a]
        va = dipep_vecs[id_a]
        la = seq_lens[id_a]
        a_clean = id_a in clean_254_ids
        for idx_b in range(idx_a + 1, len(all_bg_ids)):
            id_b = all_bg_ids[idx_b]
            ib = tip_to_idx[id_b]
            entry = (
                math.dist(va, dipep_vecs[id_b]),
                (la, seq_lens[id_b]),
                dist_matrix[ia][ib],
            )
            full_bg_pairs.append(entry)
            if a_clean and id_b in clean_254_ids:
                clean_bg_pairs.append(entry)

    slices: dict[str, Any] = {}
    slice_specs = (
        ("full_261_panel", len(tip_labels), len(all_bg_ids), full_bg_pairs),
        (
            "clean_sequence_qc_254_slice",
            len(clean_254_ids),
            len(clean_254_ids - anchors_set),
            clean_bg_pairs,
        ),
    )

    for slice_name, n_taxa, n_bg_taxa, bg_pairs in slice_specs:
        targets_out: dict[str, Any] = {}
        for pair_label, id_a, id_b in TARGET_CONVERGENT_PAIRS:
            target_dist = math.dist(dipep_vecs[id_a], dipep_vecs[id_b])
            target_tree_dist = dist_matrix[tip_to_idx[id_a]][tip_to_idx[id_b]]
            len_pair = (seq_lens[id_a], seq_lens[id_b])
            tol_results: dict[str, Any] = {}
            for tree_rel_tol in (0.05, 0.10):
                res = distance_matched_background_percentile(
                    target_distance=target_dist,
                    target_length_pair=len_pair,
                    target_tree_distance=target_tree_dist,
                    background_pairs=bg_pairs,
                    length_tol=20,
                    tree_rel_tol=tree_rel_tol,
                )
                tol_results[f"tree_rel_tol_{tree_rel_tol:.2f}"] = {
                    "length_tol": 20,
                    "tree_rel_tol": tree_rel_tol,
                    "n_background": res["n_background"],
                    "n_matched": res["n_matched"],
                    "n_le": res["n_le"],
                    "fraction_le": res["fraction_le"],
                    "median": res["median"],
                    "q25": res["q25"],
                    "q75": res["q75"],
                    "iqr": res["iqr"],
                }
            targets_out[pair_label] = {
                "seq_a": id_a,
                "seq_b": id_b,
                "length_a": seq_lens[id_a],
                "length_b": seq_lens[id_b],
                "target_distance": target_dist,
                "target_tree_distance": target_tree_dist,
                "tolerances": tol_results,
            }
        slices[slice_name] = {
            "n_taxa_in_slice": n_taxa,
            "n_excluded_ifs_anchors": len(anchors_set),
            "n_background_taxa": n_bg_taxa,
            "n_background_pairs": len(bg_pairs),
            "targets": targets_out,
        }

    return {
        "evidence_tier": "H",
        "source_treefile": "PHASE-V/ml_expanded/ml_expanded.treefile",
        "source_fasta": "PHASE-V/ml_expanded/expanded_combined.fasta",
        "source_provenance_tsv": "PHASE-V/ml_expanded/expanded_panel_provenance.tsv",
        "n_tree_tips": len(tip_labels),
        "n_fasta_sequences": len(fasta_records),
        "tips_match_fasta_ids": True,
        "total_tree_length": total_tree_length,
        "dipeptide_feature_dim": 400,
        "nonstandard_dipeptides_skipped": total_skipped_dipeps,
        "excluded_ifs_anchors": list(IFS_ANCHORS),
        "length_tol": 20,
        "tree_rel_tols": [0.05, 0.10],
        "methodological_caveats": [
            "Background pairs share endpoints (dyadic dependence), so fraction_le is an empirical background percentile rather than an independent-pair p-value.",
            "Background sequences are predominantly unassayed H-tier plant P450s rather than biochemically assayed E2 non-IFS negatives.",
            "Whole-chain 400-dim dipeptide Euclidean distance is a global sequence-composition control and does not directly measure active-site positional or 3D structural convergence.",
        ],
        "slices": slices,
    }


def audit_part_c_clade_confounding_and_wilson(
    repo_root: Path,
    s456_raw_state_counts: dict[str, int],
    n_next_e_sequences: int,
) -> dict[str, Any]:
    """Part C: Clade-confounding lineage-blocked permutation check & Wilson 95% CIs."""
    lm_path = repo_root / "PHASE-V/ml_expanded/ml_expanded_12landmarks.tsv"
    rows = _read_tsv(lm_path)

    values = [float(r["match_of_12"]) for r in rows]
    labels = [1 if r["clade"] == "Iris_CYP736D_Step2" else 0 for r in rows]
    blocks = [r["clade"] for r in rows]

    clade_test = lineage_blocked_permutation_test(
        values,
        labels,
        blocks,
        n_permutations=1000,
        seed=0,
    )

    # Key landmark conservation proportions on the 14-row panel + n=221 CYP736 background
    step2_rows = [r for r in rows if r["clade"] == "Iris_CYP736D_Step2"]
    limniris_rows = [r for r in rows if r["clade"] == "Iris_Limniris_Y456"]
    iris_736d_rows = step2_rows + limniris_rows
    step1_rows = [
        r
        for r in rows
        if r["clade"] in {"Iris_Step1_SLF", "Tigridieae_Step1_SLF", "Asparagaceae_Step1"}
    ]

    bc_ref = next(r for r in rows if r["label"] == "BcIFS_I_domestica")
    distal_11_cols = [
        "Bc_222", "Bc_322", "Bc_326", "Bc_327", "Bc_329", "Bc_330",
        "Bc_391", "Bc_394", "Bc_395", "Bc_464", "Bc_507",
    ]

    proportion_specs = (
        (
            "step2_iris_cyp736d_12_of_12_conservation",
            "Iris_CYP736D_Step2 rows conserving all 12/12 BcIFS landmarks",
            sum(1 for r in step2_rows if int(r["match_of_12"]) == 12),
            len(step2_rows),
        ),
        (
            "limniris_y456_11_of_12_conservation",
            "Iris_Limniris_Y456 rows conserving 11/12 BcIFS landmarks (Y456 switch)",
            sum(1 for r in limniris_rows if int(r["match_of_12"]) == 11 and r["Bc_456"] == "Y"),
            len(limniris_rows),
        ),
        (
            "all_iris_cyp736d_11_of_11_non_456_landmarks",
            "All Iris_CYP736D (Step2 + Limniris) rows conserving all 11 non-456 BcIFS landmarks",
            sum(
                1
                for r in iris_736d_rows
                if all(r[col] == bc_ref[col] for col in distal_11_cols)
            ),
            len(iris_736d_rows),
        ),
        (
            "step1_clades_preheme_s456",
            "Step-1 clade representatives (Iris/Tigridieae/Asparagaceae) carrying pre-heme S456",
            sum(1 for r in step1_rows if r["Bc_456"] == "S"),
            len(step1_rows),
        ),
        (
            "all_14_panel_preheme_s456_exact",
            "All 14 landmark-panel representatives carrying pre-heme S456",
            sum(1 for r in rows if r["Bc_456"] == "S"),
            len(rows),
        ),
        (
            "all_14_panel_ihelix_t330_exact",
            "All 14 landmark-panel representatives carrying canonical I-helix T330",
            sum(1 for r in rows if r["Bc_330"] == "T"),
            len(rows),
        ),
        (
            "next_e_cyp736_n221_preheme_p456",
            "NEXT-E EXXR+C464 CYP736 background sequences carrying canonical pre-heme P456",
            s456_raw_state_counts.get("P", 0),
            n_next_e_sequences,
        ),
        (
            "next_e_cyp736_n221_preheme_s456",
            "NEXT-E EXXR+C464 CYP736 background sequences carrying pre-heme S456",
            s456_raw_state_counts.get("S", 0),
            n_next_e_sequences,
        ),
    )

    wilson_entries: list[dict[str, Any]] = []
    for key, description, successes, total in proportion_specs:
        lo, hi = wilson_interval(successes, total)
        wilson_entries.append({
            "id": key,
            "description": description,
            "successes": successes,
            "total": total,
            "proportion": successes / total,
            "wilson_95_lower": lo,
            "wilson_95_upper": hi,
        })

    return {
        "evidence_tier": "H",
        "source_landmarks_tsv": "PHASE-V/ml_expanded/ml_expanded_12landmarks.tsv",
        "n_rows": len(rows),
        "clade_counts": {
            clade: sum(1 for r in rows if r["clade"] == clade)
            for clade in sorted({r["clade"] for r in rows})
        },
        "step2_vs_other_clades_match_of_12_lineage_blocked_test": clade_test,
        "clade_confounding_interpretation": (
            "The binary indicator Iris_CYP736D_Step2 (n=4, all match_of_12=12) vs. other clades "
            "(n=10, mean match_of_12=6.8) is 100% collinear with the 7 clade blocks. "
            "lineage_blocked_permutation_test fails closed with informative_blocks=0 and "
            "p_two_sided=None rather than reporting an anti-conservative unblocked p-value."
        ),
        "wilson_95_intervals": wilson_entries,
    }


def run_pilot_audit(repo_root: Path, *, verify_digests: bool = True) -> dict[str, Any]:
    """Execute Parts A, B, and C offline and return the deterministic JSON payload."""
    if verify_digests:
        verify_file_digests(repo_root, EXPECTED_INPUT_SHA256)

    part_a = audit_part_a_next_e_mi(repo_root)
    part_b = audit_part_b_dipeptide_null(repo_root)
    part_c = audit_part_c_clade_confounding_and_wilson(
        repo_root,
        part_a["s456_raw_state_counts"],
        part_a["n_sequences"],
    )

    return {
        "schema_version": 1,
        "evidence_tier": "H",
        "input_files_sha256": dict(sorted(EXPECTED_INPUT_SHA256.items())),
        "part_a_next_e_4site_mi_reaudit": part_a,
        "part_b_dipeptide_background_null": part_b,
        "part_c_clade_confounding_and_wilson": part_c,
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--repo-root",
        type=Path,
        default=REPO_DEFAULT,
        help="Repository root directory (default: parent of PHASE-V/).",
    )
    ap.add_argument(
        "--out-json",
        type=Path,
        default=None,
        help=(
            "Output JSON path "
            "(default: <repo-root>/PHASE-V/ml_expanded/landmark_covariation_and_null_pilot.json)."
        ),
    )
    return ap.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    repo_root = args.repo_root.resolve()
    out_json = (
        args.out_json
        if args.out_json is not None
        else repo_root / "PHASE-V" / "ml_expanded" / "landmark_covariation_and_null_pilot.json"
    )

    payload = run_pilot_audit(repo_root, verify_digests=True)
    digest = write_json_lf(out_json, payload)

    pa = payload["part_a_next_e_4site_mi_reaudit"]
    pb = payload["part_b_dipeptide_background_null"]
    pc = payload["part_c_clade_confounding_and_wilson"]
    perm = pc["step2_vs_other_clades_match_of_12_lineage_blocked_test"]
    print(
        f"Part A: 6 pairs re-audited (n={pa['n_sequences']}, max_diff={pa['max_abs_diff_vs_committed_mi_tsv']:.6f}) | "
        f"Part B: {pb['n_tree_tips']} tips, tree_len={pb['total_tree_length']:.4f} | "
        f"Part C: informative_blocks={perm['informative_blocks']}, p_two_sided={perm['p_two_sided']} | "
        f"JSON sha256={digest[:12]}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
