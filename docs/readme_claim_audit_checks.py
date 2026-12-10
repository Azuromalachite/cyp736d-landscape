#!/usr/bin/env python3
"""Re-derive the measured ([M]) figures in docs/readme-claim-audit.md.

Standard library only. Reads committed result tables, recomputes each figure
with code written independently of the analysis scripts, and exits 1 if any
differs from the value the audit and the README quote.

    python docs/readme_claim_audit_checks.py

Two kinds of line are printed. "ok" / "FAIL" compare a figure derived from
result tables that existed when the audit was written; a FAIL means the audit
or the data is wrong. "note" reports a count over the whole repository (how
many data files are tracked, which of them carry a tier column) that has moved
since the audit because files were added. A note does not fail the run: the
audit's count is dated, and the note says the README's copy needs re-dating.
"""
import csv
import itertools
import math
import statistics as st
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FAILED = []


def check(label, got, want, tol=0.0):
    ok = abs(got - want) <= tol if isinstance(want, float) else got == want
    print(f"{'ok  ' if ok else 'FAIL'} {label}: {got}" + ("" if ok else f"  (audit says {want})"))
    if not ok:
        FAILED.append(label)


def note(label, now, audited):
    if now != audited:
        print(f"note {label}: {now} now, {audited} when audited (main at 97d8302, 2026-12-10)")


def true(row, key):
    return row[key] == "True"


def dedup_by_uniprot(rows):
    """Best-resolution chain per UniProt accession; ties by PDB id, then chain."""
    best = {}
    for r in rows:
        u = r["cyp_uniprot"]
        if not u:
            continue
        k = (float(r["res_A"]) if r["res_A"] else 99.0, r["pdb_id"], r["chain"])
        if u not in best or k < best[u][0]:
            best[u] = (k, r)
    return [r for _, r in best.values()]


def paired_differences(rows, key):
    """Per enzyme: median(with proximal SO4) - median(without), distal-SO4 chains dropped."""
    by = {}
    for r in rows:
        if not r["cyp_uniprot"] or true(r, "so4_distal") or not r[key]:
            continue
        by.setdefault(r["cyp_uniprot"], {True: [], False: []})[true(r, "so4_near_cys_loop")].append(float(r[key]))
    return {u: st.median(g[True]) - st.median(g[False]) for u, g in by.items() if g[True] and g[False]}


def average_ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks, i = [0.0] * len(values), 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        for k in range(i, j + 1):
            ranks[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return ranks


def wilcoxon_exact(diffs):
    """Two-sided signed-rank p by enumerating all sign assignments."""
    d = [x for x in diffs if x != 0]
    ranks = average_ranks([abs(x) for x in d])
    total = sum(ranks)
    w_plus = sum(r for x, r in zip(d, ranks) if x > 0)
    observed = min(w_plus, total - w_plus)
    hits = 0
    for signs in itertools.product((0, 1), repeat=len(d)):
        w = sum(r for s, r in zip(signs, ranks) if s)
        hits += min(w, total - w) <= observed + 1e-9
    return hits / 2 ** len(d)


def mann_whitney_p(x, y):
    """Two-sided normal approximation with tie correction."""
    pooled = list(x) + list(y)
    ranks = average_ranks(pooled)
    n1, n2, n = len(x), len(y), len(pooled)
    u = sum(ranks[:n1]) - n1 * (n1 + 1) / 2
    ties = sum(c ** 3 - c for c in (pooled.count(v) for v in set(pooled)))
    sd = math.sqrt(n1 * n2 / 12 * ((n + 1) - ties / (n * (n - 1))))
    return math.erfc(abs(u - n1 * n2 / 2) / sd / math.sqrt(2))


def sulfate():
    with open(ROOT / "STR-R02/str_r02_heme_atlas.csv", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    bg = [r for r in rows if r["pdb_id"] != "8E83"]
    loop = dedup_by_uniprot([r for r in bg if true(r, "so4_near_cys_loop") and not true(r, "so4_distal")])
    none = dedup_by_uniprot([r for r in bg if not true(r, "has_so4")])
    in_loop, in_none = {r["cyp_uniprot"] for r in loop}, {r["cyp_uniprot"] for r in none}
    check("F4 enzymes with proximal SO4", len(loop), 15)
    check("F4 enzymes with no SO4", len(none), 136)
    check("F4 enzymes in both groups", len(in_loop & in_none), 7)
    check("F4 Mann-Whitney p, groups as reported", round(mann_whitney_p(
        [float(r["fe_sg_A"]) for r in loop], [float(r["fe_sg_A"]) for r in none]), 3), 0.097, 0.0015)
    only, never = [r for r in loop if r["cyp_uniprot"] not in in_none], [r for r in none if r["cyp_uniprot"] not in in_loop]
    check("F4 disjoint groups, SO4-only", len(only), 8)
    check("F4 disjoint groups, never-SO4", len(never), 129)
    check("F4 Mann-Whitney p, disjoint groups", round(mann_whitney_p(
        [float(r["fe_sg_A"]) for r in only], [float(r["fe_sg_A"]) for r in never]), 3), 0.485, 0.0015)

    target = {r["cyp_uniprot"] for r in rows if r["pdb_id"] == "8E83"}
    for key, label, tol, want in (
        ("fe_sg_A", "Fe-Sg (A)", 0.0006, (-0.008, -0.124, 0.086)),
        ("heme_tilt_vs_5ylw_deg", "heme tilt (deg)", 0.006, (0.35, -2.33, 3.15)),
        ("fe_shift_vs_5ylw_A", "Fe shift (A)", 0.0006, (-0.008, -0.079, 0.147)),
    ):
        d = paired_differences(bg, key)
        check(f"F10 paired enzymes, {label}", len(d), 11)
        for name, got, exp in zip(("median", "min", "max"), (st.median(d.values()), min(d.values()), max(d.values())), want):
            check(f"F10 paired {name}, {label}", round(got, 3), exp, tol)
        if key == "fe_sg_A":
            check("F4 exact Wilcoxon p on paired Fe-Sg", round(wilcoxon_exact(list(d.values())), 3), 0.898, 0.0005)
            check("F10 8E83's enzyme among the paired enzymes", bool(target & set(d)), False)
    background = dedup_by_uniprot(bg)
    check("C1 background enzymes", len(background), 159)
    for key, label, want in (("heme_tilt_vs_5ylw_deg", "tilt (deg)", 20.4), ("fe_shift_vs_5ylw_A", "Fe shift (A)", 1.256), ("fe_sg_A", "Fe-Sg (A)", 2.803)):
        check(f"F10 background max, {label}", round(max(float(r[key]) for r in background if r[key]), 3), want, 0.05 if "tilt" in label else 0.0006)
    tilts = [float(r["heme_tilt_vs_5ylw_deg"]) for r in bg
             if true(r, "so4_near_cys_loop") and not true(r, "so4_distal") and r["heme_tilt_vs_5ylw_deg"]]
    check("F10 background chains with proximal SO4", len(tilts), 90)
    check("F10 largest tilt among them (deg)", round(max(tilts), 1), 15.4, 0.05)


# The files that carried a tier-valued column when the audit was written (F8).
AUDITED_TIER_COLUMNS = {
    "CYP71F/results/cyp71f_r05_iridaceae_cyp736d_landmarks.tsv": "evidence_tier",
    "CYP71F/results/orth_r03_hmm_loocv.tsv": "evidence_tier",
    "CYP71F/results/orth_r03_hmm_seed_manifest.tsv": "evidence_tier",
    "MECH/accession_register.tsv": "evidence",
    "NEXT-I-III/reaction_assays.tsv": "evidence_tier",
}
AUDITED_DATA_FILES = 79


def tiers():
    vocab = {"E1", "E2", "E2_in_vivo", "E2_partner", "M1", "M2", "H", "H_function", "U"}
    files = subprocess.check_output(["git", "-C", str(ROOT), "ls-files", "*.tsv", "*.csv"], text=True).split()
    hits = set()
    for f in files:
        with open(ROOT / f, encoding="utf-8", errors="replace", newline="") as fh:
            table = list(csv.reader(fh, delimiter="	" if f.endswith(".tsv") else ","))
        for i, name in enumerate(table[0] if table else []):
            values = [row[i].strip() for row in table[1:] if i < len(row) and row[i].strip()]
            if values and sum(v in vocab for v in values) / len(values) >= 0.8:
                hits.add((f, name))
    audited = {(f, n) for f, n in hits if f in AUDITED_TIER_COLUMNS}
    check("F8 audited files that carry a tier-valued column", len({f for f, _ in audited}), 5)
    check("F8 each under the column name the audit gives", audited, set(AUDITED_TIER_COLUMNS.items()))
    check("F8 distinct names for that column", len({n for _, n in audited}), 2)
    note("F8 tracked data files (.tsv + .csv)", len(files), AUDITED_DATA_FILES)
    later = sorted({f for f, _ in hits} - set(AUDITED_TIER_COLUMNS))
    note("F8 files with a tier-valued column", 5 + len(later), 5)
    for f in later:
        print(f"     added since the audit: {f}")


def hmm_screen():
    with open(ROOT / "CYP71F/results/orth_r03_hmm_benchmark_scores.tsv", encoding="utf-8", newline="") as fh:
        held = [r for r in csv.DictReader(fh, delimiter="\t") if r["in_training_set"] == "0"]
    positive = [r for r in held if r["D_minus_nonD_bits"] not in ("", "NA") and float(r["D_minus_nonD_bits"]) > 0]
    check("C8 held-out sequences", len(held), 2269)
    check("C8 held-out sequences with a positive margin", len(positive), 2)
    check("C8 all positives are Iris pallida", all("pallida" in r["organism"] for r in positive), True)
    check("C8 held-out sequences with a negative margin", sum(
        r["D_minus_nonD_bits"] not in ("", "NA") and float(r["D_minus_nonD_bits"]) < 0 for r in held), 2255)
    check("C8 held-out sequences with no margin (a profile did not hit)", sum(r["D_minus_nonD_bits"] in ("", "NA") for r in held), 12)


if __name__ == "__main__":
    sulfate()
    tiers()
    hmm_screen()
    print(f"\n{len(FAILED)} mismatch(es)" if FAILED else "\nall figures reproduce")
    sys.exit(1 if FAILED else 0)
