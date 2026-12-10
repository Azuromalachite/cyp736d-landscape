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
import json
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


def percentile(values, q):
    """Linear interpolation between order statistics, as the atlas summary uses."""
    v = sorted(values)
    i = (len(v) - 1) * q / 100
    lo = int(i)
    hi = min(lo + 1, len(v) - 1)
    return v[lo] + (v[hi] - v[lo]) * (i - lo)


def read_tsv(path):
    with open(ROOT / path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_json(path):
    with open(ROOT / path, encoding="utf-8") as fh:
        return json.load(fh)


def atlas_distribution():
    """C1, C2, F5, F6, C15, C16, C28: the background distribution and its sensitivity."""
    with open(ROOT / "STR-R02/str_r02_heme_atlas.csv", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    check("C1 heme chains", len(rows), 511)
    check("C1 PDB entries", len({r["pdb_id"] for r in rows}), 279)
    check("C28 entries selected", len(read_json("STR-R02/selected_entries.json")), 282)
    check("C28 entries skipped", len(read_json("STR-R02/skipped_entries.json")), 3)
    check("C28 worst resolution kept (A)", max(float(r["res_A"]) for r in rows if r["res_A"]), 2.8, 1e-9)
    bg = [r for r in rows if r["pdb_id"] != "8E83" and r["cyp_uniprot"]]
    rep = dedup_by_uniprot(bg)
    fs = [float(r["fe_sg_A"]) for r in rep if r["fe_sg_A"]]
    tilt = [float(r["heme_tilt_vs_5ylw_deg"]) for r in rep if r["heme_tilt_vs_5ylw_deg"]]
    shift = [float(r["fe_shift_vs_5ylw_A"]) for r in rep if r["fe_shift_vs_5ylw_A"]]
    for q, want in ((5, 2.215), (25, 2.300), (50, 2.342), (75, 2.398), (95, 2.511), (99, 2.721)):
        check(f"F5 background Fe-Sg p{q:02d} (A)", round(percentile(fs, q), 3), want, 0.0006)
    for q, want in ((50, 6.8), (95, 13.8), (99, 18.6)):
        check(f"F5 background tilt p{q} (deg)", round(percentile(tilt, q), 1), want, 0.051)
    check("F5 eukaryote max tilt (deg)", round(max(float(r["heme_tilt_vs_5ylw_deg"]) for r in rep
          if r["kingdom"] == "Eukaryote" and r["heme_tilt_vs_5ylw_deg"]), 1), 11.8, 0.051)
    check("F6 background Fe shift p99 (A)", round(percentile(shift, 99), 2), 1.15, 0.0051)
    target = {r["chain"]: r for r in rows if r["pdb_id"] == "8E83"}
    check("C16 8E83 tilt / background max", round(float(target["A"]["heme_tilt_vs_5ylw_deg"]) / max(tilt), 2), 2.04, 0.006)
    check("C16 8E83 Fe shift / background max", round(float(target["A"]["fe_shift_vs_5ylw_A"]) / max(shift), 2), 2.83, 0.006)

    # F5: how far the tails move when another chain represents each enzyme.
    rules = {
        "first chain in file order": lambda i, r: (i,),
        "last chain in file order": lambda i, r: (-i,),
        "worst resolution": lambda i, r: (-(float(r["res_A"]) if r["res_A"] else 0.0), r["pdb_id"], r["chain"]),
        "best R-free": lambda i, r: (float(r["r_free"]) if r["r_free"] else 9.0, r["pdb_id"], r["chain"]),
    }
    p95, t99, tmax = [percentile(fs, 95)], [percentile(tilt, 99)], [max(tilt)]
    for key in rules.values():
        best = {}
        for i, r in enumerate(bg):
            k = key(i, r)
            if r["cyp_uniprot"] not in best or k < best[r["cyp_uniprot"]][0]:
                best[r["cyp_uniprot"]] = (k, r)
        alt = [r for _, r in best.values()]
        p95.append(percentile([float(r["fe_sg_A"]) for r in alt if r["fe_sg_A"]], 95))
        alt_tilt = [float(r["heme_tilt_vs_5ylw_deg"]) for r in alt if r["heme_tilt_vs_5ylw_deg"]]
        t99.append(percentile(alt_tilt, 99))
        tmax.append(max(alt_tilt))
    check("F5 p95 Fe-Sg across five representative rules, low (A)", round(min(p95), 3), 2.511, 0.0006)
    check("F5 p95 Fe-Sg across five representative rules, high (A)", round(max(p95), 3), 2.541, 0.0006)
    check("F5 p99 tilt across five rules, low (deg)", round(min(t99), 1), 17.1, 0.051)
    check("F5 p99 tilt across five rules, high (deg)", round(max(t99), 1), 18.6, 0.051)
    check("F5 max tilt across five rules, low (deg)", round(min(tmax), 1), 19.0, 0.051)

    longest = sorted((r for r in rows if r["fe_sg_A"]), key=lambda r: -float(r["fe_sg_A"]))[:7]
    check("C15 seven longest Fe-Sg, shortest of them (A)", float(longest[-1]["fe_sg_A"]), 2.707, 0.0006)
    check("C15 seven longest Fe-Sg, longest (A)", float(longest[0]["fe_sg_A"]), 2.956, 0.0006)
    check("C15 of those, with a struct_conn Fe-SG link", sum(true(r, "fe_sg_struct_conn") for r in longest), 0)
    check("C15 8E83 chains with the link", sum(true(r, "fe_sg_struct_conn") for r in target.values()), 2)


def density():
    """C17: wwPDB real-space fit, both chains."""
    d = read_json("STR-R01/wwpdb_density_audit_8e83_vs_5ylw.json")["8E83"]
    lig = {(x["chain"], x["resname"], str(x["resnum"])): float(x["rscc"]) for x in d["ligands"]}
    check("C17 heme RSCC chain A", lig[("A", "HEM", "600")], 0.975, 1e-9)
    check("C17 heme RSCC chain B", lig[("B", "HEM", "600")], 0.972, 1e-9)
    check("C17 proximal SO4 601 RSCC chain A", lig[("A", "SO4", "601")], 0.980, 1e-9)
    check("C17 proximal SO4 601 RSCC chain B", lig[("B", "SO4", "601")], 0.753, 1e-9)
    loop = d["proximal_loop_summary"]
    check("C17 Cys-loop mean RSCC chain A", float(loop["A"]["rscc_mean"]), 0.947, 1e-9)
    check("C17 Cys-loop mean RSCC chain B", float(loop["B"]["rscc_mean"]), 0.922, 1e-9)
    check("C17 Cys-loop RSRZ outliers chain A", len(loop["A"].get("rsrz_outliers_gt2", [])), 0)
    check("C17 Cys-loop RSRZ outliers chain B", len(loop["B"].get("rsrz_outliers_gt2", [])), 1)
    check("C17 global RSRZ outliers (%)", float(d["global_metrics"]["percent_RSRZ_outliers"]), 11.16, 1e-9)


def sequence_claims():
    """C18-C20, C27: pre-heme serine, landmark numbering, rice audit, identity metrics."""
    j = read_json("MIN-R02/cyp736_boundary_audit.json")
    counts = j["pre_heme_residue_counts"]
    check("C18 UniProt CYP736 entries", j["uniprot_cyp736_total"], 250)
    check("C18 with a matching heme motif", j["uniprot_cyp736_motif_matched"], 236)
    check("C18 pre-heme residue counts", (counts["P"], counts["L"], counts["S"], counts["A"]), (232, 2, 1, 1))
    check("C18 Pro share (%)", round(100 * counts["P"] / j["uniprot_cyp736_motif_matched"], 1), 98.3, 0.051)
    sample = read_json("MIN-R01/uniprot_cyp736_250.json")["results"]
    check("C18 entries in the stored set (the request cap)", len(sample), 250)
    check("C18 I. pallida homologs in the stored set", sum(e["accession"] in ("A0AAX6DNM9", "A0AAX6DNI0") for e in sample), 0)
    lm = {r["sequence_label"]: r for r in read_tsv("CYP71F/results/cyp71f_r05_iridaceae_cyp736d_landmarks.tsv")}
    pallida = [r for k, r in lm.items() if k.startswith("Iridaceae_")]
    check("C18 I. pallida homologs with Ser at the pre-heme position", sum(r["Bc_S456"].startswith("S") for r in pallida), 2)
    check("C19 BcIFS T330/L391/I395 in I. pallida numbering", {(r["Bc_T330"], r["Bc_L391"], r["Bc_I395"]) for r in pallida},
          {("T314", "L375", "I379")})
    rice = read_tsv("PHASE-V/rice-lvt-audit.tsv")
    genuine = [r for r in rice if r["msa_verified_triad"].startswith("L")]
    check("C20 regex hits re-audited", len(rice), 9)
    check("C20 accessions with a verified EXXR+8 = L", len(genuine), 8)
    check("C20 loci among them", len({r["locus_id"] for r in genuine}), 7)
    check("C20 verified L-V-T triads", sum(r["msa_verified_triad"] == "LVT" for r in rice), 0)
    gaps = []
    for f in ("LANDSCAPE/B2/seed_features_executed.tsv", "LANDSCAPE/B2/top_hits_features_executed.tsv"):
        for r in read_tsv(f):
            try:
                col, aligned = float(r["identity_columns"]), float(r["identity_aligned"])
            except ValueError:
                continue
            if col != aligned:
                gaps.append(100 * (aligned - col))
    check("C27 pairs reporting both identity metrics", len(gaps), 17)
    check("C27 smallest gap between the metrics (points)", round(min(gaps), 1), 2.6, 0.051)
    check("C27 largest gap (points)", round(max(gaps), 1), 5.8, 0.051)


def model_claims():
    """C21-C26: AF3 panel, Boltz-2.1 bond lengths, AF3 vs AlphaFold DB, tree support."""
    with open(ROOT / "STR-R03/af3_heme_panel_metrics.csv", encoding="utf-8", newline="") as fh:
        models = list(csv.DictReader(fh))
    jobs = {}
    for m in models:
        jobs.setdefault(m["job"], []).append(m)
    check("C21 AF3 models", len(models), 55)
    check("C21 AF3 jobs", len(jobs), 11)
    med = [st.median(float(m["str02_heme_tilt_8E83_deg"]) for m in v) for v in jobs.values()]
    check("C21 per-job median tilt vs 8E83, low (deg)", round(min(med), 2), 35.19, 0.006)
    check("C21 per-job median tilt vs 8E83, high (deg)", round(max(med), 2), 45.73, 0.006)
    every = [float(m["str02_heme_tilt_8E83_deg"]) for m in models]
    check("C21 all 55 models, low (deg)", round(min(every), 2), 35.00, 0.006)
    check("C21 all 55 models, high (deg)", round(max(every), 2), 46.04, 0.006)
    af3_fes = st.median(float(m["fe_s_A"]) for m in models)
    check("C23 AF3 median Fe-S (A)", round(af3_fes, 3), 2.218, 0.0006)
    check("C22 MtCYP93C20 vs 8E83 core identity, 487 of 488 (%)", round(100 * 487 / 488, 2), 99.80, 0.006)

    next_e = read_json("NEXT-E/results/boltz21_rice_fu04_summary.json")
    boltz = {}

    def collect(o, label=""):
        if isinstance(o, dict):
            name = str(o.get("label") or o.get("system") or o.get("name") or label)
            if "fe_sg_A" in o:
                boltz[("NEXT-E", name, float(o["fe_sg_A"]))] = float(o["fe_sg_A"])
            for k, v in o.items():
                collect(v, k)
        elif isinstance(o, list):
            for v in o:
                collect(v, label)

    collect(next_e)
    n_next_e = len(boltz)
    cofold = [float(x["fe_sg_A"]) for x in read_json("COFOLD/boltz21_8panel_summary.json")]
    values = sorted(set(boltz.values()) | set(cofold))
    check("C23 Boltz-2.1 models in the NEXT-E panel", n_next_e, 7)
    check("C23 Boltz-2.1 models in the COFOLD panel", len(cofold), 8)
    check("C23 COFOLD values also present in NEXT-E", len(set(cofold) & set(boltz.values())), 4)
    check("C23 distinct Boltz-2.1 Fe-Sg values across both panels", len(values), 11)
    check("C23 shortest Boltz-2.1 Fe-Sg (A)", values[0], 3.006, 1e-9)
    check("C23 longest Boltz-2.1 Fe-Sg (A)", values[-1], 3.059, 1e-9)
    check("C23 Boltz minus PDB median 2.342, low (A)", round(values[0] - 2.342, 2), 0.66, 0.006)
    check("C23 Boltz minus AF3 median, high (A)", round(values[-1] - af3_fes, 2), 0.84, 0.006)

    pilot = read_json("NEXT-E/results/next_e_pilot_summary.json")
    same = [x for x in pilot["sensitivity_apo_holo_xtal"] if x["s1"].split("_")[0] == x["s2"].split("_")[0]
            and x["s1"].endswith("_AF3") and x["s2"].endswith("_AFDB")]
    n = pilot["distal_10a_5ylw_count"]
    check("C24 sequences modelled by both AF3 and AlphaFold DB", len(same), 2)
    check("C24 distal positions compared", n, 16)
    check("C24 positions whose 3Di state differs", sorted(round((1 - x["Distal10_3Di"]) * n) for x in same), [2, 4])

    clades = read_tsv("PHASE-V/rice_cyp84_placement_clades.tsv")
    support = sorted(float(r["bootstrap_pct"]) for r in clades)
    check("C25 lowest clade support (%)", support[0], 17.0, 1e-9)
    check("C25 clades at or below 58% support", sum(v <= 58 for v in support), 8)
    check("C29 HMM profiles tracked", len(subprocess.check_output(
        ["git", "-C", str(ROOT), "ls-files", "*.hmm"], text=True).split()), 6)
    check("C29 NEXT bundles", len(read_tsv("proposals/NEXT-bundle-register.tsv")), 10)
    check("C29 NEXT tasks", len(read_tsv("proposals/NEXT-task-register.tsv")), 60)
    check("C29 plant replacement screen entries", len(read_tsv("PHASE-V/plant_p450_replacement_screen.tsv")), 27)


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


def orth_3way():
    """C30-C33, F22-F25: three-way ColabFold mode=env, NCBI clustered_nr, and Asparagales landmarks."""
    cf_curves = read_tsv("ORTH-3WAY/results/three_way_colabfold_env_curves.tsv")
    cf_sum = read_json("ORTH-3WAY/results/three_way_colabfold_env_summary.json")

    def cf_row(q, db, comp):
        return next(r for r in cf_curves if r["query"] == q and r["database"] == db and r["comparator"] == comp)

    for q, u_tot, e_tot, u60, u50, e60, e50 in (
        ("BcIFS_WYV92565", 6908, 6120, 0, 1, 0, 0),
        ("TaCYP71F53_ON108661", 7663, 6636, 73, 104, 11, 18),
        ("GeCYP93C2_Q9SXS3", 6437, 7191, 23, 41, 2, 4),
    ):
        u_db = "ColabFold_UniRef_uncapped"
        e_db = "ColabFold_Env_BFD_MGnify30_MetaEuk30_SMAG30_uncapped"
        check(f"C30 {q} ColabFold UniRef total E<=1e-5", int(cf_row(q, u_db, "no_id_filter")["hits_all_cov"]), u_tot)
        check(f"C30 {q} ColabFold BFD/Env total E<=1e-5", int(cf_row(q, e_db, "no_id_filter")["hits_all_cov"]), e_tot)
        check(f"C30 {q} ColabFold UniRef >60% qcov>=80", int(cf_row(q, u_db, "gt_60pct")["hits_qcov_ge80"]), u60)
        check(f"C30 {q} ColabFold UniRef >50% qcov>=80", int(cf_row(q, u_db, "gt_50pct")["hits_qcov_ge80"]), u50)
        check(f"C30 {q} ColabFold BFD/Env >60% qcov>=80", int(cf_row(q, e_db, "gt_60pct")["hits_qcov_ge80"]), e60)
        check(f"C30 {q} ColabFold BFD/Env >50% qcov>=80", int(cf_row(q, e_db, "gt_50pct")["hits_qcov_ge80"]), e50)

    bc_cf = cf_sum["queries"]["BcIFS_WYV92565"]
    check("C30 BcIFS ColabFold UniRef max ID (%)", float(bc_cf["max_id_uniref_qcov50"]), 52.0, 1e-9)
    check("C30 BcIFS ColabFold BFD/Env max ID (%)", float(bc_cf["max_id_env_qcov50"]), 45.1, 1e-9)
    ta_u_ids = {h["target_id"].removeprefix("UniRef100_") for h in cf_sum["queries"]["TaCYP71F53_ON108661"]["top10_uniref_by_id"]}
    ta_e_ids = {h["target_id"].removeprefix("UniRef100_") for h in cf_sum["queries"]["TaCYP71F53_ON108661"]["top10_env_by_id"]}
    check("F22 M8A217 duplicated across TaCYP71F53 UniRef and BFD/Env", "M8A217" in (ta_u_ids & ta_e_ids), True)
    ge_u_ids = {h["target_id"].removeprefix("UniRef100_") for h in cf_sum["queries"]["GeCYP93C2_Q9SXS3"]["top10_uniref_by_id"]}
    ge_e_ids = {h["target_id"].removeprefix("UniRef100_") for h in cf_sum["queries"]["GeCYP93C2_Q9SXS3"]["top10_env_by_id"]}
    check("F22 Q3HNP6 duplicated across GeCYP93C2 UniRef and BFD/Env", "Q3HNP6" in (ge_u_ids & ge_e_ids), True)

    for q, w70, w60, w50, org60, sp60, bits500 in (
        ("BcIFS_WYV92565", 2, 2, 3, 2, 2, 420.6),
        ("TaCYP71F53_ON108661", 8, 101, 177, 16, 15, 422.9),
        ("GeCYP93C2_Q9SXS3", 36, 36, 67, 27, 27, 431.4),
    ):
        hits = read_tsv(f"ORTH-3WAY/results/clustered_nr_hits_{q}.tsv")
        check(f"C31 {q} clustered_nr returned hits (cap)", len(hits), 500)
        q80 = [h for h in hits if float(h["query_cov_pct"]) >= 80.0]
        check(f"C31 {q} clustered_nr >70% qcov>=80", sum(float(h["pct_identity"]) > 70.0 for h in q80), w70)
        h60 = [h for h in q80 if float(h["pct_identity"]) > 60.0]
        check(f"C31 {q} clustered_nr >60% qcov>=80", len(h60), w60)
        check(f"C31 {q} clustered_nr >50% qcov>=80", sum(float(h["pct_identity"]) > 50.0 for h in q80), w50)
        orgs = {h["organism"] for h in h60}
        species = {" ".join(o.split()[:2]) for o in orgs}
        check(f"C31 {q} clustered_nr >60% organism strings", len(orgs), org60)
        check(f"C31 {q} clustered_nr >60% distinct species", len(species), sp60)
        check(f"F24 {q} clustered_nr rank-500 bit score", float(hits[-1]["bit_score"]), bits500, 0.05)
        if q == "TaCYP71F53_ON108661":
            orgs70 = {h["organism"] for h in q80 if float(h["pct_identity"]) > 70.0}
            sp70 = {" ".join(o.split()[:2]) for o in orgs70}
            check("F23 TaCYP71F53 >70% organism strings", len(orgs70), 4)
            check("F23 TaCYP71F53 >70% distinct species", len(sp70), 3)
        elif q == "GeCYP93C2_Q9SXS3":
            check("F23 Astragalus present in GeCYP93C2 >60% qcov>=80", any("Astragalus" in o for o in orgs), False)
            check("F24 GeCYP93C2 top hit organism (Caragana arborescens)", hits[0]["organism"], "Caragana arborescens")
        elif q == "BcIFS_WYV92565":
            xp = [(i, h) for i, h in enumerate(hits, 1) if h["accession"] == "XP_020270790"]
            check("F24 BcIFS XP_020270790 rank in clustered_nr", xp[0][0], 337)
            check("F24 BcIFS XP_020270790 bit score", float(xp[0][1]["bit_score"]), 426.8, 0.05)
            check("C33 BcIFS XP_020270790 qcov (%)", float(xp[0][1]["query_cov_pct"]), 75.89, 0.006)
            onk = next(h for h in hits if h["accession"] == "ONK66679")
            check("C33 BcIFS ONK66679 qcov (%)", float(onk["query_cov_pct"]), 83.62, 0.006)

    lm = {r["accession"]: r for r in read_tsv("ORTH-3WAY/results/asparagales_cyp736d_landmarks.tsv")}
    check("C32 KAJ6793393.1 SHA-256 matches KAJ6813203.1",
          lm["KAJ6793393.1"]["sha256_12"] == lm["KAJ6813203.1"]["sha256_12"] == "e50d8d3d7739", True)
    check("C32 KAJ6793393.1 aligned-residue BLOSUM62 identity (%)", float(lm["KAJ6793393.1"]["blosum62_id_BcIFS_pct"]), 92.61, 0.006)
    check("C32 KAJ6793393.1 landmarks conserved", int(lm["KAJ6793393.1"]["landmarks_conserved_of_12"]), 12)
    check("C33 ONK66679.1 SHA-256 matches A0A5P1EPE4",
          lm["ONK66679.1"]["sha256_12"] == lm["A0A5P1EPE4"]["sha256_12"] == "46bda5a1c1cc", True)
    check("C33 ONK66679.1 length (aa)", int(lm["ONK66679.1"]["length"]), 471)
    check("C33 ONK66679.1 aligned-residue BLOSUM62 identity (%)", float(lm["ONK66679.1"]["blosum62_id_BcIFS_pct"]), 54.55, 0.006)
    check("C33 ONK66679.1 aligned residue pairs", int(lm["ONK66679.1"]["aligned_cols"]), 440)
    check("C33 XP_020270790.1 length (aa)", int(lm["XP_020270790.1"]["length"]), 428)
    check("C33 XP_020270790.1 aligned-residue BLOSUM62 identity (%)", float(lm["XP_020270790.1"]["blosum62_id_BcIFS_pct"]), 52.10, 0.006)
    check("C33 XP_020270790.1 aligned residue pairs", int(lm["XP_020270790.1"]["aligned_cols"]), 428)
    check("C33 both Asparagus proteins conserve 6/12 landmarks with pre-heme Ser",
          (int(lm["ONK66679.1"]["landmarks_conserved_of_12"]), int(lm["XP_020270790.1"]["landmarks_conserved_of_12"]),
           lm["ONK66679.1"]["Bc_S456"], lm["XP_020270790.1"]["Bc_S456"]),
          (6, 6, "S368", "S361"))
    check("F25 GeCYP93C2 baseline landmarks conserved (7/12)", int(lm["Q9SXS3"]["landmarks_conserved_of_12"]), 7)


if __name__ == "__main__":
    atlas_distribution()
    sulfate()
    density()
    sequence_claims()
    model_claims()
    tiers()
    hmm_screen()
    orth_3way()
    print(f"\n{len(FAILED)} mismatch(es)" if FAILED else "\nall figures reproduce")
    sys.exit(1 if FAILED else 0)
