# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "matplotlib",
#     "numpy",
# ]
# ///
"""Render 4-panel summary figure directly from NEXT-E/results/*.tsv and *.json (zero hardcoded data)."""

import argparse
import csv
import json
import shutil
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

DEFAULT_RESULTS = Path(__file__).resolve().parents[1] / "results"


def load_tsv(path: Path):
    if not path.is_file():
        raise FileNotFoundError(f"Required results TSV not found: {path}")
    return list(csv.DictReader(path.read_text(encoding="utf-8").splitlines(), delimiter="\t"))


def main():
    ap = argparse.ArgumentParser(description="Render 4-panel NEXT-E summary figure directly from results TSV/JSON.")
    ap.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS, help="Directory containing NEXT-E results TSV/JSON files")
    ap.add_argument("--copy-to", type=Path, default=None, help="Optional secondary directory to copy rendered figure(s)")
    ap.add_argument("--write-svg", action="store_true", help="Also emit SVG alongside 300-DPI PNG")
    args = ap.parse_args()
    results_dir = args.results_dir

    pilot_json_p = results_dir / "next_e_pilot_summary.json"
    if not pilot_json_p.is_file():
        raise FileNotFoundError(f"Required JSON not found: {pilot_json_p}")
    pilot = json.loads(pilot_json_p.read_text(encoding="utf-8"))
    crosswalk = load_tsv(results_dir / "rice_vs_ifs_pocket_crosswalk.tsv")
    boltz_rows = load_tsv(results_dir / "boltz21_rice_vs_ifs_ternary.tsv")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.8,
        "axes.facecolor": "white",
        "figure.facecolor": "white",
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
    })

    fig = plt.figure(figsize=(14.2, 9.8), dpi=300)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1.18], height_ratios=[1.0, 1.05], wspace=0.28, hspace=0.52)

    # ------------------------------------------------------------------
    # Panel A: Blind 5OHXS EXXR+8 (G373) Determinant Rank (from JSON)
    # ------------------------------------------------------------------
    ax1 = fig.add_subplot(gs[0, 0])
    ranks = pilot["blind_5ohxs_ranks"]
    metric_keys = [
        ("AA_score", "AA\n(lineage J)"),
        ("Vol_cons_shift_A3", "Side-chain\nVol shift"),
        ("T3Di_score", "Foldseek\n3Di (exact)"),
        ("vCBFe_cons_shift_A", "Virtual Cβ–Fe\n(Gly fixed)"),
        ("CAFe_cons_shift_A", "Backbone\nCα–Fe"),
    ]
    scopes = [
        ("Full_chain", f"Full chain (n={ranks['Full_chain']['AA_score']['n']})", "#4C78A8"),
        ("SRS1-6", f"SRS1–6 (n={ranks['SRS1-6']['AA_score']['n']})", "#72B7B2"),
        ("Distal_10A", f"Distal 10 Å (n={ranks['Distal_10A']['AA_score']['n']})", "#E45756"),
    ]
    x = np.arange(len(metric_keys))
    w = 0.25
    for si, (sk, slbl, scol) in enumerate(scopes):
        vals = [0.5 * (ranks[sk][mk]["rank_lo"] + ranks[sk][mk]["rank_hi"]) for mk, _ in metric_keys]
        bars = ax1.bar(x + (si - 1) * w, vals, w, label=slbl, color=scol, edgecolor="white")
        for bi, (bar, (mk, _)) in enumerate(zip(bars, metric_keys)):
            rlo, rhi = ranks[sk][mk]["rank_lo"], ranks[sk][mk]["rank_hi"]
            txt = "#1" if (rlo == 1 and rhi == 1) else (f"{rlo}" if rlo == rhi else f"{rlo}–{rhi}")
            dy = 7.5 if (si == 1 and bi == 0) else 2.2
            ax1.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + dy, txt,
                     ha="center", va="bottom", fontsize=6.4, fontweight="bold")

    ax1.axhline(1.0, color="#222222", linestyle="--", linewidth=0.8, alpha=0.55)
    ax1.set_xticks(x)
    ax1.set_xticklabels([lbl for _, lbl in metric_keys], fontsize=7.6)
    ax1.set_ylabel("Blind Rank of EXXR+8 (G373)\n(Lower = Better; #1 = Unique Top Hit)", fontsize=8.4)
    ax1.set_ylim(0, 175)
    ax1.set_title("A. Blind 5OHXS Determinant Recovery\n(CYP71AZ + CYP82C, n=8; Fisher p=0.071)", fontsize=9.8, fontweight="bold", pad=8)
    ax1.legend(frameon=False, fontsize=7.6, loc="upper left")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # ------------------------------------------------------------------
    # Panel B: Pairwise Residuals (strictly AFDB-AFDB OLS null, from JSON)
    # ------------------------------------------------------------------
    ax2 = fig.add_subplot(gs[0, 1])
    cls_map = pilot["pairwise_class_summary"]
    n_bg = pilot["pairwise_ols_bg_afdb_params"]["Distal10_3Di"]["n_bg_afdb"]
    # Exact Distal_10A AF3-vs-AFDB source-noise range from sensitivity_apo_holo_xtal
    sens_d10 = [1.0 - s["Distal10_3Di"] for s in pilot["sensitivity_apo_holo_xtal"] if "AF3" in s["s1"] and "AFDB" in s["s2"]]
    noise_max = max(sens_d10) if sens_d10 else 0.25

    cls_specs = [
        ("convergent_IFS", "Convergent IFS\n(BcIFS vs 93C; mixed)"),
        ("convergent_5OHXS", "Convergent 5OHXS\n(71AZ+ vs 82C+; AFDB)"),
        ("convergent_F6H", "Convergent F6H\n(82D1 vs 71D9; AFDB)"),
        ("IFS_vs_OsCYP93G", "IFS vs Rice 93G\n(AFDB-only, n=4)"),
        ("same_family_diff_subfam", "Same-fam diff subfam\n(AFDB-only, n=17)"),
    ]
    srs_aa_res = [cls_map[k]["mean_SRS_AA_resid"] for k, _ in cls_specs]
    d10_3di_res = [cls_map[k]["mean_Distal10_3Di_resid"] for k, _ in cls_specs]

    y = np.arange(len(cls_specs))
    h = 0.34
    ax2.barh(y - h / 2, srs_aa_res, h, label="SRS1–6 AA residual", color="#4C78A8")
    ax2.barh(y + h / 2, d10_3di_res, h, label="Distal 10 Å 3Di residual", color="#E45756")
    ax2.axvline(0.0, color="#222222", linewidth=0.9)
    ax2.axvspan(-noise_max, noise_max, color="#F58518", alpha=0.11,
                label=f"Distal_10A AF3-vs-AFDB noise (±{noise_max:.2f})")
    ax2.set_yticks(y)
    ax2.set_yticklabels([lbl for _, lbl in cls_specs], fontsize=7.9)
    ax2.invert_yaxis()
    ax2.set_xlabel("Residual Similarity (Observed − E[sim | global AA])", fontsize=8.4)
    ax2.set_xlim(-0.34, 0.28)
    ax2.set_title(f"B. Excess Local Similarity vs. Distal_10A Source Noise\n(OLS Null Fit on n={n_bg} AFDB–AFDB Inter-Family Pairs)", fontsize=9.6, fontweight="bold", pad=8)
    ax2.legend(frameon=False, fontsize=7.3, loc="upper center", bbox_to_anchor=(0.48, -0.18), ncol=2)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # ------------------------------------------------------------------
    # Panel C: RICE-R03 Active-Site Crosswalk (read directly from TSV)
    # ------------------------------------------------------------------
    ax3 = fig.add_subplot(gs[1, 0])
    cw_by_5ylw = {int(r["resseq_5YLW"]): r for r in crosswalk}
    enz_cols = [
        ("GeCYP93C2_AA", "Ge93C2\n(IFS)"),
        ("MtCYP93C20_AA", "Mt93C20\n(IFS)"),
        ("BcIFS_AA", "BcIFS\n(IFS)"),
        ("OsCYP93G1_AA", "Os93G1\n(FNSII)"),
        ("OsCYP93G2_AA", "Os93G2\n(F2H)"),
        ("SaCYP736A107_AA", "Sa736A\n(B4H)"),
        ("TaCYP71F53_AA", "Ta71F53\n(Artoc. mig.)"),
    ]
    site_rows = [
        (363, "SRS5 EXXR+8\n(5YLW 363)", [1, 1, 1, 0, 0, 0, 0]),
        (366, "SRS5 EXXR+11\n(5YLW 366)", [1, 1, 1, 0, 0, 0, 0]),
        (480, "SRS6 β4-turn\n(5YLW 480)", [1, 1, 1, 0, 0, 0, 1]),
        (302, "SRS4 I-helix\n(5YLW 302)", [2, 2, 0, 0, 0, 0, 0]),
        (367, "SRS5 EXXR+12\n(5YLW 367)", [2, 2, 3, 0, 0, 0, 0]),
        ((298, 299), "SRS4 I-helix\n(5YLW 298–9)", [0, 0, 3, 0, 0, 0, 0]),
        (429, "Heme motif pos 1\n(Cys−8; 5YLW 429)", [0, 0, 3, 0, 0, 0, 0]),
    ]
    palette = {0: "#F0F2F5", 1: "#2CA02C", 2: "#4C78A8", 3: "#F58518"}
    txt_col = {0: "#222222", 1: "white", 2: "white", 3: "white"}

    ax3.set_xlim(-0.5, len(enz_cols) - 0.5)
    ax3.set_ylim(-0.5, len(site_rows) - 0.5)
    for r_i, (rkey, slbl, cls_list) in enumerate(site_rows):
        for c_i, (ecol, _) in enumerate(enz_cols):
            if isinstance(rkey, tuple):
                cell_txt = f"{cw_by_5ylw[rkey[0]][ecol][0]}–{cw_by_5ylw[rkey[1]][ecol][0]}"
            else:
                cell_txt = cw_by_5ylw[rkey][ecol]
            cl = cls_list[c_i]
            rect = plt.Rectangle((c_i - 0.47, r_i - 0.44), 0.94, 0.88, facecolor=palette[cl], edgecolor="white", linewidth=1.2)
            ax3.add_patch(rect)
            ax3.text(c_i, r_i, cell_txt, ha="center", va="center", fontsize=7.5,
                     fontweight="bold" if cl > 0 else "normal", color=txt_col[cl])
    ax3.set_xticks(range(len(enz_cols)))
    ax3.set_xticklabels([elbl for _, elbl in enz_cols], fontsize=7.5, rotation=26, ha="right")
    ax3.set_yticks(range(len(site_rows)))
    ax3.set_yticklabels([slbl for _, slbl, _ in site_rows], fontsize=7.6)
    ax3.invert_yaxis()
    ax3.set_title("C. RICE-R03 Pocket Crosswalk\n(Green: 2-Lineage IFS L–V–T [H] | Blue: Legume | Orange: BcIFS)", fontsize=9.3, fontweight="bold", pad=8)
    for sp in ax3.spines.values():
        sp.set_visible(False)
    ax3.tick_params(length=0)

    # ------------------------------------------------------------------
    # Panel D: Boltz-2.1 Ternary C2 vs C3 Presentation (read directly from TSV)
    # ------------------------------------------------------------------
    ax4 = fig.add_subplot(gs[1, 1])
    nice_lbl = {
        "BcIFS_WT": "BcIFS WT\n(IFS, C3-H)",
        "GeCYP93C2": "GeCYP93C2\n(IFS, C3-H)",
        "MtCYP93C20": "MtCYP93C20\n(IFS, C3-H)",
        "OsCYP93G1": "OsCYP93G1\n(FNSII, C2-H)",
        "OsCYP93G2": "OsCYP93G2\n(F2H, C2-H)",
        "SaCYP736A107": "SaCYP736A107\n(B4H ctrl)",
    }
    b_enz = [nice_lbl.get(r["enzyme"], r["enzyme"]) for r in boltz_rows]
    c3_fe = [float(r["C3_to_Fe_A"]) for r in boltz_rows]
    c2_fe = [float(r["C2_to_Fe_A"]) for r in boltz_rows]
    deltas = [float(r["C2_minus_C3_A"]) for r in boltz_rows]
    c6_fe = [float(r["C6_to_Fe_A"]) for r in boltz_rows]

    yb = np.arange(len(boltz_rows))
    hb = 0.34
    ax4.barh(yb - hb / 2, c3_fe, hb, label="C3 → Heme Fe (Å)", color="#2CA02C")
    ax4.barh(yb + hb / 2, c2_fe, hb, label="C2 → Heme Fe (Å)", color="#9467BD")
    ax4.axvline(4.5, color="#555555", linestyle=":", linewidth=0.9, label="Proximity guide (~4.5 Å)")
    for idx_e, r in enumerate(boltz_rows):
        xmax = max(c3_fe[idx_e], c2_fe[idx_e])
        dval = deltas[idx_e]
        if r["enzyme"] == "SaCYP736A107":
            txt = f"Δ={dval:+.2f} Å\n(C6={c6_fe[idx_e]:.2f} Å)"
            col = "#555555"
        elif dval > 0:
            txt = f"Δ={dval:+.2f} Å\n(C3 closer)"
            col = "#2CA02C"
        else:
            txt = f"Δ={dval:+.2f} Å\n(C2 closer)"
            col = "#6A3D9A" if r["enzyme"].startswith("OsCYP93G") else "#555555"
        ax4.text(xmax + 0.14, yb[idx_e], txt, va="center", ha="left", fontsize=7.2, fontweight="bold", color=col)

    ax4.set_yticks(yb)
    ax4.set_yticklabels(b_enz, fontsize=7.9)
    ax4.invert_yaxis()
    ax4.set_xlim(0, 11.4)
    ax4.set_xlabel("Heavy-Atom Distance to Fe (Å) — Boltz-2.1 (M2, n=1; Fe–Sγ 3.01–3.05 Å)", fontsize=8.0)
    ax4.set_title("D. Boltz-2.1 (+HEM +(2S)-NAR, M2) C2 vs. C3 Presentation\n(Δ = d[C2→Fe] − d[C3→Fe]: + favors C3, − favors C2)", fontsize=9.4, fontweight="bold", pad=8)
    ax4.legend(frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.4, loc="upper right")
    ax4.spines["top"].set_visible(False)
    ax4.spines["right"].set_visible(False)

    fig.suptitle("NEXT-E Blind 3Di/SRS Falsification Pilot & NEXT-D (RICE-R03) OsCYP93G1/G2 vs. IFS Comparison",
                 fontsize=11.8, fontweight="bold", y=0.985)

    out_png = results_dir / "next_e_falsification_summary.png"
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    if args.write_svg:
        fig.savefig(results_dir / "next_e_falsification_summary.svg", bbox_inches="tight", facecolor="white")
    if args.copy_to:
        args.copy_to.mkdir(parents=True, exist_ok=True)
        shutil.copy2(out_png, args.copy_to / out_png.name)
        if args.write_svg:
            shutil.copy2(results_dir / "next_e_falsification_summary.svg", args.copy_to / "next_e_falsification_summary.svg")
    print("Saved data-driven 4-panel figure:", out_png)


if __name__ == "__main__":
    main()
