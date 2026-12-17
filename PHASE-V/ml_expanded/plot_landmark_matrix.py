# /// script
# requires-python = ">=3.10"
# dependencies = [
#   "matplotlib>=3.8",
# ]
# ///
"""Render the editorial 12-landmark conservation matrix directly from ml_expanded_12landmarks.tsv."""

from __future__ import annotations

import argparse
import csv
import json
import pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

SITES = [222, 322, 326, 327, 329, 330, 391, 394, 395, 456, 464, 507]
REGIONS = [
    ("SRS2",           0,  0, "#E6EFF6", "#254B6B"),
    ("I-helix / SRS4", 1,  5, "#EEEAF5", "#4D3D70"),
    ("SRS5",           6,  8, "#F6EDE0", "#7C5214"),
    ("Heme loop",      9, 10, "#E1EFE7", "#1D5A42"),
    ("SRS6",          11, 11, "#E6EFF6", "#254B6B"),
]


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--in-tsv", type=pathlib.Path,
                    default=pathlib.Path("PHASE-V/ml_expanded/ml_expanded_12landmarks.tsv"))
    ap.add_argument("--peint-json", type=pathlib.Path,
                    default=pathlib.Path("PHASE-V/peint_epistasis/peint_epistasis_summary.json"))
    ap.add_argument("--out-svg", type=pathlib.Path,
                    default=pathlib.Path("PHASE-V/ml_expanded/bcifs_12landmark_matrix.svg"))
    ap.add_argument("--out-png", type=pathlib.Path, default=None)
    return ap.parse_args()


def main() -> None:
    args = parse_args()
    rows_by_label: dict[str, dict[str, str]] = {}
    with args.in_tsv.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rows_by_label[r["label"]] = r

    bc_ref = [rows_by_label["BcIFS_I_domestica"][f"Bc_{s}"] for s in SITES]

    def get_row(lbl: str, disp: str, sub: str, italic: bool) -> tuple:
        r = rows_by_label[lbl]
        res = "".join(r[f"Bc_{s}"] for s in SITES)
        cnt = sum(1 for a, b in zip(bc_ref, res) if a == b)
        assert cnt == int(r["match_of_12"]), f"Match mismatch for {lbl}"
        return ("seq", disp, sub, res, f"{cnt}/12", italic)

    ip_id = float(rows_by_label["I_pallida"]["aligned_residue_id_BcIFS_pct"])
    ig_id = float(rows_by_label["I_germanica"]["aligned_residue_id_BcIFS_pct"])
    im_id = float(rows_by_label["I_macrosiphon_Limniris"]["aligned_residue_id_BcIFS_pct"])
    ips_id = float(rows_by_label["I_pseudacorus_Limniris"]["aligned_residue_id_BcIFS_pct"])

    display_rows = [
        ("section", "Iris CYP736D — Step 2 (M222L, distal VF + LVI)"),
        get_row("BcIFS_I_domestica",      "BcIFS (I. domestica)",  "100.0% identity", False),
        get_row("I_germanica",            "I. germanica",          f"{ig_id:.1f}% id (I. pallida {ip_id:.1f}%)", True),
        get_row("I_macrosiphon_Limniris", "I. macrosiphon",        f"{im_id:.1f}% id, Limniris (I. pseudacorus {ips_id:.1f}%)", True),
        ("section", "Asparagales Step-1 scaffold — Iridaceae & Asparagaceae"),
        get_row("I_domestica_SLF",        "Iris SLF paralog",      f"{float(rows_by_label['I_domestica_SLF']['aligned_residue_id_BcIFS_pct']):.1f}% id (I. domestica GGPC01)", False),
        get_row("Eleutherine_latifolia",  "Eleutherine latifolia", f"{float(rows_by_label['Eleutherine_latifolia']['aligned_residue_id_BcIFS_pct']):.1f}% id (Iridaceae: Tigridieae)", True),
        get_row("Nemastylis_tenuis",      "Nemastylis tenuis",     f"{float(rows_by_label['Nemastylis_tenuis']['aligned_residue_id_BcIFS_pct']):.1f}% id (Iridaceae: Tigridieae)", True),
        get_row("Crocus_tommasinianus",   "Crocus tommasinianus",  f"{float(rows_by_label['Crocus_tommasinianus']['aligned_residue_id_BcIFS_pct']):.1f}% id (Crocoideae; S→P rev.)", True),
        get_row("Asparagus_officinalis",  "Asparagus officinalis", f"{float(rows_by_label['Asparagus_officinalis']['aligned_residue_id_BcIFS_pct']):.1f}% id (Asparagaceae)", True),
        ("section", "Independent IFS lineage — Legume"),
        get_row("GeCYP93C2_legume_IFS",   "GeCYP93C2",             f"{float(rows_by_label['GeCYP93C2_legume_IFS']['aligned_residue_id_BcIFS_pct']):.1f}% id (Fabaceae; convergent IFS)", False),
    ]

    plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans", "sans-serif"], "svg.fonttype": "none", "text.color": "#202E32"})
    fig, ax = plt.subplots(figsize=(16.0 / 2.54, 7.0 / 2.54), dpi=300, facecolor="#FFFFFF")
    ax.set_facecolor("#FFFFFF")
    ax.set_xlim(0, 16.0)
    ax.set_ylim(0, 7.0)
    ax.axis("off")
    fig.subplots_adjust(left=0, right=1, top=1, bottom=0)

    ink, muted = "#1A2529", "#4E5E63"
    cons_bg, cons_fg = "#DAE8E0", "#1B4D3E"
    sub_bg, sub_fg = "#F1F3F2", "#1A2529"
    y456_bg, y456_edge, y456_fg = "#FCECE3", "#B84700", "#9C3800"
    sec_bg = "#F3F5F4"

    ax.text(0.25, 6.74, "Two-step conservation of BcIFS active-site landmarks",
            fontsize=9.8, fontweight="bold", color=ink, va="center", ha="left")
    ax.text(0.25, 6.42, "Iris CYP736D (Step 2), Asparagales Step-1 orthologs, Crocoideae reversion, and legume IFS",
            fontsize=6.8, color=muted, va="center", ha="left")

    x_left, x_col0, col_step, tile_w, tile_h, x_match = 0.25, 5.35, 0.77, 0.65, 0.315, 15.20

    y_pill, pill_h = 5.99, 0.28
    for r_lbl, c0, c1, bg, fg in REGIONS:
        x0 = x_col0 + c0 * col_step - tile_w / 2
        x1 = x_col0 + c1 * col_step + tile_w / 2
        ax.add_patch(FancyBboxPatch((x0, y_pill - pill_h / 2), x1 - x0, pill_h,
                                    boxstyle="round,pad=0.0,rounding_size=0.07", facecolor=bg, edgecolor="none", zorder=2))
        ax.text((x0 + x1) / 2, y_pill, r_lbl, fontsize=6.4, fontweight="bold", color=fg, ha="center", va="center", zorder=3)

    y_hdr = 5.65
    ax.text(x_left + 0.05, y_hdr, "Sequence / Identity", fontsize=6.4, color=muted, va="center", ha="left")
    for ci, site in enumerate(SITES):
        ax.text(x_col0 + ci * col_step, y_hdr, str(site), fontsize=6.3, fontweight=("bold" if site == 456 else "normal"),
                color=(cons_fg if site == 456 else muted), ha="center", va="center")
    ax.text(x_match, y_hdr, "Match", fontsize=6.4, color=muted, va="center", ha="center")

    y = 5.34
    sec_h, sec_step, seq_step = 0.23, 0.355, 0.422
    for row in display_rows:
        if row[0] == "section":
            ax.add_patch(FancyBboxPatch((x_left, y - sec_h / 2), 15.50, sec_h,
                                        boxstyle="round,pad=0.0,rounding_size=0.05", facecolor=sec_bg, edgecolor="none", zorder=1))
            ax.text(x_left + 0.12, y, row[1], fontsize=6.3, fontweight="bold", color=ink, va="center", ha="left", zorder=2)
            y -= sec_step
        else:
            _, name, sub, res_str, match_str, is_it = row
            if "BcIFS" in name:
                ax.text(x_left + 0.08, y + 0.072, "BcIFS", fontsize=6.8, fontweight="bold", color=ink, va="center", ha="left")
                ax.text(x_left + 0.82, y + 0.072, "(I. domestica)", fontsize=6.4, style="italic", color=ink, va="center", ha="left")
            elif "Iris SLF" in name:
                ax.text(x_left + 0.08, y + 0.072, "Iris", fontsize=6.8, fontweight="bold", style="italic", color=ink, va="center", ha="left")
                ax.text(x_left + 0.54, y + 0.072, "SLF paralog", fontsize=6.8, fontweight="bold", color=ink, va="center", ha="left")
            else:
                ax.text(x_left + 0.08, y + 0.072, name, fontsize=6.8, fontweight="bold",
                        style=("italic" if is_it else "normal"), color=ink, va="center", ha="left")
            ax.text(x_left + 0.08, y - 0.10, sub, fontsize=5.65, color=muted, va="center", ha="left")

            for ci, aa in enumerate(res_str):
                cx = x_col0 + ci * col_step
                is_cons, is_456 = (aa == bc_ref[ci]), (SITES[ci] == 456)
                if is_456 and aa == "Y":
                    fc, tc, ec, lw = y456_bg, y456_fg, y456_edge, 1.25
                elif is_cons:
                    fc, tc = cons_bg, cons_fg
                    ec, lw = (cons_fg, 1.05) if is_456 else ("none", 0.0)
                else:
                    fc, tc = sub_bg, sub_fg
                    ec, lw = (ink, 0.95) if is_456 else ("none", 0.0)
                ax.add_patch(FancyBboxPatch((cx - tile_w / 2, y - tile_h / 2), tile_w, tile_h,
                                            boxstyle="round,pad=0.0,rounding_size=0.06",
                                            facecolor=fc, edgecolor=ec, linewidth=lw, zorder=2))
                ax.text(cx, y, aa, fontsize=7.1, fontweight="bold", color=tc, ha="center", va="center", zorder=3)

            ax.text(x_match, y, match_str, fontsize=6.9, fontweight="bold", color=ink, ha="center", va="center")
            y -= seq_step

    esm_label = "Derived Limniris Y456"
    if args.peint_json.is_file():
        pdata = json.loads(args.peint_json.read_text(encoding="utf-8"))
        esm = pdata.get("site456_scan", {}).get("esm2_150m_masked_marginal", {})
        y_vs_p = [v["deltas"]["Y"] - v["deltas"]["P"] for v in esm.values() if "deltas" in v]
        if y_vs_p:
            lo, hi = max(y_vs_p), min(y_vs_p)
            esm_label = f"Derived Limniris Y456 (ESM-2: {lo:.1f} to {hi:.1f} nats vs. P456)"

    y_leg = 0.22
    for lx, fc, ec, lw, ltxt in [
        (0.35, cons_bg, "none", 0.0, "Conserved with BcIFS"),
        (3.25, sub_bg,  "#CBD5D0", 0.6, "Substituted"),
        (5.25, "#FFFFFF", cons_fg, 1.0, "Pre-heme site 456 (S/T/P)"),
        (9.05, y456_bg, y456_edge, 1.15, esm_label),
    ]:
        ax.add_patch(FancyBboxPatch((lx, y_leg - 0.085), 0.19, 0.17,
                                    boxstyle="round,pad=0.0,rounding_size=0.04",
                                    facecolor=fc, edgecolor=ec, linewidth=lw, zorder=3))
        ax.text(lx + 0.28, y_leg, ltxt, fontsize=6.0, color=muted, va="center", ha="left")

    args.out_svg.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out_svg, facecolor="#FFFFFF", metadata={"Date": None})
    if args.out_png is not None:
        fig.savefig(args.out_png, dpi=300, facecolor="#FFFFFF")
    plt.close(fig)


if __name__ == "__main__":
    main()
