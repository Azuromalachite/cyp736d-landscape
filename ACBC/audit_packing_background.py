# /// script
# requires-python = ">=3.10"
# dependencies = ["gemmi==0.7.5", "numpy>=1.24,<3"]
# ///
"""ACBC-R04b: Background crystal-packing audit across all 511 STR-R02 atlas chains (279 entries)
and extended Chain A vs. Chain B lattice/water-bridge control for 8E83.

Clears non-crystallographic symmetry (`_struct_ncs_oper`) images via `audit_coordinates.clear_ncs_images`
so crystallographic packing is never contaminated by NCS self-superposition (e.g., PDB 5FYF).
Cross-checks ALL crystal chains (509/509) against an independent NumPy-vectorized explicit-symmetry
oracle enumerating all space-group operations and unit-cell shifts.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import statistics
import time
from collections import defaultdict
from pathlib import Path

try:
    import gemmi
    import numpy as np
except ImportError:  # Allow stdlib-only offline test imports of pure summary/stats helpers
    gemmi = None  # type: ignore[assignment]
    np = None  # type: ignore[assignment]

try:
    from ACBC.audit_atlas import atlas, flag
except ImportError:
    from audit_atlas import atlas, flag


def _coord_helpers():
    try:
        from ACBC import audit_coordinates as ac
    except ImportError:
        import audit_coordinates as ac  # type: ignore[no-redef]
    return ac


REPO = Path(__file__).resolve().parents[1]


def find_cif(sdirs: list[Path], pdb: str, *, allow_uncompressed: bool = True) -> Path | None:
    lo = pdb.lower()
    gz_names = (f"{pdb}.cif.gz", f"pdb_0000{lo}.cif.gz", f"{lo}.cif.gz")
    raw_names = (f"{pdb}.cif", f"pdb_0000{lo}.cif", f"{lo}.cif") if allow_uncompressed else ()
    for sdir in sdirs:
        for name in gz_names + raw_names:
            p = sdir / name
            if p.is_file():
                return p
    return None


def mann_whitney_u_normal_approx(x: list[float], y: list[float]) -> tuple[float | None, float | None]:
    """Two-sided continuity-corrected normal-approximation Mann-Whitney U with tie correction (stdlib-only)."""
    nx, ny = len(x), len(y)
    if nx == 0 or ny == 0:
        return None, None
    combined = sorted([(v, 0) for v in x] + [(v, 1) for v in y], key=lambda t: t[0])
    n = nx + ny
    ranks = [0.0] * n
    tie_term = 0.0
    i = 0
    while i < n:
        j = i
        while j + 1 < n and combined[j + 1][0] == combined[i][0]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[k] = avg_rank
        t = j - i + 1
        if t > 1:
            tie_term += t**3 - t
        i = j + 1
    r_x = sum(ranks[k] for k in range(n) if combined[k][1] == 0)
    u_x = r_x - nx * (nx + 1) / 2.0
    mu = nx * ny / 2.0
    var = (nx * ny / 12.0) * ((n + 1) - tie_term / (n * (n - 1))) if n > 1 else 0.0
    if var <= 0:
        return u_x, 1.0
    z = (abs(u_x - mu) - 0.5) / math.sqrt(var)
    p = math.erfc(max(0.0, z) / math.sqrt(2.0))
    return u_x, p


def exact_wilcoxon_signed_rank(diffs: list[float]) -> tuple[float, float]:
    """Exact two-sided Wilcoxon signed-rank p-value for N <= 20 (continuity-corrected normal approx for N > 20)."""
    nz = [d for d in diffs if abs(d) > 1e-12]
    n = len(nz)
    if n == 0:
        return 0.0, 1.0
    order = sorted([(abs(d), 1 if d > 0 else -1) for d in nz], key=lambda t: t[0])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and abs(order[j + 1][0] - order[i][0]) <= 1e-12:
            j += 1
        avg = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[k] = avg
        i = j + 1
    w_pos = sum(ranks[k] for k in range(n) if order[k][1] > 0)
    w_neg = sum(ranks[k] for k in range(n) if order[k][1] < 0)
    w_obs = min(w_pos, w_neg)
    total = sum(ranks)
    if n <= 20:
        extreme = 0
        for mask in range(1 << n):
            s = sum(ranks[k] for k in range(n) if (mask >> k) & 1)
            if min(s, total - s) <= w_obs + 1e-12:
                extreme += 1
        return w_obs, extreme / (1 << n)
    mu = total / 2.0
    sd = math.sqrt(sum(r * r for r in ranks) / 4.0)
    z = (abs(w_obs - mu) - 0.5) / sd if sd > 0 else 0.0
    return w_obs, math.erfc(max(0.0, z) / math.sqrt(2.0))


def packing_explicit_symmetry_fast(structure, row, frame, sulfates):
    """Independent NumPy-vectorized crystallographic symmetry oracle (no NeighborSearch)."""
    ac = _coord_helpers()
    if not structure.cell.is_crystal():
        return []
    model = structure[0]
    heme, sites, center, *_ = frame
    chain = model[row["cys_chain"]]
    sources = [
        ("loop", ac.residue_key(chain.name, res), atom)
        for res in chain
        if res.entity_type == gemmi.EntityType.Polymer and -5 <= res.seqid.num - center <= 2
        for atom in ac.atoms(res)
    ]
    sources.extend(
        ("propionate", ac.residue_key(row["chain"], heme), sites[name])
        for name in sorted(ac.PROPIONATES & sites.keys())
    )
    sources.extend(
        ("sulfate", ac.residue_key(mate, res), atom)
        for mate, res in sulfates
        for atom in ac.atoms(res)
    )
    if not sources:
        return []

    cell = structure.cell
    sg = structure.find_spacegroup()
    if sg is None:
        raise ValueError("Crystal structure has no recognizable space group")
    ops = list(sg.operations())
    orth_mat = np.array(cell.orth.mat.tolist(), dtype=float)
    frac_mat = np.array(cell.frac.mat.tolist(), dtype=float)

    src_xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for _, _, a in sources], dtype=float)
    src_min = src_xyz.min(axis=0) - ac.PACKING_CUTOFF - 0.1
    src_max = src_xyz.max(axis=0) + ac.PACKING_CUTOFF + 0.1
    src_frac = src_xyz @ frac_mat.T
    src_frac_min = src_frac.min(axis=0)
    src_frac_max = src_frac.max(axis=0)
    # Fractional padding corresponding to PACKING_CUTOFF along each reciprocal axis
    pad_frac = np.array(
        [
            ac.PACKING_CUTOFF * float(np.linalg.norm(frac_mat[i])) + 0.05
            for i in range(3)
        ],
        dtype=float,
    )

    t_meta, t_xyz = [], []
    for ch in model:
        for res in ch:
            if res.entity_type != gemmi.EntityType.Polymer:
                continue
            rk = ac.residue_key(ch.name, res)
            for a in ac.atoms(res):
                t_meta.append((ch.name, rk, a.name))
                t_xyz.append((a.pos.x, a.pos.y, a.pos.z))
    if not t_xyz:
        return []
    t_frac = np.array(t_xyz, dtype=float) @ frac_mat.T

    cutoff2 = ac.PACKING_CUTOFF * ac.PACKING_CUTOFF
    records = []
    for op_idx, op in enumerate(ops, start=1):
        rot = np.array(op.rot, dtype=float) / float(op.DEN)
        tran = np.array(op.tran, dtype=float) / float(op.DEN)
        base_frac = t_frac @ rot.T + tran
        f_min = np.floor(src_frac_min - pad_frac - base_frac.max(axis=0)).astype(int)
        f_max = np.ceil(src_frac_max + pad_frac - base_frac.min(axis=0)).astype(int)
        for dx in range(int(f_min[0]), int(f_max[0]) + 1):
            for dy in range(int(f_min[1]), int(f_max[1]) + 1):
                for dz in range(int(f_min[2]), int(f_max[2]) + 1):
                    is_same_asu = (op_idx == 1 and dx == 0 and dy == 0 and dz == 0)
                    cart = (base_frac + np.array([dx, dy, dz], dtype=float)) @ orth_mat.T
                    mask = np.all((cart >= src_min) & (cart <= src_max), axis=1)
                    idxs = np.nonzero(mask)[0]
                    if idxs.size == 0:
                        continue
                    diff = src_xyz[:, None, :] - cart[idxs][None, :, :]
                    d2 = np.einsum("ijk,ijk->ij", diff, diff)
                    si_arr, ti_arr = np.nonzero(d2 <= cutoff2)
                    sym_code = f"{op_idx}_{5 + dx}{5 + dy}{5 + dz}"
                    cat = "asu_other_chain" if is_same_asu else "symmetry_mate"
                    for si, ti in zip(si_arr.tolist(), ti_arr.tolist()):
                        tc, tr, ta = t_meta[idxs[ti]]
                        if is_same_asu and tc == chain.name:
                            continue
                        kind, src_res, src_atom = sources[si]
                        records.append(
                            (kind, src_res, src_atom.name, tr, ta, cat, sym_code, float(math.sqrt(d2[si, ti])))
                        )
    return sorted(set(records))


def _packing_records_match(pk_ns: list[tuple], pk_ex: list[tuple], tol_A: float = 1e-3) -> bool:
    """Compare NeighborSearch and explicit-symmetry contact sets on (kind..category, dist<=tol_A)."""
    # Group by (kind, src_res, src_atom, nb_res, nb_atom, category) and compare sorted distances
    by_ns: dict[tuple, list[float]] = defaultdict(list)
    by_ex: dict[tuple, list[float]] = defaultdict(list)
    for r in pk_ns:
        by_ns[r[:6]].append(r[7])
    for r in pk_ex:
        by_ex[r[:6]].append(r[7])
    if set(by_ns.keys()) != set(by_ex.keys()):
        return False
    for k in by_ns:
        d1 = sorted(by_ns[k])
        d2 = sorted(by_ex[k])
        if len(d1) != len(d2):
            return False
        if any(abs(a - b) > tol_A for a, b in zip(d1, d2)):
            return False
    return True


def find_polymer_water_bridges(structure, ch_id: str, ext_sources: list[tuple], cutoff_A: float = 3.5) -> list[dict]:
    """Find polar single-water bridges <= cutoff_A from ext_sources to external polymer partners.

    Evaluates partner atoms directly around the symmetry-transformed water position `w_pos`
    so two-operation bridges `(g1 o g2)(partner)` are never dropped or misattributed.
    """
    ac = _coord_helpers()
    clean = ac.clear_ncs_images(structure)
    model = clean[0]
    cell = clean.cell
    ns_all = gemmi.NeighborSearch(model, cell, cutoff_A + 0.5).populate(include_h=False)
    water_bridges = []

    for zone, _, src_res, atom in ext_sources:
        if atom.element.name not in ac.POLAR:
            continue
        for mark in ns_all.find_atoms(atom.pos, atom.altloc, radius=cutoff_A):
            nb = mark.to_cra(model)
            if (
                nb.residue.name != "HOH"
                or nb.atom.altloc not in ("\x00", "A")
                or nb.atom.occ <= 0
            ):
                continue
            img = cell.find_nearest_pbc_image(atom.pos, nb.atom.pos, mark.image_idx)
            d = img.dist()
            if d > cutoff_A:
                continue
            # Actual 3D position of this water copy in atom's Cartesian frame
            w_pos = cell.find_nearest_pbc_position(atom.pos, nb.atom.pos, mark.image_idx)
            for wmark in ns_all.find_atoms(w_pos, nb.atom.altloc, radius=cutoff_A):
                wnb = wmark.to_cra(model)
                if (
                    wnb.residue.entity_type != gemmi.EntityType.Polymer
                    or wnb.atom.altloc not in ("\x00", "A")
                    or wnb.atom.occ <= 0
                    or wnb.atom.element.name not in ac.POLAR
                ):
                    continue
                wimg = cell.find_nearest_pbc_image(w_pos, wnb.atom.pos, wmark.image_idx)
                wd = wimg.dist()
                if wd > cutoff_A:
                    continue
                p_pos = cell.find_nearest_pbc_position(w_pos, wnb.atom.pos, wmark.image_idx)
                # Partner is on the host chain in the host ASU iff its bridged copy coincides with ASU coordinates
                same_host_asu = (wnb.chain.name == ch_id and p_pos.dist(wnb.atom.pos) < 1e-2)
                if same_host_asu:
                    continue
                partner_in_asu = p_pos.dist(wnb.atom.pos) < 1e-2
                partner_cat = "asu_other_chain" if partner_in_asu else "symmetry_mate"
                water_bridges.append({
                    "zone": zone,
                    "src_res": src_res,
                    "src_atom": atom.name,
                    "water": ac.residue_key(nb.chain.name, nb.residue),
                    "d_src_w": round(d, 3),
                    "w_sym": img.symmetry_code(),
                    "partner_res": ac.residue_key(wnb.chain.name, wnb.residue),
                    "partner_atom": wnb.atom.name,
                    "d_w_partner": round(wd, 3),
                    "partner_category": partner_cat,
                    "partner_sym_in_src_frame": wimg.symmetry_code(),
                })

    wb_seen, wb_uniq = set(), []
    for wb in water_bridges:
        k = (wb["src_res"], wb["src_atom"], wb["water"], wb["w_sym"], wb["partner_res"], wb["partner_atom"], wb["partner_sym_in_src_frame"])
        if k not in wb_seen:
            wb_seen.add(k)
            wb_uniq.append(wb)
    return wb_uniq


def inspect_cif_ncs_restraints(cif_path: Path) -> dict:
    """Check an mmCIF file for crystallographic NCS refinement restraints and NCS operators."""
    doc = gemmi.cif.read(str(cif_path))
    block = doc.sole_block()
    restr_ncs = block.find_values("_refine_ls_restr_ncs.dom_id")
    ncs_oper = block.find_values("_struct_ncs_oper.id")
    ncs_dom = block.find_values("_struct_ncs_dom.id")
    return {
        "refine_ls_restr_ncs_rows": len(restr_ncs),
        "struct_ncs_oper_rows": len(ncs_oper),
        "struct_ncs_dom_rows": len(ncs_dom),
    }


def extended_8e83_audit(structure, rows_8e83: list[dict], frames_8e83: dict, cif_path: Path | None = None) -> dict:
    """Extended Chain A vs. Chain B proximal (Cys-15..+20, HEM, proximal SO4), polymer water-bridge, and min-distance audit."""
    ac = _coord_helpers()
    clean = ac.clear_ncs_images(structure)
    model = clean[0]
    cell = clean.cell
    ns_all = gemmi.NeighborSearch(model, cell, 15.0).populate(include_h=False)
    report: dict = {}
    if cif_path is not None:
        report["ncs_restraint_metadata"] = inspect_cif_ncs_restraints(cif_path)

    for row in rows_8e83:
        ch_id = row["cys_chain"]
        frame = frames_8e83[ch_id]
        heme, sites, center, *_ = frame
        _, _, sulfates = ac.contacts(model, row, frame)
        chain = model[ch_id]
        polymer = [res for res in chain if res.entity_type == gemmi.EntityType.Polymer]

        ext_sources = []
        for res in polymer:
            off = res.seqid.num - center
            if -15 <= off <= 20:
                zone = (
                    "cys_loop(-5..+2)" if -5 <= off <= 2
                    else ("pre_loop(-15..-6)" if off < -5 else ("l_helix(+3..+14)" if 3 <= off <= 14 else "post_l(+15..+20)"))
                )
                for a in ac.atoms(res):
                    ext_sources.append((zone, off, ac.residue_key(ch_id, res), a))
        for a in sites.values():
            ext_sources.append(("heme_full", 0, ac.residue_key(row["chain"], heme), a))
        for mate, sres in sulfates:
            for a in ac.atoms(sres):
                ext_sources.append(("sulfate", 0, ac.residue_key(mate, sres), a))

        seen_40, seen_50 = set(), set()
        ext_hits_40, ext_hits_50 = [], []
        best_asu, best_sym = (999.0, None), (999.0, None)

        for zone, off, src_res, atom in ext_sources:
            for mark in ns_all.find_atoms(atom.pos, atom.altloc, radius=15.0):
                nb = mark.to_cra(model)
                if nb.residue.entity_type != gemmi.EntityType.Polymer or nb.atom.altloc not in ("\x00", "A") or nb.atom.occ <= 0:
                    continue
                img = cell.find_nearest_pbc_image(atom.pos, nb.atom.pos, mark.image_idx)
                d = img.dist()
                if img.same_asu() and nb.chain.name == ch_id:
                    continue
                cat = "asu_other_chain" if img.same_asu() else "symmetry_mate"
                sym_code = img.symmetry_code()
                nb_res = ac.residue_key(nb.chain.name, nb.residue)
                rec = {
                    "zone": zone,
                    "cys_offset": off,
                    "src_res": src_res,
                    "src_atom": atom.name,
                    "nb_res": nb_res,
                    "nb_atom": nb.atom.name,
                    "category": cat,
                    "sym_code": sym_code,
                    "dist_A": round(d, 3),
                }
                if img.same_asu() and d < best_asu[0]:
                    best_asu = (d, rec)
                elif (not img.same_asu()) and d < best_sym[0]:
                    best_sym = (d, rec)
                dedup_key = (zone, src_res, atom.name, nb_res, nb.atom.name, sym_code)
                if d <= 5.0 and dedup_key not in seen_50:
                    seen_50.add(dedup_key)
                    ext_hits_50.append(rec)
                if d <= 4.0 and dedup_key not in seen_40:
                    seen_40.add(dedup_key)
                    ext_hits_40.append(rec)

        wb_uniq = find_polymer_water_bridges(clean, ch_id, ext_sources, cutoff_A=3.5)

        # Whole-chain packing summary at <= 4.0 A
        whole_asu_pairs, whole_sym_pairs = set(), set()
        for res in polymer:
            rkey = ac.residue_key(ch_id, res)
            for a in ac.atoms(res):
                for mark in ns_all.find_atoms(a.pos, a.altloc, radius=4.0):
                    nb = mark.to_cra(model)
                    if nb.residue.entity_type != gemmi.EntityType.Polymer or nb.atom.altloc not in ("\x00", "A") or nb.atom.occ <= 0:
                        continue
                    img = cell.find_nearest_pbc_image(a.pos, nb.atom.pos, mark.image_idx)
                    if (img.same_asu() and nb.chain.name == ch_id) or img.dist() > 4.0:
                        continue
                    pair = (rkey, ac.residue_key(nb.chain.name, nb.residue))
                    (whole_asu_pairs if img.same_asu() else whole_sym_pairs).add(pair)

        report[ch_id] = {
            "cys_resnum": center,
            "ext_contacts_4_0A_count": len(ext_hits_40),
            "ext_contacts_4_0A_by_zone": {z: sum(1 for r in ext_hits_40 if r["zone"] == z) for z in sorted({r["zone"] for r in ext_hits_40})},
            "ext_contacts_5_0A_count": len(ext_hits_50),
            "ext_contacts_5_0A_by_zone": {z: sum(1 for r in ext_hits_50 if r["zone"] == z) for z in sorted({r["zone"] for r in ext_hits_50})},
            "closest_asu_other_chain": best_asu[1],
            "closest_symmetry_mate": best_sym[1],
            "water_bridges_3_5A_polymer_count": len(wb_uniq),
            "water_bridges_3_5A_polymer": wb_uniq,
            "whole_chain_asu_res_pairs_4_0A": len(whole_asu_pairs),
            "whole_chain_sym_res_pairs_4_0A": len(whole_sym_pairs),
            "ext_contacts_4_0A_top15": sorted(ext_hits_40, key=lambda r: (r["dist_A"], r["zone"], r["src_res"]))[:15],
        }
    return report


def summarize_packing_rows(chain_rows: list[dict]) -> dict:
    """Pure offline summary builder from per-chain packing rows (crystal background chains only)."""
    bg = [r for r in chain_rows if not int(r["is_8e83"])]
    non_crystal_bg = [r for r in bg if not int(r["is_crystal"])]
    unaligned_bg = [r for r in bg if int(r["is_crystal"]) and str(r["heme_tilt_deg"]) in ("", "NA")]
    bg_crystal_valid = [r for r in bg if int(r["is_crystal"]) and str(r["heme_tilt_deg"]) not in ("", "NA")]
    blank_uniprot_bg = [r for r in bg_crystal_valid if not r["cyp_uniprot"]]

    def summarize_split(rows_sub: list[dict], pred_key: str, label: str) -> dict:
        pos = [r for r in rows_sub if int(r[pred_key])]
        neg = [r for r in rows_sub if not int(r[pred_key])]
        pt = [float(r["heme_tilt_deg"]) for r in pos]
        nt = [float(r["heme_tilt_deg"]) for r in neg]
        pf = [float(r["fe_shift_A"]) for r in pos]
        nf = [float(r["fe_shift_A"]) for r in neg]
        _, p_tilt = mann_whitney_u_normal_approx(pt, nt)
        _, p_fe = mann_whitney_u_normal_approx(pf, nf)
        return {
            "label": label,
            "n_pos": len(pos),
            "n_neg": len(neg),
            "pct_pos": round(100.0 * len(pos) / len(rows_sub), 2) if rows_sub else 0.0,
            "pos_tilt_med": round(statistics.median(pt), 3) if pt else None,
            "pos_tilt_max": round(max(pt), 3) if pt else None,
            "neg_tilt_med": round(statistics.median(nt), 3) if nt else None,
            "neg_tilt_max": round(max(nt), 3) if nt else None,
            "mw_p_tilt": None if p_tilt is None else round(p_tilt, 4),
            "pos_fe_med": round(statistics.median(pf), 4) if pf else None,
            "pos_fe_max": round(max(pf), 4) if pf else None,
            "neg_fe_med": round(statistics.median(nf), 4) if nf else None,
            "neg_fe_max": round(max(nf), 4) if nf else None,
            "mw_p_fe": None if p_fe is None else round(p_fe, 4),
        }

    by_uni = defaultdict(list)
    for r in bg_crystal_valid:
        if r["cyp_uniprot"]:
            by_uni[r["cyp_uniprot"]].append(r)
    rep_crystal = [min(grp, key=lambda r: (float(r["res_A"]), r["pdb_id"], r["chain"])) for grp in by_uni.values()]

    paired = {}
    for flag_key, out_name in (
        ("packing_any", "within_enzyme_paired_any_packing"),
        ("packing_any_arg", "within_enzyme_paired_cysloop_arg_packing"),
    ):
        pairs = []
        for uni, grp in sorted(by_uni.items()):
            pos_e, neg_e = defaultdict(list), defaultdict(list)
            for r in grp:
                (pos_e if int(r[flag_key]) else neg_e)[r["pdb_id"]].append(r)
            if pos_e and neg_e:
                p_t = statistics.median([statistics.median([float(x["heme_tilt_deg"]) for x in v]) for v in pos_e.values()])
                n_t = statistics.median([statistics.median([float(x["heme_tilt_deg"]) for x in v]) for v in neg_e.values()])
                p_f = statistics.median([statistics.median([float(x["fe_shift_A"]) for x in v]) for v in pos_e.values()])
                n_f = statistics.median([statistics.median([float(x["fe_shift_A"]) for x in v]) for v in neg_e.values()])
                pairs.append({
                    "uniprot": uni,
                    "n_pos_entries": len(pos_e),
                    "n_neg_entries": len(neg_e),
                    "delta_tilt_deg": round(p_t - n_t, 3),
                    "delta_fe_A": round(p_f - n_f, 4),
                })
        dt = [x["delta_tilt_deg"] for x in pairs]
        df = [x["delta_fe_A"] for x in pairs]
        paired[out_name] = {
            "n_enzymes": len(pairs),
            "median_delta_tilt_deg": round(statistics.median(dt), 3) if dt else None,
            "min_delta_tilt_deg": min(dt) if dt else None,
            "max_delta_tilt_deg": max(dt) if dt else None,
            "wilcoxon_p_tilt": round(exact_wilcoxon_signed_rank(dt)[1], 4) if dt else None,
            "median_delta_fe_A": round(statistics.median(df), 4) if df else None,
            "min_delta_fe_A": min(df) if df else None,
            "max_delta_fe_A": max(df) if df else None,
            "wilcoxon_p_fe": round(exact_wilcoxon_signed_rank(df)[1], 4) if df else None,
        }

    return {
        "evidence_tier": "E1",
        "total_chains": len(chain_rows),
        "bg_chains_total": len(bg),
        "bg_chains_crystal_aligned": len(bg_crystal_valid),
        "n_non_crystal_excluded": len(non_crystal_bg),
        "non_crystal_excluded_chains": [f"{r['pdb_id']}:{r['chain']}" for r in non_crystal_bg],
        "n_unaligned_excluded": len(unaligned_bg),
        "unaligned_excluded_chains": [f"{r['pdb_id']}:{r['chain']}" for r in unaligned_bg],
        "n_blank_uniprot_crystal_chains": len(blank_uniprot_bg),
        "n_crystal_uniprot_enzymes": len(rep_crystal),
        "chain_level": {
            "any_prox_packing": summarize_split(bg_crystal_valid, "packing_any", "bg_crystal_chains_any_packing"),
            "sym_mate_packing": summarize_split(bg_crystal_valid, "packing_any_sym", "bg_crystal_chains_sym_mate"),
            "cysloop_arg_packing": summarize_split(bg_crystal_valid, "packing_any_arg", "bg_crystal_chains_cysloop_arg"),
        },
        "enzyme_rep_crystal": {
            "any_prox_packing": summarize_split(rep_crystal, "packing_any", "rep_crystal_any_packing"),
            "cysloop_arg_packing": summarize_split(rep_crystal, "packing_any_arg", "rep_crystal_cysloop_arg"),
        },
        **paired,
    }


def main():
    ap = argparse.ArgumentParser(description="Run ACBC-R04b 511-chain crystal-packing background & 8E83 Chain-B extended lattice audit.")
    ap.add_argument("--structures-dir", type=Path, action="append", required=True, help="Directory containing RCSB .cif.gz/.cif files (repeatable)")
    ap.add_argument("--verify-manifest", type=Path, default=None, help="Verify every .cif.gz SHA-256 against ACBC/coordinate_manifest.tsv (fail-closed)")
    ap.add_argument("--out-dir", type=Path, default=REPO / "ACBC")
    args = ap.parse_args()

    t0 = time.time()
    ac = _coord_helpers()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    expected_hashes = ac.load_manifest(args.verify_manifest) if args.verify_manifest is not None else None
    rows = atlas()

    by_pdb = defaultdict(list)
    for r in rows:
        by_pdb[r["pdb_id"]].append(r)

    missing, ncs_cleared_pdbs = [], []
    chain_rows = []
    manifest_entries_checked = 0
    oracle_checked, oracle_mismatches = 0, 0
    report_8e83 = None

    for pdb in sorted(by_pdb):
        cif_path = find_cif(args.structures_dir, pdb, allow_uncompressed=(expected_hashes is None))
        if cif_path is None:
            missing.append(pdb)
            continue
        if expected_hashes is not None:
            digest = hashlib.sha256(cif_path.read_bytes()).hexdigest()
            exp = expected_hashes.get(pdb)
            if exp != digest:
                raise ValueError(f"SHA-256 mismatch for {pdb} ({cif_path.name}): got {digest}, expected {exp}")
            manifest_entries_checked += 1

        st_raw = gemmi.read_structure(str(cif_path))
        st_raw.setup_entities()
        if len(st_raw.ncs) > 0:
            ncs_cleared_pdbs.append(pdb)
        st = ac.clear_ncs_images(st_raw)
        model = st[0]
        is_crystal = int(st.cell.is_crystal())

        frames_this = {}
        for row in by_pdb[pdb]:
            frame = ac.prepare(model, row)
            frames_this[row["cys_chain"]] = frame
            _, _, sulfates = ac.contacts(model, row, frame)
            pk = ac.packing(st, row, frame, sulfates)

            _, _, center, *_ = frame
            ch = model[row["cys_chain"]]
            # ac.packing() searches Cys-5..+2 polymer residues, heme propionates, and proximal sulfates
            loop_args = {
                ac.residue_key(ch.name, res)
                for res in ch
                if res.entity_type == gemmi.EntityType.Polymer and res.name == "ARG" and -5 <= res.seqid.num - center <= 2
            }

            n_all = len(pk)
            n_sym = sum(1 for r in pk if r[5] == "symmetry_mate")
            n_asu = sum(1 for r in pk if r[5] == "asu_other_chain")
            n_loop = sum(1 for r in pk if r[0] == "loop")
            n_prop = sum(1 for r in pk if r[0] == "propionate")
            n_so4 = sum(1 for r in pk if r[0] == "sulfate")
            n_arg = sum(1 for r in pk if r[1] in loop_args)
            n_arg_sym = sum(1 for r in pk if r[1] in loop_args and r[5] == "symmetry_mate")
            min_dist = round(min(r[7] for r in pk), 3) if pk else ""

            if is_crystal:
                pk_oracle = packing_explicit_symmetry_fast(st, row, frame, sulfates)
                oracle_checked += 1
                if not _packing_records_match(pk, pk_oracle):
                    oracle_mismatches += 1
                    print(f"[ORACLE_DIFF] {pdb} {row['chain']}: ns={len(pk)} ex={len(pk_oracle)}", flush=True)

            tilt_val = float(row["heme_tilt_vs_5ylw_deg"]) if row["heme_tilt_vs_5ylw_deg"] not in ("", "NA") else None
            fe_val = float(row["fe_shift_vs_5ylw_A"]) if row["fe_shift_vs_5ylw_A"] not in ("", "NA") else None
            cys_ang = float(row["heme_loop_angle_deg"]) if row.get("heme_loop_angle_deg") not in ("", "NA", None) else None
            lh_ang = float(row["heme_lhelix_angle_deg"]) if row.get("heme_lhelix_angle_deg") not in ("", "NA", None) else None

            chain_rows.append({
                "pdb_id": pdb,
                "chain": row["chain"],
                "cys_chain": row["cys_chain"],
                "cyp_uniprot": row["cyp_uniprot"],
                "res_A": float(row["res_A"]),
                "is_8e83": int(pdb == "8E83"),
                "is_crystal": is_crystal,
                "so4_near_cys_loop": int(flag(row, "so4_near_cys_loop")),
                "heme_tilt_deg": "" if tilt_val is None else round(tilt_val, 3),
                "fe_shift_A": "" if fe_val is None else round(fe_val, 4),
                "fe_sg_A": float(row["fe_sg_A"]),
                "heme_normal_to_cys_loop_deg": "" if cys_ang is None else round(cys_ang, 2),
                "heme_normal_to_l_helix_deg": "" if lh_ang is None else round(lh_ang, 2),
                "packing_contacts_total": n_all,
                "packing_sym_mate": n_sym,
                "packing_asu_other": n_asu,
                "packing_loop": n_loop,
                "packing_propionate": n_prop,
                "packing_sulfate": n_so4,
                "packing_prox_arg": n_arg,
                "packing_prox_arg_sym": n_arg_sym,
                "packing_any": int(n_all > 0),
                "packing_any_sym": int(n_sym > 0),
                "packing_any_arg": int(n_arg > 0),
                "min_packing_dist_A": min_dist,
            })

        if pdb == "8E83":
            report_8e83 = extended_8e83_audit(st, by_pdb[pdb], frames_this, cif_path=cif_path)

    if missing:
        raise RuntimeError(f"Missing {len(missing)} structures: {missing}")

    tsv_out = args.out_dir / "packing_background_511.tsv"
    with tsv_out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(chain_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(chain_rows)

    summary = summarize_packing_rows(chain_rows)
    summary.update({
        "elapsed_sec": round(time.time() - t0, 1),
        "manifest_verified": expected_hashes is not None,
        "manifest_entries_checked": manifest_entries_checked,
        "ncs_cleared_pdbs": sorted(ncs_cleared_pdbs),
        "oracle_checked_chains": oracle_checked,
        "oracle_mismatches": oracle_mismatches,
        "extended_8e83": report_8e83,
    })
    (args.out_dir / "packing_background_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    print(
        f"[DONE in {summary['elapsed_sec']}s] chains={len(chain_rows)} "
        f"manifest_verified={summary['manifest_verified']}({manifest_entries_checked}) "
        f"ncs_cleared={ncs_cleared_pdbs} oracle={oracle_checked} mismatches={oracle_mismatches}"
    )
    if oracle_mismatches != 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
