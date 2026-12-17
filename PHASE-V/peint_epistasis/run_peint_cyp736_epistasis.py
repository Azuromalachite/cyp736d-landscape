"""PEINT (peint.ckpt, vep.ckpt) and base ESM-2 150M site-456 / Step-2 epistasis pilot.

Requires an external GPU environment (e.g., WS2 `peint_ws2`) with `torch>=2.4`,
`fair-esm>=2.0.0`, and `peint==0.1.0` (pinned Zenodo tag `zenodo-23315010` +
`peint_checkpoints.tar.zst` containing `peint.ckpt` and `vep.ckpt`) installed.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import time
import torch
from peint.models import load_peint_model


def read_fasta(path: pathlib.Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    cur: str | None = None
    buf: list[str] = []
    with path.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                cur = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
        if cur is not None:
            seqs[cur] = "".join(buf)
    return seqs


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--alignment-fasta", type=pathlib.Path, required=True,
                    help="Aligned 261-taxon expanded_full.aln.fasta.")
    ap.add_argument("--checkpoint-dir", type=pathlib.Path, required=True,
                    help="Directory containing peint.ckpt and vep.ckpt.")
    ap.add_argument("--out-dir", type=pathlib.Path,
                    default=pathlib.Path("PHASE-V/peint_epistasis"),
                    help="Output directory for peint_epistasis_summary.json.")
    ap.add_argument("--device", default="auto", choices=["auto", "cuda", "cpu"])
    return ap.parse_args()


def mutate(seq: str, subs: dict[int, str]) -> str:
    arr = list(seq)
    for pos1, aa in subs.items():
        arr[pos1 - 1] = aa
    return "".join(arr)


def main() -> None:
    args = parse_args()
    t0 = time.time()
    device = torch.device("cuda" if (args.device == "auto" and torch.cuda.is_available()) or args.device == "cuda" else "cpu")
    args.out_dir.mkdir(parents=True, exist_ok=True)

    aln = read_fasta(args.alignment_fasta)
    bc_aln = aln["WYV92565.1"]
    bc_seq = bc_aln.replace("-", "")
    assert (
        bc_seq[325] == "V" and bc_seq[326] == "F" and bc_seq[390] == "L"
        and bc_seq[393] == "V" and bc_seq[394] == "I" and bc_seq[455] == "S" and bc_seq[463] == "C"
    )

    bc_pos_to_col: dict[int, int] = {}
    p = 0
    for col, ch in enumerate(bc_aln):
        if ch != "-":
            p += 1
            bc_pos_to_col[p] = col

    def map_site_in_seq(seq_id: str, bc_pos: int) -> tuple[int | None, str]:
        s_aln = aln[seq_id]
        target_col = bc_pos_to_col[bc_pos]
        idx = -1
        for col, ch in enumerate(s_aln):
            if ch != "-":
                idx += 1
            if col == target_col:
                return (idx if ch != "-" else None), ch
        return None, "-"

    step2 = {326: "V", 327: "F", 391: "L", 394: "V", 395: "I"}
    anc_d = {326: "A", 327: "S", 391: "S", 394: "L", 395: "F"}
    states = {
        "P_anc": mutate(bc_seq, {**anc_d, 456: "P"}),
        "S_anc": mutate(bc_seq, {**anc_d, 456: "S"}),
        "T_anc": mutate(bc_seq, {**anc_d, 456: "T"}),
        "Y_anc": mutate(bc_seq, {**anc_d, 456: "Y"}),
        "P_step2": mutate(bc_seq, {**step2, 456: "P"}),
        "S_step2": mutate(bc_seq, {**step2, 456: "S"}),
        "T_step2": mutate(bc_seq, {**step2, 456: "T"}),
        "Y_step2": mutate(bc_seq, {**step2, 456: "Y"}),
    }

    naturals = [
        ("BcIFS_WT",       "WYV92565.1",                                   "Iris_domestica (Step-2, VF|LVI|S456)"),
        ("Imac_Step2_Y",   "WGS_GCA_036927545.1_12_Iris_macrosiphon",      "Iris_macrosiphon (Step-2, VF|LVI|Y456)"),
        ("Eleuth_Step1_S", "WGS_GCA_051016665.1_12_Eleutherine_latifolia", "Eleutherine_latifolia (Step-1, AS|SLF|S456)"),
        ("Crocus_P456",    "WGS_GCA_966184185.1_26_Crocus_tommasinianus",  "Crocus_tommasinianus (Crocoideae, AS|SLF|P456)"),
    ]
    aa20 = list("ACDEFGHIKLMNPQRSTVWY")
    nat_info = {}
    for label, sid, desc in naturals:
        idx0, wt_aa = map_site_in_seq(sid, 456)
        raw = aln[sid].replace("-", "")
        assert idx0 is not None and raw[idx0] == wt_aa
        nat_info[label] = {"sid": sid, "desc": desc, "seq": raw, "idx0": idx0, "wt_aa": wt_aa}

    summary: dict[str, dict] = {"epistasis_2x2": {}, "site456_scan": {}}

    for ckpt_name in ["peint.ckpt", "vep.ckpt"]:
        model, _ = load_peint_model(args.checkpoint_dir / ckpt_name, device=device, model_type="evaluator")
        epi_res = {}
        for t_val in [0.1, 0.3, 0.5, 1.0]:
            def score_from(src_k: str, tgt_keys: list[str]) -> dict[str, float]:
                nlls = model.evaluate_likelihood(
                    x=states[src_k], y=[states[k] for k in tgt_keys],
                    t=[t_val] * len(tgt_keys), device=device, batch_size=16,
                )
                return {k: float(-v) for k, v in zip(tgt_keys, nlls)}

            from_p_anc = score_from("P_anc", ["P_anc", "S_anc", "T_anc", "Y_anc", "P_step2", "S_step2"])
            from_s_anc = score_from("S_anc", ["S_anc", "P_anc", "T_anc", "Y_anc", "S_step2"])
            from_y_anc = score_from("Y_anc", ["Y_anc", "Y_step2"])
            from_p_s2 = score_from("P_step2", ["P_step2", "S_step2", "Y_step2"])
            from_s_s2 = score_from("S_step2", ["S_step2", "P_step2", "T_step2", "Y_step2"])

            d_step2_on_p = from_p_anc["P_step2"] - from_p_anc["P_anc"]
            d_step2_on_s = from_s_anc["S_step2"] - from_s_anc["S_anc"]
            d_step2_on_y = from_y_anc["Y_step2"] - from_y_anc["Y_anc"]
            epi_res[str(t_val)] = {
                "d_step2_on_P": round(d_step2_on_p, 4),
                "d_step2_on_S": round(d_step2_on_s, 4),
                "d_step2_on_Y": round(d_step2_on_y, 4),
                "dd_epistasis_S_minus_P": round(d_step2_on_s - d_step2_on_p, 4),
                "d_PtoS_on_anc": round(from_p_anc["S_anc"] - from_p_anc["P_anc"], 4),
                "d_PtoS_on_step2": round(from_p_s2["S_step2"] - from_p_s2["P_step2"], 4),
                "d_StoY_on_anc": round(from_s_anc["Y_anc"] - from_s_anc["S_anc"], 4),
                "d_StoY_on_step2": round(from_s_s2["Y_step2"] - from_s_s2["S_step2"], 4),
            }
        summary["epistasis_2x2"][ckpt_name] = epi_res

        scan_res = {}
        for label, info in nat_info.items():
            seq, idx0, wt_aa = info["seq"], info["idx0"], info["wt_aa"]
            muts = [seq[:idx0] + aa + seq[idx0 + 1:] for aa in aa20]
            nlls = model.evaluate_likelihood(x=seq, y=muts, t=[1.0] * 20, device=device, batch_size=20)
            scores = {aa: float(-v) for aa, v in zip(aa20, nlls)}
            wt_sc = scores[wt_aa]
            deltas = {aa: round(scores[aa] - wt_sc, 4) for aa in aa20}
            ranked = sorted(deltas.items(), key=lambda kv: kv[1], reverse=True)
            scan_res[label] = {"wt_aa": wt_aa, "deltas": deltas, "top6": ranked[:6]}
        summary["site456_scan"][ckpt_name] = scan_res

        del model
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

    import esm  # type: ignore

    esm_model, alphabet = esm.pretrained.esm2_t30_150M_UR50D()
    esm_model = esm_model.eval().to(device)
    batch_converter = alphabet.get_batch_converter()
    esm_scan = {}
    with torch.no_grad():
        for label, info in nat_info.items():
            seq, idx0, wt_aa = info["seq"], info["idx0"], info["wt_aa"]
            _, _, toks = batch_converter([(label, seq)])
            toks = toks.to(device)
            toks[0, idx0 + 1] = alphabet.mask_idx
            logits = esm_model(toks)["logits"][0, idx0 + 1]
            logp = torch.log_softmax(logits, dim=-1)
            wt_lp = float(logp[alphabet.get_idx(wt_aa)].item())
            deltas = {aa: round(float(logp[alphabet.get_idx(aa)].item()) - wt_lp, 4) for aa in aa20}
            ranked = sorted(deltas.items(), key=lambda kv: kv[1], reverse=True)
            esm_scan[label] = {"wt_aa": wt_aa, "deltas": deltas, "top6": ranked[:6]}
    summary["site456_scan"]["esm2_150m_masked_marginal"] = esm_scan

    out_json = args.out_dir / "peint_epistasis_summary.json"
    out_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[DONE] Finished in {time.time() - t0:.1f}s -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
