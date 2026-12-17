import csv, json, pathlib, re, time
import numpy as np
import torch
from peint.models import load_peint_model

t0 = time.time()
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
print(f"[INFO] Device: {device} ({torch.cuda.get_device_name(0) if torch.cuda.is_available() else 'cpu'})", flush=True)

OUT_DIR = pathlib.Path.home() / "cyp736d-landscape" / "results" / "peint-epistasis"
OUT_DIR.mkdir(parents=True, exist_ok=True)
CKPT_DIR = pathlib.Path.home() / "work" / "peint_pilot" / "peint" / "peint" / "model_checkpoints"

def read_fasta(path):
    seqs, cur, buf = {}, None, []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line: continue
            if line.startswith(">"):
                if cur is not None: seqs[cur] = "".join(buf)
                cur = line[1:].split()[0]; buf = []
            else:
                buf.append(line)
        if cur is not None: seqs[cur] = "".join(buf)
    return seqs

# Load real natural sequences from our aligned 261-taxon panel
aln = read_fasta(pathlib.Path.home() / "cyp736d-landscape/results/phase-v-ml-expanded/expanded_full.aln.fasta")
bc_aln = aln["WYV92565.1"]
bc_seq = bc_aln.replace("-", "")
assert bc_seq[325] == "V" and bc_seq[326] == "F" and bc_seq[390] == "L" and bc_seq[393] == "V" and bc_seq[394] == "I" and bc_seq[455] == "S" and bc_seq[463] == "C", "BcIFS site verification failed!"

# Map BcIFS 1-based positions to alignment columns, then to 0-based ungapped index in each target sequence
bc_pos_to_col = {}
p = 0
for col, ch in enumerate(bc_aln):
    if ch != "-":
        p += 1
        bc_pos_to_col[p] = col

def map_site_in_seq(seq_id, bc_pos):
    s_aln = aln[seq_id]
    target_col = bc_pos_to_col[bc_pos]
    idx = -1
    for col, ch in enumerate(s_aln):
        if ch != "-":
            idx += 1
        if col == target_col:
            return (idx if ch != "-" else None), ch
    return None, "-"

def mutate(seq, subs):
    arr = list(seq)
    for pos1, aa in subs.items():
        arr[pos1 - 1] = aa
    return "".join(arr)

# 1. Exact 6 combinatorial states on BcIFS scaffold (Step-1 site 456 x Step-2 distal 5 sites)
STEP2 = {326: "V", 327: "F", 391: "L", 394: "V", 395: "I"}
ANC_D = {326: "A", 327: "S", 391: "S", 394: "L", 395: "F"}
STATES = {
    "P_anc":   mutate(bc_seq, {**ANC_D, 456: "P"}),
    "S_anc":   mutate(bc_seq, {**ANC_D, 456: "S"}),
    "T_anc":   mutate(bc_seq, {**ANC_D, 456: "T"}),
    "Y_anc":   mutate(bc_seq, {**ANC_D, 456: "Y"}),
    "P_step2": mutate(bc_seq, {**STEP2, 456: "P"}),
    "S_step2": mutate(bc_seq, {**STEP2, 456: "S"}),  # WT BcIFS
    "T_step2": mutate(bc_seq, {**STEP2, 456: "T"}),
    "Y_step2": mutate(bc_seq, {**STEP2, 456: "Y"}),  # Limniris Y456
}

# 2. Four real natural orthologs across Asparagales/Iridaceae for 20-AA site-456 scan
NATURALS = [
    ("BcIFS_WT",       "WYV92565.1",                                   "Iris_domestica (Step-2, VF|LVI|S456)"),
    ("Imac_Step2_Y",   "WGS_GCA_036927545.1_12_Iris_macrosiphon",      "Iris_macrosiphon (Step-2, VF|LVI|Y456)"),
    ("Eleuth_Step1_S", "WGS_GCA_051016665.1_12_Eleutherine_latifolia", "Eleutherine_latifolia (Step-1, AS|SLF|S456)"),
    ("Crocus_P456",    "WGS_GCA_966184185.1_26_Crocus_tommasinianus",  "Crocus_tommasinianus (Crocoideae, AS|SLF|P456)"),
]
AA20 = list("ACDEFGHIKLMNPQRSTVWY")
nat_info = {}
for label, sid, desc in NATURALS:
    idx0, wt_aa = map_site_in_seq(sid, 456)
    raw = aln[sid].replace("-", "")
    assert raw[idx0] == wt_aa, f"Site mismatch for {label}"
    nat_info[label] = {"sid": sid, "desc": desc, "seq": raw, "idx0": idx0, "wt_aa": wt_aa}
    print(f"[SEQ] {label:16s} len={len(raw)} site456_idx1={idx0+1} wt_aa={wt_aa} ({desc})", flush=True)

summary = {"epistasis_2x2": {}, "site456_scan": {}}

for ckpt_name in ["peint.ckpt", "vep.ckpt"]:
    ckpt_path = CKPT_DIR / ckpt_name
    print(f"\n[MODEL] Loading {ckpt_name}...", flush=True)
    model, vocab = load_peint_model(ckpt_path, device=device, model_type="evaluator")

    # Part A: 2x2 Epistatic transition matrix across evolutionary times t
    epi_res = {}
    for t_val in [0.1, 0.3, 0.5, 1.0]:
        # Evaluate log P(target | source, t) = -NLL
        def score_from(src_k, tgt_keys):
            nlls = model.evaluate_likelihood(
                x=STATES[src_k],
                y=[STATES[k] for k in tgt_keys],
                t=[t_val] * len(tgt_keys),
                device=device,
                batch_size=16,
            )
            return {k: float(-v) for k, v in zip(tgt_keys, nlls)}

        from_P_anc = score_from("P_anc", ["P_anc", "S_anc", "T_anc", "Y_anc", "P_step2", "S_step2"])
        from_S_anc = score_from("S_anc", ["S_anc", "P_anc", "T_anc", "Y_anc", "S_step2"])
        from_Y_anc = score_from("Y_anc", ["Y_anc", "Y_step2"])
        from_P_s2  = score_from("P_step2", ["P_step2", "S_step2", "Y_step2"])
        from_S_s2  = score_from("S_step2", ["S_step2", "P_step2", "T_step2", "Y_step2"])

        # Relative log-likelihood cost of adding the 5 Step-2 distal mutations (normalized to self-transition)
        d_step2_on_P = from_P_anc["P_step2"] - from_P_anc["P_anc"]
        d_step2_on_S = from_S_anc["S_step2"] - from_S_anc["S_anc"]
        d_step2_on_Y = from_Y_anc["Y_step2"] - from_Y_anc["Y_anc"]
        dd_S_vs_P = d_step2_on_S - d_step2_on_P  # >0 means S456 epistatically buffers Step-2 vs P456

        # Relative cost of P456->S456 on ancestral vs Step-2 background
        d_PtoS_anc = from_P_anc["S_anc"] - from_P_anc["P_anc"]
        d_PtoS_s2  = from_P_s2["S_step2"] - from_P_s2["P_step2"]
        # Relative cost of S456->Y456 on ancestral vs Step-2 background
        d_StoY_anc = from_S_anc["Y_anc"] - from_S_anc["S_anc"]
        d_StoY_s2  = from_S_s2["Y_step2"] - from_S_s2["S_step2"]

        epi_res[str(t_val)] = {
            "d_step2_on_P": round(d_step2_on_P, 4),
            "d_step2_on_S": round(d_step2_on_S, 4),
            "d_step2_on_Y": round(d_step2_on_Y, 4),
            "dd_epistasis_S_minus_P": round(dd_S_vs_P, 4),
            "d_PtoS_on_anc": round(d_PtoS_anc, 4),
            "d_PtoS_on_step2": round(d_PtoS_s2, 4),
            "d_StoY_on_anc": round(d_StoY_anc, 4),
            "d_StoY_on_step2": round(d_StoY_s2, 4),
        }
        print(
            f"  [{ckpt_name} t={t_val:.1f}] Step2(on P)={d_step2_on_P:+.3f}  Step2(on S)={d_step2_on_S:+.3f}  "
            f"Step2(on Y)={d_step2_on_Y:+.3f}  dd(S-P)={dd_S_vs_P:+.3f} | "
            f"P->S(anc={d_PtoS_anc:+.3f}, s2={d_PtoS_s2:+.3f}) | S->Y(anc={d_StoY_anc:+.3f}, s2={d_StoY_s2:+.3f})",
            flush=True
        )
    summary["epistasis_2x2"][ckpt_name] = epi_res

    # Part B: Full 20-AA scan at site 456 on 4 real natural orthologs (t=1.0)
    scan_res = {}
    for label, info in nat_info.items():
        seq, idx0, wt_aa = info["seq"], info["idx0"], info["wt_aa"]
        muts = [seq[:idx0] + aa + seq[idx0+1:] for aa in AA20]
        nlls = model.evaluate_likelihood(x=seq, y=muts, t=[1.0]*20, device=device, batch_size=20)
        scores = {aa: float(-v) for aa, v in zip(AA20, nlls)}
        wt_sc = scores[wt_aa]
        deltas = {aa: round(scores[aa] - wt_sc, 4) for aa in AA20}
        ranked = sorted(deltas.items(), key=lambda kv: kv[1], reverse=True)
        top6 = ", ".join(f"{aa}:{val:+.2f}" for aa, val in ranked[:6])
        key4 = " ".join(f"{aa}={deltas[aa]:+.2f}(#{[a for a,_ in ranked].index(aa)+1})" for aa in ["P", "S", "T", "Y"])
        print(f"  [{ckpt_name} 456-scan] {label:15s} (WT={wt_aa}): {key4} | top6: {top6}", flush=True)
        scan_res[label] = {"wt_aa": wt_aa, "deltas": deltas, "top6": ranked[:6]}
    summary["site456_scan"][ckpt_name] = scan_res

    del model
    torch.cuda.empty_cache()

# Part C: Base ESM-2 150M masked-marginal negative control on the 4 real natural orthologs
print("\n[MODEL] Running base ESM-2 150M masked-marginal control at site 456...", flush=True)
import esm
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
        deltas = {aa: round(float(logp[alphabet.get_idx(aa)].item()) - wt_lp, 4) for aa in AA20}
        ranked = sorted(deltas.items(), key=lambda kv: kv[1], reverse=True)
        key4 = " ".join(f"{aa}={deltas[aa]:+.2f}(#{[a for a,_ in ranked].index(aa)+1})" for aa in ["P", "S", "T", "Y"])
        print(f"  [ESM2-150M 456-scan] {label:15s} (WT={wt_aa}): {key4}", flush=True)
        esm_scan[label] = {"wt_aa": wt_aa, "deltas": deltas, "top6": ranked[:6]}
summary["site456_scan"]["esm2_150m_masked_marginal"] = esm_scan

(OUT_DIR / "peint_epistasis_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
print(f"\n[DONE] PEINT + ESM-2 epistasis pilot finished in {time.time()-t0:.1f}s -> {OUT_DIR}/peint_epistasis_summary.json", flush=True)
