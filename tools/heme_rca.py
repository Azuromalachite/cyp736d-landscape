"""Offline HEME-RCA. Distances in angstroms. Never infer hosted settings from poses."""
import argparse
import ast
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import statistics as st
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
SOURCE = "b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc"
PINS = {
    "data/const.py": "d4cfbcf19e8791f298e8c90db6a723ddbf4ffa85fdc445e5ba1dea33fbbc74d5",
    "model/potentials/potentials.py": "1e4a79f1454e5a71ca5a3eb82fca5451a7dc2bed8a45df9f0a814f62a6219f38",
    "main.py": "b5ded4dac1552af2e079c335d56e64ea580b4d5ca0202a9542385ce3e318c3b3",
}
PARAMS = dict(fe=2.05, sulfur=1.8, buffer=0.225, connection_upper=2.0)
CLI_DEFAULTS = dict(use_potentials=False, fk_steering=False, physical_guidance_update=False)
FILES = (
    "COFOLD/boltz21_8panel_summary.json", "NEXT-E/results/boltz21_rice_fu04_summary.json",
    "COFOLD/bcifs_wt_geometry_qc.json", "STR-R02/str_r02_heme_atlas.csv",
    "STR-R03/af3_heme_panel_metrics.csv", "STR-R03/template_manifest.tsv",
    "ACT-BENCH/bench_r01_audit.json", "PHASE-V/density.tsv",
    "COFOLD/boltz21_8panel_report.md", "NEXT-E/README.md",
)
REQUIRED_MMCIF_COLS = (
    "group_pdb", "label_asym_id", "label_seq_id", "label_comp_id",
    "label_atom_id", "type_symbol", "cartn_x", "cartn_y", "cartn_z", "occupancy",
)
TEMPLATE_COLS = ("template_1", "template_2", "template_3", "template_4")
KNOWN_ANNOTATION_CONFLICTS = frozenset({"3G5H/A"})
CYP_TOKEN_RE = re.compile(r"CYP[0-9A-Z]+")


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def unique(items):
    check(len(dict(items)) == len(items), "duplicate field")
    return dict(items)


def _reject_constant(token):
    raise ValueError("non-standard JSON constant: " + token)


def parse(data):
    return json.loads(data, object_pairs_hook=unique, parse_constant=_reject_constant)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def _finite_number(value, msg="invalid number"):
    check(type(value) in (int, float), msg)
    x = float(value)
    check(math.isfinite(x), msg)
    return x


def _extract_assign_value(body, target_name):
    """Extract a unique top-level or class-body assignment (Assign or AnnAssign)."""
    found = []
    for node in body:
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name) and target.id == target_name:
                    found.append(node.value)
        elif isinstance(node, ast.AnnAssign):
            if isinstance(node.target, ast.Name) and node.target.id == target_name and node.value is not None:
                found.append(node.value)
    check(len(found) == 1, "missing or duplicate assignment: " + target_name)
    return ast.literal_eval(found[0])


def _extract_function_default(func_node, arg_name):
    """Extract the literal default value of a named parameter on an ast.FunctionDef."""
    pos_args = list(func_node.args.posonlyargs) + list(func_node.args.args)
    defaults = list(func_node.args.defaults)
    offset = len(pos_args) - len(defaults)
    for idx, arg in enumerate(pos_args):
        if arg.arg == arg_name:
            check(idx >= offset, "parameter has no default: " + arg_name)
            return ast.literal_eval(defaults[idx - offset])
    for arg, default in zip(func_node.args.kwonlyargs, func_node.args.kw_defaults):
        if arg.arg == arg_name:
            check(default is not None, "kwonly parameter has no default: " + arg_name)
            return ast.literal_eval(default)
    raise ValueError("missing parameter: " + arg_name)


def _extract_click_flag_default(func_node, flag_name):
    """Verify @click.option(flag_name, is_flag=True, ...) default on a Click command."""
    matches = []
    for dec in func_node.decorator_list:
        if not isinstance(dec, ast.Call):
            continue
        is_option = (
            (isinstance(dec.func, ast.Attribute) and dec.func.attr == "option")
            or (isinstance(dec.func, ast.Name) and dec.func.id == "option")
        )
        if not is_option:
            continue
        opts = [ast.literal_eval(a) for a in dec.args if isinstance(a, ast.Constant) and isinstance(a.value, str)]
        if flag_name in opts:
            matches.append(dec)
    check(len(matches) == 1, "missing or duplicate CLI option: " + flag_name)
    dec = matches[0]
    kws = {kw.arg: kw.value for kw in dec.keywords if kw.arg is not None}
    is_flag = ast.literal_eval(kws["is_flag"]) if "is_flag" in kws else False
    if "default" in kws:
        default_val = ast.literal_eval(kws["default"])
    elif is_flag is True:
        default_val = False
    else:
        raise ValueError("undetermined CLI option default: " + flag_name)
    check(type(default_val) is bool, "non-boolean CLI flag default: " + flag_name)
    return default_val


def extract_source_constants(sources):
    """RCA01. Extract and verify Boltz radii, potential buffers, and CLI defaults from ASTs."""
    radii = _extract_assign_value(sources["data/const.py"].body, "vdw_radii")
    check(isinstance(radii, (list, tuple)) and len(radii) > 25, "invalid vdw_radii")

    buffers = {}
    for call in ast.walk(sources["model/potentials/potentials.py"]):
        if isinstance(call, ast.Call) and isinstance(call.func, ast.Name) and call.func.id in (
                "VDWOverlapPotential", "ConnectionsPotential"):
            name = call.func.id
            check(name not in buffers, "duplicate potential call: " + name)
            param_nodes = [kw.value for kw in call.keywords if kw.arg == "parameters"]
            check(len(param_nodes) == 1 and isinstance(param_nodes[0], ast.Dict), "invalid potential parameters")
            params_dict = param_nodes[0]
            vals = [ast.literal_eval(v) for k, v in zip(params_dict.keys, params_dict.values)
                    if k is not None and ast.literal_eval(k) == "buffer"]
            check(len(vals) == 1, "missing or duplicate buffer parameter: " + name)
            buffers[name] = vals[0]
    check(set(buffers) == {"VDWOverlapPotential", "ConnectionsPotential"}, "missing potential call")
    params = dict(fe=radii[25], sulfur=radii[15], buffer=buffers["VDWOverlapPotential"],
                  connection_upper=buffers["ConnectionsPotential"])
    check(params == PARAMS, "parameter drift")

    main_body = sources["main.py"].body
    steering_classes = [n for n in main_body if isinstance(n, ast.ClassDef) and n.name == "BoltzSteeringParams"]
    check(len(steering_classes) == 1, "missing or duplicate BoltzSteeringParams")
    fk_default = _extract_assign_value(steering_classes[0].body, "fk_steering")
    pg_default = _extract_assign_value(steering_classes[0].body, "physical_guidance_update")
    check(type(fk_default) is bool and type(pg_default) is bool, "non-boolean steering default")

    predict_funcs = [n for n in main_body if isinstance(n, ast.FunctionDef) and n.name == "predict"]
    check(len(predict_funcs) == 1, "missing or duplicate predict command")
    use_pot_fn = _extract_function_default(predict_funcs[0], "use_potentials")
    use_pot_cli = _extract_click_flag_default(predict_funcs[0], "--use_potentials")
    check(type(use_pot_fn) is bool and use_pot_fn is use_pot_cli, "use_potentials default mismatch")

    cli_defaults = dict(
        use_potentials=use_pot_cli,
        fk_steering=fk_default,
        physical_guidance_update=pg_default,
    )
    check(cli_defaults == CLI_DEFAULTS, "CLI default drift")
    return dict(parameters=params, cli_defaults=cli_defaults)


def source_check(root):
    """RCA01. Check exact LF sources and extract constants without importing Boltz."""
    sources = {}
    for name, pin in PINS.items():
        path = root / "src/boltz" / name
        check(path.is_file(), "missing pinned source " + name)
        raw = path.read_bytes().replace(b"\r\n", b"\n")
        check(sha(raw) == pin, "source drift " + name)
        sources[name] = ast.parse(raw.decode("utf-8"), filename=name)
    return extract_source_constants(sources)


def eligible(fk, guidance, left, right, same=False, connected=False, padded=False):
    """RCA02. Membership only, independent of scheduled weight at a given step."""
    return (fk or guidance) and min(left, right) > 1 and not (same or connected or padded)


def distance(value):
    check(type(value) in (str, float, int), "distance type")
    x = float(value)
    check(math.isfinite(x) and x > 0, "invalid distance")
    return x


def summary(values):
    v = [distance(x) for x in values]
    return dict(n=len(v), minimum=min(v), median=round(st.median(v), 6), maximum=max(v))


def models(first, second):
    """Join by prediction ID. The later table reuses four predictions."""
    out = {}
    for i, row in enumerate(first + second["ternary_panel"] + [second["bcifs_hem_only_fu04"]]):
        pid = row["prediction_id"]
        check(isinstance(pid, str) and pid, "prediction ID")
        vals = dict(cys=row["axial_cys"], fe_sg_A=distance(row["fe_sg_A"]))
        if "C2_to_Fe_A" in row.get("pose", row):
            pose = row.get("pose", row)
            vals.update(c2=distance(pose["C2_to_Fe_A"]), c3=distance(pose["C3_to_Fe_A"]))
        if pid in out:
            check(8 <= i < 14 and out[pid][1] == vals, "conflicting overlap")
        else:
            out[pid] = (row.get("key", row.get("enzyme")), vals)
    check(len(first) == 8 and len(second["ternary_panel"]) == 6 and len(out) == 11
          and len({r["prediction_id"] for r in second["ternary_panel"]}) == 6
          and len({name for name, _ in out.values()}) == 11
          and sum("c2" in v for _, v in out.values()) == 10, "panel coverage")
    return out


def metadata(row):
    """RCA03. Only describe evidence present in the exported summaries."""
    return {k: row.get(k, "unknown") for k in
            ("use_potentials", "fk_steering", "physical_guidance_update", "bonds", "postprocessing")}


def tokenize_cif_row(line):
    """Tokenize one STAR/mmCIF data row supporting spaces, tabs, quotes, and # comments."""
    if '"' not in line and "'" not in line and "#" not in line:
        return line.split()
    tokens = []
    i, n = 0, len(line)
    while i < n:
        while i < n and line[i] in " \t":
            i += 1
        if i >= n or line[i] == "#":
            break
        ch = line[i]
        if ch in ("'", '"'):
            quote = ch
            start = i + 1
            j = start
            end = -1
            while j < n:
                if line[j] == quote and (j + 1 == n or line[j + 1] in " \t"):
                    end = j
                    break
                j += 1
            check(end >= 0, "unterminated mmCIF quoted value")
            tokens.append(line[start:end])
            i = end + 1
        else:
            start = i
            while i < n and line[i] not in " \t":
                i += 1
            tokens.append(line[start:i])
    return tokens


def parse_mmcif_atoms(path):
    """Strict stdlib STAR/mmCIF _atom_site parser (single data_ block, single loop, one row/line)."""
    lines = path.read_text(encoding="utf-8").splitlines()
    data_blocks = 0
    atom_site_loops = []
    atom_site_tag_lines = set()
    in_multiline = False
    for idx, raw_line in enumerate(lines):
        if raw_line.startswith(";"):
            in_multiline = not in_multiline
            continue
        if in_multiline:
            continue
        stripped = raw_line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        low = stripped.lower()
        check(not low.startswith(("save_", "global_")), "unsupported mmCIF frame")
        if low.startswith("data_"):
            data_blocks += 1
        elif low.startswith("_atom_site."):
            atom_site_tag_lines.add(idx)
        elif low == "loop_":
            j = idx + 1
            while j < len(lines) and (not lines[j].strip() or lines[j].strip().startswith("#")):
                j += 1
            if j < len(lines) and lines[j].strip().lower().startswith("_atom_site."):
                atom_site_loops.append((idx, j))
    check(not in_multiline, "unterminated multiline mmCIF value")
    check(data_blocks == 1, "need exactly one data_ block")
    check(len(atom_site_loops) == 1, "need exactly one _atom_site loop")

    _, tag_start = atom_site_loops[0]
    cols = []
    i = tag_start
    while i < len(lines):
        s = lines[i].strip()
        if not s or s.startswith("#"):
            i += 1
            continue
        if s.lower().startswith("_atom_site."):
            atom_site_tag_lines.discard(i)
            cols.append(s.split(".", 1)[1].lower())
            i += 1
        else:
            break
    check(not atom_site_tag_lines, "stray _atom_site tag outside loop")
    check(len(cols) == len(set(cols)), "duplicate _atom_site column")
    check(all(req in cols for req in REQUIRED_MMCIF_COLS), "missing required _atom_site column")

    atoms = []
    seen_ids = set()
    row_lines = set()
    while i < len(lines):
        raw_line = lines[i]
        check(not raw_line.startswith(";"), "multiline value in _atom_site not supported")
        stripped = raw_line.strip()
        if not stripped:
            i += 1
            continue
        low = stripped.lower()
        if low.startswith(("#", "_", "loop_", "data_", "save_", "stop_", "global_")):
            break
        fields = tokenize_cif_row(stripped)
        check(len(fields) == len(cols), "mmCIF column count mismatch")
        row = dict(zip(cols, fields))
        check(row["group_pdb"] in ("ATOM", "HETATM"), "invalid group_PDB")
        if "id" in row:
            check(row["id"] not in seen_ids, "duplicate atom id")
            seen_ids.add(row["id"])
        check(row.get("pdbx_pdb_model_num", "1") == "1", "multiple or non-unit model")
        check(row.get("label_alt_id", ".") in (".", "?"), "alternate location present")
        occ_str = row["occupancy"]
        check(occ_str not in (".", "?"), "missing occupancy")
        occ = float(occ_str)
        check(math.isfinite(occ) and occ == 1.0, "ambiguous occupancy")
        xyz = tuple(float(row["cartn_" + axis]) for axis in "xyz")
        check(all(math.isfinite(v) for v in xyz), "coordinate")
        atoms.append({
            "group_PDB": row["group_pdb"],
            "label_asym_id": row["label_asym_id"],
            "label_seq_id": row["label_seq_id"],
            "label_comp_id": row["label_comp_id"],
            "label_atom_id": row["label_atom_id"],
            "type_symbol": row["type_symbol"].upper(),
            "xyz": xyz,
        })
        row_lines.add(i)
        i += 1

    # Verify zero stray ATOM/HETATM lines outside the parsed _atom_site loop (space or tab).
    in_multiline = False
    for idx, raw_line in enumerate(lines):
        if raw_line.startswith(";"):
            in_multiline = not in_multiline
            continue
        if in_multiline or idx in row_lines:
            continue
        stripped = raw_line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        first_tok = stripped.split(None, 1)[0]
        check(first_tok not in ("ATOM", "HETATM"), "incomplete atom loop")
    check(len(atoms) > 0, "empty _atom_site loop")
    return atoms


def measure(atoms, expected):
    """RCA04. Single-model, single-HEM archived predictions with unambiguous axial site."""
    hem_atoms = [a for a in atoms if a["label_comp_id"] == "HEM"]
    check(bool(hem_atoms), "missing HEM residue")
    check(all(a["group_PDB"] == "HETATM" for a in hem_atoms), "invalid HEM group_PDB")
    hem_residues = {(a["label_asym_id"], a["label_seq_id"]) for a in hem_atoms}
    check(len(hem_residues) == 1, "multiple HEM residues")

    fe_atoms = [a for a in hem_atoms if a["label_atom_id"] == "FE" and a["type_symbol"] == "FE"]
    check(len(fe_atoms) == 1, "ambiguous HEM FE")
    fe_atom = fe_atoms[0]
    fe_xyz = fe_atom["xyz"]
    fe_chain = fe_atom["label_asym_id"]

    cys_sg = [a for a in atoms
              if a["label_comp_id"] == "CYS" and a["label_atom_id"] == "SG" and a["type_symbol"] == "S"]
    check(bool(cys_sg), "missing CYS SG")
    check(all(a["group_PDB"] == "ATOM" for a in cys_sg), "invalid CYS group_PDB")

    pairs = sorted((math.dist(fe_xyz, a["xyz"]), a["label_asym_id"], "CYS" + a["label_seq_id"])
                   for a in cys_sg)
    check(pairs[0][1] != fe_chain
          and pairs[0][2] == expected
          and sum(c == expected for _, _, c in pairs) == 1
          and (len(pairs) == 1 or pairs[0][0] < pairs[1][0]), "axial identity")
    return distance(pairs[0][0])


def archives(path, predictions):
    check(path.is_dir(), "archive directory not found")
    for pid in predictions:
        check(pid.isascii() and pid.replace("_", "").isalnum(), "invalid file identity")
        check((path / (pid + ".cif")).is_file(), "missing archive " + pid)
    seen = set()
    results = {}
    for pid, (name, vals) in predictions.items():
        file = path / (pid + ".cif")
        digest = sha(file.read_bytes())
        check(digest not in seen, "duplicate archive")
        seen.add(digest)
        atoms = parse_mmcif_atoms(file)
        measured = measure(atoms, vals["cys"])
        check(abs(measured - vals["fe_sg_A"]) <= 0.001, "distance mismatch " + name)
        results[name] = dict(cif_sha256=digest, measured_A=round(measured, 6))
    return results


def references(pdb, af, templates):
    """RCA05. Only direct Euclidean distances share a frame here."""
    check(len(pdb) == len({(r["pdb_id"], r["chain"]) for r in pdb}) == 511, "PDB panel")
    best = {}
    for r in sorted(pdb, key=lambda r: (distance(r["res_A"]), r["pdb_id"], r["chain"])):
        if r["pdb_id"] != "8E83" and r["cyp_uniprot"]:
            best.setdefault(r["cyp_uniprot"], r["fe_sg_A"])
    check(len(best) == 159, "PDB background")
    jobs = {r["job"] for r in af}
    check(len(jobs) == len(templates) == 11 and {t["job"] for t in templates} == jobs, "AF3 panel")
    for t in templates:
        check(all(col in t for col in TEMPLATE_COLS), "missing template column")
        group = [r for r in af if r["job"] == t["job"]]
        check(len(group) == 5 and {r["model"] for r in group} == set("01234")
              and len({r["seed"] for r in group}) == 1, "AF3 job")
        tpl_vals = {t[col] for col in TEMPLATE_COLS}
        check({"5YLW", "6VBY", "6B82"} <= tpl_vals and "8E83" not in tpl_vals, "templates")
    return dict(E1_all_chains=summary(r["fe_sg_A"] for r in pdb),
                E1_best_per_uniprot_excluding_8E83=summary(best.values()),
                M2_AF3_template_guided=summary(r["fe_s_A"] for r in af))


def sensitivity(c2, c3, delta):
    """RCA06. Reverse triangle inequality, fixed ligand, rounded inputs."""
    d = _finite_number(delta, "invalid displacement")
    check(d >= 0, "invalid displacement")
    gap = distance(c2) - distance(c3)
    return abs(gap) > 2 * d + 0.001


def _validate_rscc(val):
    if val == "NA":
        return "NA"
    check(isinstance(val, str), "invalid RSCC type")
    x = float(val)
    check(math.isfinite(x) and -1.0 <= x <= 1.0, "invalid RSCC value")
    return val


def _check_identity_match(audit_item, density_row):
    """Compare enzyme CYP family and ligand identity between ACT-BENCH and PHASE-V."""
    audit_cyps = set(CYP_TOKEN_RE.findall(audit_item["enzyme"].upper()))
    density_cyps = set(CYP_TOKEN_RE.findall(density_row["enzyme"].upper()))
    enzyme_ok = bool(audit_cyps) and audit_cyps == density_cyps

    audit_lig = audit_item["ligand_name"].strip().lower()
    density_lig = density_row["ligand_description"].strip().lower()
    if audit_lig.startswith("none") and density_lig.startswith("none"):
        ligand_ok = True
    else:
        ligand_ok = bool(audit_lig) and audit_lig in density_lig

    if enzyme_ok and ligand_ok:
        return None
    return dict(
        audit_enzyme=audit_item["enzyme"],
        density_enzyme=density_row["enzyme"],
        audit_ligand=audit_item["ligand_name"],
        density_ligand=density_row["ligand_description"],
    )


def controls(audit, density):
    """RCA07. Density status supersedes the earlier primary-chain labels; flag identity conflicts."""
    lookup = {(r["pdb"], r["chain"]): r for r in density}
    check(len(lookup) == len(density), "duplicate density chain")
    out = {}
    matched = set()
    conflicts = []
    for item in audit:
        expected_ccd = item["expected_ccd"] if item["expected_ccd"] is not None else "NA"
        for chain in item["chains"]:
            key = item["pdb_id"], chain["chain"]
            check(key in lookup, "missing density row " + "/".join(key))
            d = lookup[key]
            chain_key = "/".join(key)
            check(chain_key not in out, "duplicate audit chain " + chain_key)
            chain_fe = _finite_number(chain["fe_sg_A"], "invalid chain fe_sg_A")
            check(chain_fe > 0 and distance(d["fe_sg_A"]) == chain_fe, "control chain mismatch")
            check(d["ccd"] == expected_ccd, "control ccd mismatch " + chain_key)
            matched.add(key)
            entry = dict(
                ccd=d["ccd"],
                fe_sg_A=chain_fe,
                ligand_rscc=_validate_rscc(d["RSCC"]),
                role=d["role_proposed"],
            )
            conflict = _check_identity_match(item, d)
            if conflict is not None:
                entry["annotation_conflict"] = conflict
                conflicts.append(chain_key)
            out[chain_key] = entry

    check(len(out) == 8 and {k for k, v in out.items() if v["role"] == "holdout_candidate"}
          == {"6A15/A", "2VE3/B", "3G5H/A"}, "control eligibility drift")
    check(set(conflicts) == KNOWN_ANNOTATION_CONFLICTS, "unexpected annotation conflict")

    excluded = {}
    for key in sorted(set(lookup) - matched):
        d = lookup[key]
        chain_key = "/".join(key)
        excluded[chain_key] = dict(
            ccd=d["ccd"],
            fe_sg_A=distance(d["fe_sg_A"]),
            ligand_rscc=_validate_rscc(d["RSCC"]),
            occupancy=d["occupancy"],
            reason="not_in_ACT-BENCH_audit",
            role=d["role_proposed"],
        )
    check(set(excluded) == {"2H7Q/A"} and excluded["2H7Q/A"]["role"] == "development_coordination_only",
          "density-only control drift")
    return dict(
        annotation_conflicts=sorted(conflicts),
        chains=out,
        density_only_excluded=excluded,
    )


def receipts(path, predictions):
    """Check external sidecars against raw request and response bytes, without publishing them."""
    check(path.is_dir(), "receipt directory not found")
    for pid in predictions:
        check(pid.isascii() and pid.replace("_", "").isalnum(), "invalid file identity")
        for suffix in (".metadata.json", ".request.json", ".response.json"):
            check((path / (pid + suffix)).is_file(), "missing receipt file " + pid + suffix)
    seen_req = set()
    seen_resp = set()
    rows = {}
    for pid, (name, _) in predictions.items():
        record = parse((path / (pid + ".metadata.json")).read_bytes())
        check(isinstance(record, dict), "metadata must be JSON object")
        check(record.get("prediction_id") == pid and record.get("model") == "boltz-2.1", "job identity")
        for kind, seen_set in (("request", seen_req), ("response", seen_resp)):
            raw = (path / (pid + "." + kind + ".json")).read_bytes()
            digest = sha(raw)
            check(digest == record.get(kind + "_sha256") and isinstance(parse(raw), dict),
                  "receipt mismatch")
            check(digest not in seen_set, "duplicate " + kind + " digest")
            seen_set.add(digest)
        for field in ("fk_steering", "physical_guidance_update", "use_potentials"):
            value = record.get(field, "unknown")
            check(type(value) is bool or value == "unknown", "ambiguous switch " + field)
        bonds_val = record.get("bonds", "unknown")
        check(type(bonds_val) is bool or isinstance(bonds_val, list) or bonds_val == "unknown",
              "invalid bonds field")
        post_val = record.get("postprocessing", "unknown")
        check(type(post_val) is bool or (isinstance(post_val, str) and bool(post_val.strip())),
              "invalid postprocessing field")
        rows[name] = {k: record.get(k, "unknown") for k in (
            "request_sha256", "response_sha256", "use_potentials",
            "fk_steering", "physical_guidance_update", "bonds", "postprocessing")}
    return rows


def axial_scenario(qc, shift):
    """WT-only illustration. Translate Fe along the distal N4 normal, ligand held fixed.

    shift > 0 moves Fe distally toward the substrate; shift < 0 models proximal restoration.
    """
    s = _finite_number(shift, "invalid shift")
    fe_oop = _finite_number(qc["heme_qc"]["fe_oop_distal_signed"], "invalid fe_oop")
    atoms = qc["naringenin_analysis"]["reactive_atom_distances"]

    def radius(label):
        atom = atoms[label]
        r = distance(atom["dist_to_Fe_A"])
        h = _finite_number(atom["height_above_heme_distal_A"], "invalid height")
        z = h - fe_oop
        check(abs(z) <= r, "incompatible projection")
        return math.sqrt(r * r - 2 * z * s + s * s)

    return round(radius("C2 (chiral)") - radius("C3 (CH2, H-abstraction site)"), 4)


def report(root=ROOT, archive_dir=None, receipt_dir=None, boltz_root=None):
    source_facts = source_check(boltz_root) if boltz_root is not None else dict(
        parameters=PARAMS, cli_defaults=CLI_DEFAULTS
    )
    blobs = {name: (root / name).read_bytes().replace(b"\r\n", b"\n") for name in FILES}

    def table(i, delimiter=","):
        return list(csv.DictReader(io.StringIO(blobs[FILES[i]].decode("utf-8")), delimiter=delimiter))

    first, second, qc = [parse(blobs[p]) for p in FILES[:3]]
    predictions = models(first, second)
    params = source_facts["parameters"]
    cli_defaults = source_facts["cli_defaults"]
    boundary = round((params["fe"] + params["sulfur"]) * (1 - params["buffer"]), 6)
    refs = references(table(3), table(4), table(5, "\t"))
    target = refs["E1_best_per_uniprot_excluding_8E83"]["median"]
    by_name = {name: vals for name, vals in predictions.values()}
    distances = [v["fe_sg_A"] for v in by_name.values()]
    wt = by_name["bcifs_wt_hem_2s_nar"]
    check(qc["heme_qc"]["axial_cys"] == wt["cys"] and
          qc["heme_qc"]["fe_sg_dist"] == wt["fe_sg_A"], "WT replay")
    rows = first + second["ternary_panel"] + [second["bcifs_hem_only_fu04"]]
    unknown = {k: sum(all(metadata(r)[k] == "unknown" for r in rows if r["prediction_id"] == pid)
                      for pid in predictions) for k in metadata({})}
    pairs = {}
    for name, v in by_name.items():
        if "c2" in v:
            pairs[name] = dict(c2_minus_c3_A=round(v["c2"] - v["c3"], 3),
                               guaranteed_order={str(d): sensitivity(v["c2"], v["c3"], d)
                                                 for d in (0.1, 0.2, 0.4, 0.7)})
    return {
        "input_sha256_lf": {p: sha(b) for p, b in blobs.items()},
        "RCA01": dict(
            public_revision=SOURCE,
            source_sha256_lf=PINS,
            parameters=params,
            conditional_lower_A=boundary,
            default_cli_use_potentials=cli_defaults["use_potentials"],
            default_cli_fk_steering=cli_defaults["fk_steering"],
            default_cli_physical_guidance=cli_defaults["physical_guidance_update"],
        ),
        "RCA02": {label: eligible(*args) for label, args in {
            "off": (False, False, 43, 100), "guidance": (False, True, 43, 100),
            "resampling": (True, False, 43, 100), "one_atom": (True, True, 1, 100),
            "same_chain": (True, True, 43, 100, True),
            "connected": (True, True, 43, 100, False, True),
            "padded": (True, True, 43, 100, False, False, True)}.items()},
        "RCA03": dict(unknown_in_summary_by_field=unknown, hosted_configuration="unverified",
                      records=len(rows), unique_predictions=len(predictions),
                      external_sidecars=receipts(receipt_dir, predictions) if receipt_dir else "unavailable"),
        "RCA04": dict(M2_summary_A={name: v["fe_sg_A"] for name, v in by_name.items()},
                      archived_remeasurement=archives(archive_dir, predictions) if archive_dir else "unavailable",
                      heme_only_minus_wt_A=round(by_name["BcIFS_WT_HEM_only"]["fe_sg_A"] - wt["fe_sg_A"], 3)),
        "RCA05": dict(**refs, M2_Boltz=summary(distances),
                      median_minus_E1_NR_A=round(st.median(distances) - target, 6),
                      above_boundary=sum(x > boundary for x in distances),
                      E1_chains_above=sum(distance(r["fe_sg_A"]) > boundary for r in table(3)),
                      excess_A=summary([round(x - boundary, 6) for x in distances])
                      if min(distances) > boundary else None),
        "RCA06": dict(fixed_ligand=pairs, wt_axial_c2_minus_c3_A={
            str(s): axial_scenario(qc, s) for s in (-0.7, -0.4, -0.2, 0, 0.2, 0.4, 0.7)}),
        "RCA07": controls(parse(blobs[FILES[6]]), table(7, "\t")),
        "RCA08": dict(causal_status="unresolved", gate="HOLD", protocol="docs/heme_rca.md",
                      missing=["verified hosted settings", "matched stage traces", "independent raw replay"]),
    }


def render_json(payload):
    return json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"


def _expect_fail(fn, pattern, label):
    try:
        fn()
    except ValueError as exc:
        if pattern not in str(exc):
            raise AssertionError(f"self-test {label}: expected {pattern!r}, got {exc!r}") from exc
        return
    raise AssertionError(f"self-test {label}: planted defect was not caught")


def self_test():
    """Plant real defects across every audit gate and require deterministic rejection."""
    caught = 0

    # 1. Strict JSON parsing (duplicate keys and NaN/Infinity)
    _expect_fail(lambda: parse('{"a": 1, "a": 2}'), "duplicate field", "json_dup")
    caught += 1
    _expect_fail(lambda: parse('{"a": NaN}'), "non-standard JSON constant", "json_nan")
    caught += 1

    # 2. AST extraction positive + planted drift/duplicate defects
    radii_list = [1.0] * 26
    radii_list[15] = 1.8
    radii_list[25] = 2.05
    valid_const = f"vdw_radii: list[float] = {radii_list!r}\n"
    valid_pot = (
        "def get_potentials():\n"
        "    return [\n"
        "        VDWOverlapPotential(parameters={'buffer': 0.225}),\n"
        "        ConnectionsPotential(parameters={'buffer': 2.0}),\n"
        "    ]\n"
    )
    valid_main = (
        "class BoltzSteeringParams:\n"
        "    fk_steering: bool = False\n"
        "    physical_guidance_update: bool = False\n"
        "@click.option('--use_potentials', is_flag=True)\n"
        "def predict(use_potentials: bool = False):\n"
        "    pass\n"
    )
    def parse_src(c=valid_const, p=valid_pot, m=valid_main):
        return {
            "data/const.py": ast.parse(c),
            "model/potentials/potentials.py": ast.parse(p),
            "main.py": ast.parse(m),
        }
    facts = extract_source_constants(parse_src())
    check(facts["parameters"] == PARAMS and facts["cli_defaults"] == CLI_DEFAULTS, "ast_pos")
    _expect_fail(lambda: extract_source_constants(parse_src(p=valid_pot.replace("0.225", "0.25"))),
                 "parameter drift", "ast_buffer_drift")
    caught += 1
    dup_pot = valid_pot.replace("    ]\n", "        VDWOverlapPotential(parameters={'buffer': 0.225}),\n    ]\n")
    _expect_fail(lambda: extract_source_constants(parse_src(p=dup_pot)),
                 "duplicate potential call", "ast_dup_potential")
    caught += 1
    _expect_fail(lambda: extract_source_constants(parse_src(m=valid_main.replace("fk_steering: bool = False", "fk_steering: bool = True"))),
                 "CLI default drift", "ast_fk_drift")
    caught += 1
    _expect_fail(lambda: extract_source_constants(parse_src(m=valid_main.replace("use_potentials: bool = False", "use_potentials: bool = True"))),
                 "use_potentials default mismatch", "ast_use_pot_drift")
    caught += 1

    # 3. Strict mmCIF parser & measure() defects
    base_cif = (
        "data_fixture\n"
        "loop_\n"
        "_atom_site.group_PDB\n"
        "_atom_site.label_asym_id\n"
        "_atom_site.label_seq_id\n"
        "_atom_site.label_comp_id\n"
        "_atom_site.label_atom_id\n"
        "_atom_site.type_symbol\n"
        "_atom_site.label_alt_id\n"
        "_atom_site.pdbx_PDB_model_num\n"
        "_atom_site.Cartn_x\n"
        "_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n"
        "_atom_site.occupancy\n"
        "ATOM\tA\t464\tCYS\tSG\tS\t.\t1\t1\t2\t3\t1.0\n"
        "HETATM\tB\t1\tHEM\tFE\tFe\t.\t1\t2\t4\t5\t1.0\n"
        "#\n"
    )
    with tempfile.TemporaryDirectory() as tmp:
        td = Path(tmp)
        p = td / "id.cif"
        preds = {"id": ("WT", dict(cys="CYS464", fe_sg_A=3.0))}
        p.write_text(base_cif, encoding="utf-8")
        check(archives(td, preds)["WT"]["measured_A"] == 3.0, "mmcif_tab_pos")

        for label, bad_cif, pat in (
            ("extra_col", base_cif.replace("1.0\n#", "1.0 EXTRA\n#"), "column count mismatch"),
            ("multi_model", base_cif.replace("\t1\t2\t4\t5", "\t2\t2\t4\t5"), "multiple or non-unit model"),
            ("altloc", base_cif.replace("\t.\t1\t2\t4\t5", "\tA\t1\t2\t4\t5"), "alternate location"),
            ("extra_hem", base_cif.replace("#\n", "HETATM\tC\t2\tHEM\tC1A\tC\t.\t1\t9\t9\t9\t1.0\n#\n"), "multiple HEM"),
            ("closer_chain_b", base_cif.replace("#\n", "ATOM\tC\t99\tCYS\tSG\tS\t.\t1\t2\t4\t6\t1.0\n#\n"), "axial identity"),
            ("bad_group_pdb", base_cif.replace("HETATM\tB", "ATOM\tB"), "invalid HEM group_PDB"),
        ):
            p.write_text(bad_cif, encoding="utf-8")
            _expect_fail(lambda: archives(td, preds), pat, "mmcif_" + label)
            caught += 1

        # 4. Receipts duplicate digest & non-dict metadata defects
        rdir = td / "receipts"
        rdir.mkdir()
        for pid in ("p1", "p2"):
            (rdir / f"{pid}.request.json").write_bytes(b'{"job":1}')
            (rdir / f"{pid}.response.json").write_bytes(b'{"ok":true}')
            meta = dict(prediction_id=pid, model="boltz-2.1",
                        request_sha256=sha(b'{"job":1}'), response_sha256=sha(b'{"ok":true}'),
                        use_potentials=False, fk_steering=False, physical_guidance_update=False,
                        bonds="unknown", postprocessing="unknown")
            (rdir / f"{pid}.metadata.json").write_text(json.dumps(meta), encoding="utf-8")
        _expect_fail(lambda: receipts(rdir, {"p1": ("a", {}), "p2": ("b", {})}),
                     "duplicate request digest", "receipt_dup_digest")
        caught += 1
        (rdir / "p1.metadata.json").write_bytes(b"[]")
        _expect_fail(lambda: receipts(rdir, {"p1": ("a", {})}),
                     "metadata must be JSON object", "receipt_non_dict")
        caught += 1

    # 5. Numeric bool guard + RCA07 conflict detection + committed replay parity
    _expect_fail(lambda: sensitivity(5.0, 4.0, True), "invalid displacement", "bool_delta")
    caught += 1
    rep = report()
    check(rep["RCA07"]["annotation_conflicts"] == ["3G5H/A"], "rca07_3g5h_conflict")
    check("2H7Q/A" in rep["RCA07"]["density_only_excluded"], "rca07_2h7q_excluded")
    check("independent raw replay" in rep["RCA08"]["missing"], "rca08_missing_replay")
    expected_path = ROOT / "docs/heme_rca.json"
    if expected_path.is_file():
        expected_bytes = expected_path.read_bytes().replace(b"\r\n", b"\n")
        check(render_json(rep).encode("utf-8") == expected_bytes, "committed docs/heme_rca.json drift")
    print(f"PASS: heme_rca self-test ({caught}/{caught} planted defects caught)")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--boltz-root", type=Path, help="optional pinned source checkout, no imports")
    cli.add_argument("--archives", type=Path, help="external directory of prediction-ID CIF files")
    cli.add_argument("--receipts", type=Path, help="external request/response and metadata directory")
    cli.add_argument("--out-json", type=Path, help="write pure UTF-8 LF JSON report to this path")
    cli.add_argument("--self-test", action="store_true", help="run planted-defect self-test and exit")
    args = cli.parse_args()
    if args.self_test:
        self_test()
        sys.exit(0)
    rendered = render_json(report(archive_dir=args.archives, receipt_dir=args.receipts, boltz_root=args.boltz_root))
    if args.out_json is not None:
        args.out_json.write_bytes(rendered.encode("utf-8"))
    else:
        sys.stdout.write(rendered)
