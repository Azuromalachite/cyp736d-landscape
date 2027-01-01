"""Offline HEME-RCA replay, AST extraction, strict mmCIF, receipt, and failure controls."""
import ast
import copy
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("rca", ROOT / "tools/heme_rca.py")
rca = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rca)


def _valid_boltz_sources(annotated=False):
    radii = [1.0] * 26
    radii[15] = 1.8
    radii[25] = 2.05
    if annotated:
        const_src = f"vdw_radii: list[float] = {radii!r}\n"
        main_src = (
            "class BoltzSteeringParams:\n"
            "    fk_steering: bool = False\n"
            "    physical_guidance_update: bool = False\n"
            "@click.option('--use_potentials', is_flag=True)\n"
            "def predict(data: str, use_potentials: bool = False) -> None:\n"
            "    pass\n"
        )
    else:
        const_src = f"vdw_radii = {radii!r}\n"
        main_src = (
            "class BoltzSteeringParams:\n"
            "    fk_steering = False\n"
            "    physical_guidance_update = False\n"
            "@click.option('--use_potentials', is_flag=True, default=False)\n"
            "def predict(data, use_potentials=False):\n"
            "    pass\n"
        )
    pot_src = (
        "def get_potentials(steering_args):\n"
        "    return [\n"
        "        VDWOverlapPotential(parameters={'buffer': 0.225}),\n"
        "        ConnectionsPotential(parameters={'buffer': 2.0}),\n"
        "    ]\n"
    )
    return {
        "data/const.py": ast.parse(const_src),
        "model/potentials/potentials.py": ast.parse(pot_src),
        "main.py": ast.parse(main_src),
    }


def _make_cif(cys_seq="464", dist=3.0, sep=" ", extra_lines="", model_num="1",
              alt_id=".", occ="1.0", hem_group="HETATM", cys_group="ATOM",
              cys_chain="A", hem_chain="B"):
    # Fe at (0, 0, dist), Cys SG at (0, 0, 0) => exact Cartesian distance == dist
    cols = [
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.label_asym_id",
        "_atom_site.label_seq_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_atom_id",
        "_atom_site.type_symbol",
        "_atom_site.label_alt_id",
        "_atom_site.pdbx_PDB_model_num",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.occupancy",
    ]
    rows = [
        sep.join([cys_group, "1", cys_chain, cys_seq, "CYS", "SG", "S", ".", "1", "0.0", "0.0", "0.0", "1.0"]),
        sep.join([hem_group, "2", hem_chain, "1", "HEM", "FE", "Fe", alt_id, model_num, "0.0", "0.0", f"{dist:.4f}", occ]),
    ]
    return "data_fixture\nloop_\n" + "\n".join(cols) + "\n" + "\n".join(rows) + "\n" + extra_lines + "#\n"


class TestHeme(unittest.TestCase):
    def test_replay_exact_lf_bytes(self):
        r = rca.report()
        committed_bytes = (ROOT / "docs/heme_rca.json").read_bytes()
        self.assertNotIn(b"\r\n", committed_bytes)
        generated_bytes = rca.render_json(r).encode("utf-8")
        self.assertEqual(generated_bytes, committed_bytes)
        self.assertEqual(r["RCA01"]["conditional_lower_A"], 2.98375)
        self.assertIs(r["RCA01"]["default_cli_use_potentials"], False)
        self.assertIs(r["RCA01"]["default_cli_fk_steering"], False)
        self.assertIs(r["RCA01"]["default_cli_physical_guidance"], False)
        self.assertEqual(r["RCA05"]["E1_best_per_uniprot_excluding_8E83"]["median"], 2.342)
        self.assertEqual(r["RCA05"]["M2_Boltz"]["median"], 3.035)
        self.assertEqual(r["RCA08"]["gate"], "HOLD")
        self.assertIn("independent raw replay", r["RCA08"]["missing"])
        self.assertEqual(r["RCA04"]["archived_remeasurement"], "unavailable")
        self.assertEqual(r["RCA03"]["unknown_in_summary_by_field"]["use_potentials"], 11)

    def test_source_pins_and_ast_extraction(self):
        with tempfile.TemporaryDirectory() as tmp:
            fake = Path(tmp) / "src/boltz/data"
            fake.mkdir(parents=True)
            (fake / "const.py").write_bytes(b"vdw_radii=[]")
            with self.assertRaisesRegex(ValueError, "source drift"):
                rca.source_check(Path(tmp))

        for annotated in (False, True):
            extracted = rca.extract_source_constants(_valid_boltz_sources(annotated=annotated))
            self.assertEqual(extracted["parameters"], rca.PARAMS)
            self.assertEqual(extracted["cli_defaults"], rca.CLI_DEFAULTS)

        # Parameter drift in vdw_radii
        src = _valid_boltz_sources(annotated=True)
        bad_radii = [1.0] * 26
        bad_radii[15] = 1.8
        bad_radii[25] = 2.10
        src["data/const.py"] = ast.parse(f"vdw_radii: list[float] = {bad_radii!r}\n")
        with self.assertRaisesRegex(ValueError, "parameter drift"):
            rca.extract_source_constants(src)

        # Parameter drift in potential buffer
        src = _valid_boltz_sources()
        src["model/potentials/potentials.py"] = ast.parse(
            "def f():\n"
            "    return [VDWOverlapPotential(parameters={'buffer': 0.25}), "
            "ConnectionsPotential(parameters={'buffer': 2.0})]\n"
        )
        with self.assertRaisesRegex(ValueError, "parameter drift"):
            rca.extract_source_constants(src)

        # Duplicate potential call must not silently overwrite
        src = _valid_boltz_sources()
        src["model/potentials/potentials.py"] = ast.parse(
            "def f():\n"
            "    return [VDWOverlapPotential(parameters={'buffer': 0.99}), "
            "VDWOverlapPotential(parameters={'buffer': 0.225}), "
            "ConnectionsPotential(parameters={'buffer': 2.0})]\n"
        )
        with self.assertRaisesRegex(ValueError, "duplicate potential call"):
            rca.extract_source_constants(src)

        # CLI default drift in BoltzSteeringParams
        src = _valid_boltz_sources(annotated=True)
        src["main.py"] = ast.parse(
            "class BoltzSteeringParams:\n"
            "    fk_steering: bool = True\n"
            "    physical_guidance_update: bool = False\n"
            "@click.option('--use_potentials', is_flag=True)\n"
            "def predict(use_potentials: bool = False): pass\n"
        )
        with self.assertRaisesRegex(ValueError, "CLI default drift"):
            rca.extract_source_constants(src)

        src = _valid_boltz_sources(annotated=True)
        src["main.py"] = ast.parse(
            "class BoltzSteeringParams:\n"
            "    fk_steering: bool = False\n"
            "    physical_guidance_update: bool = True\n"
            "@click.option('--use_potentials', is_flag=True)\n"
            "def predict(use_potentials: bool = False): pass\n"
        )
        with self.assertRaisesRegex(ValueError, "CLI default drift"):
            rca.extract_source_constants(src)

        # CLI --use_potentials drift (decorator vs function default)
        src = _valid_boltz_sources(annotated=True)
        src["main.py"] = ast.parse(
            "class BoltzSteeringParams:\n"
            "    fk_steering: bool = False\n"
            "    physical_guidance_update: bool = False\n"
            "@click.option('--use_potentials', is_flag=True, default=True)\n"
            "def predict(use_potentials: bool = True): pass\n"
        )
        with self.assertRaisesRegex(ValueError, "CLI default drift"):
            rca.extract_source_constants(src)

        src = _valid_boltz_sources(annotated=True)
        src["main.py"] = ast.parse(
            "class BoltzSteeringParams:\n"
            "    fk_steering: bool = False\n"
            "    physical_guidance_update: bool = False\n"
            "@click.option('--use_potentials', is_flag=True)\n"
            "def predict(use_potentials: bool = True): pass\n"
        )
        with self.assertRaisesRegex(ValueError, "use_potentials default mismatch"):
            rca.extract_source_constants(src)

    def test_membership(self):
        for fk in (False, True):
            for guidance in (False, True):
                self.assertEqual(rca.eligible(fk, guidance, 43, 1500), fk or guidance)
                for flag in ("padded", "connected", "same"):
                    self.assertFalse(rca.eligible(fk, guidance, 43, 1500, **{flag: True}))
                self.assertFalse(rca.eligible(fk, guidance, 1, 1500))

    def test_conflict(self):
        a, b = [rca.parse((ROOT / p).read_bytes()) for p in rca.FILES[:2]]
        b["ternary_panel"][0]["fe_sg_A"] += 0.01
        with self.assertRaisesRegex(ValueError, "overlap"):
            rca.models(a, b)

    def test_receipts_hardening(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            req = b'{"job": "one"}'
            resp = b'{"id": "one"}'
            (root / "id.request.json").write_bytes(req)
            (root / "id.response.json").write_bytes(resp)
            meta = dict(
                prediction_id="id",
                model="boltz-2.1",
                fk_steering=False,
                bonds=[],
                postprocessing="none",
                request_sha256=rca.sha(req),
                response_sha256=rca.sha(resp),
            )
            (root / "id.metadata.json").write_text(json.dumps(meta), encoding="utf-8")
            records = {"id": ("test", {})}
            row = rca.receipts(root, records)["test"]
            self.assertIs(row["fk_steering"], False)
            self.assertEqual(row["physical_guidance_update"], "unknown")
            self.assertEqual(row["use_potentials"], "unknown")
            self.assertEqual(row["bonds"], [])
            self.assertEqual(row["postprocessing"], "none")

            # Duplicate response_sha256 across predictions must fail
            req2 = b'{"job": "two"}'
            (root / "id2.request.json").write_bytes(req2)
            (root / "id2.response.json").write_bytes(resp)
            meta2 = dict(meta, prediction_id="id2", request_sha256=rca.sha(req2))
            (root / "id2.metadata.json").write_text(json.dumps(meta2), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "duplicate response digest"):
                rca.receipts(root, {"id": ("t1", {}), "id2": ("t2", {})})

            # Duplicate request_sha256 across predictions must fail
            resp2 = b'{"id": "two"}'
            (root / "id2.request.json").write_bytes(req)
            (root / "id2.response.json").write_bytes(resp2)
            meta2 = dict(meta, prediction_id="id2", response_sha256=rca.sha(resp2))
            (root / "id2.metadata.json").write_text(json.dumps(meta2), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "duplicate request digest"):
                rca.receipts(root, {"id": ("t1", {}), "id2": ("t2", {})})

            # Invalid switch / bonds / postprocessing types
            for bad_field, bad_val in (("use_potentials", 1), ("bonds", 42), ("postprocessing", "")):
                bad_meta = dict(meta)
                bad_meta[bad_field] = bad_val
                (root / "id.metadata.json").write_text(json.dumps(bad_meta), encoding="utf-8")
                with self.assertRaises(ValueError):
                    rca.receipts(root, records)

            # Non-dict metadata JSON
            (root / "id.metadata.json").write_bytes(b"[]")
            with self.assertRaisesRegex(ValueError, "metadata must be JSON object"):
                rca.receipts(root, records)

            # Non-dict response JSON / mismatch
            (root / "id.metadata.json").write_text(json.dumps(meta), encoding="utf-8")
            (root / "id.response.json").write_bytes(b"[]")
            with self.assertRaisesRegex(ValueError, "receipt mismatch"):
                rca.receipts(root, records)

    def test_archive_strict_mmcif(self):
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            path = td / "id.cif"
            preds = {"id": ("WT", dict(cys="CYS464", fe_sg_A=3.0))}

            def run(data):
                path.write_text(data, encoding="utf-8")
                return rca.archives(td, preds)

            # Space-delimited and tab-delimited + quoted atom name
            self.assertEqual(run(_make_cif(sep=" "))["WT"]["measured_A"], 3.0)
            self.assertEqual(run(_make_cif(sep="\t"))["WT"]["measured_A"], 3.0)
            quoted = _make_cif(extra_lines="HETATM 3 B 1 HEM 'C1'' C . 1 5.0 5.0 5.0 1.0 # comment\n")
            self.assertEqual(run(quoted)["WT"]["measured_A"], 3.0)

            # Distance mismatch, partial occupancy, nonfinite coord, wrong residue
            with self.assertRaisesRegex(ValueError, "distance mismatch"):
                run(_make_cif(dist=3.5))
            with self.assertRaisesRegex(ValueError, "ambiguous occupancy"):
                run(_make_cif(occ="0.5"))
            with self.assertRaises(ValueError):
                run(_make_cif().replace("3.0000", "nan"))
            with self.assertRaisesRegex(ValueError, "axial identity"):
                run(_make_cif(cys_seq="463"))

            # Extra column, missing column, multi-model, altloc
            with self.assertRaisesRegex(ValueError, "column count mismatch"):
                run(_make_cif().replace("1.0\n#", "1.0 EXTRA\n#"))
            with self.assertRaisesRegex(ValueError, "multiple or non-unit model"):
                run(_make_cif(model_num="2"))
            with self.assertRaisesRegex(ValueError, "alternate location"):
                run(_make_cif(alt_id="A"))

            # Multiple data_ blocks, multiple _atom_site loops, stray tab-delimited ATOM row
            with self.assertRaisesRegex(ValueError, "one data_ block"):
                run(_make_cif() + "data_second\n")
            with self.assertRaisesRegex(ValueError, "one _atom_site loop"):
                run(_make_cif() + "loop_\n_atom_site.id\n99\n")
            with self.assertRaisesRegex(ValueError, "incomplete atom loop"):
                run(_make_cif() + "ATOM\t99\tA\t1\tALA\tCA\tC\t.\t1\t9\t9\t9\t1.0\n")

            # Extra HEM residue, wrong group_PDB, closer CYS SG on chain C
            with self.assertRaisesRegex(ValueError, "multiple HEM"):
                run(_make_cif(extra_lines="HETATM 3 D 2 HEM C1A C . 1 9 9 9 1.0\n"))
            with self.assertRaisesRegex(ValueError, "invalid HEM group_PDB"):
                run(_make_cif(hem_group="ATOM"))
            with self.assertRaisesRegex(ValueError, "invalid CYS group_PDB"):
                run(_make_cif(cys_group="HETATM"))
            with self.assertRaisesRegex(ValueError, "axial identity"):
                run(_make_cif(extra_lines="ATOM 3 C 99 CYS SG S . 1 0.0 0.0 2.0 1.0\n"))

            # Duplicate archive SHA across two predictions
            (td / "id2.cif").write_text(_make_cif(), encoding="utf-8")
            path.write_text(_make_cif(), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "duplicate archive"):
                rca.archives(td, {
                    "id": ("WT1", dict(cys="CYS464", fe_sg_A=3.0)),
                    "id2": ("WT2", dict(cys="CYS464", fe_sg_A=3.0)),
                })

    def test_report_with_archives_and_receipts_keeps_hold_and_missing_replay(self):
        first, second = [rca.parse((ROOT / p).read_bytes()) for p in rca.FILES[:2]]
        preds = rca.models(first, second)
        with tempfile.TemporaryDirectory() as tmp:
            adir = Path(tmp) / "archives"
            rdir = Path(tmp) / "receipts"
            adir.mkdir()
            rdir.mkdir()
            for idx, (pid, (name, vals)) in enumerate(preds.items(), 1):
                seq = vals["cys"][3:]
                # Unique coordinate shift per model so every archive has a distinct SHA-256
                extra = f"ATOM 3 A 1 ALA CA C . 1 {idx:.1f} 10.0 10.0 1.0\n"
                (adir / f"{pid}.cif").write_text(
                    _make_cif(cys_seq=seq, dist=vals["fe_sg_A"], extra_lines=extra),
                    encoding="utf-8",
                )
                req = json.dumps({"job": name, "idx": idx}).encode("utf-8")
                resp = json.dumps({"prediction_id": pid, "idx": idx}).encode("utf-8")
                (rdir / f"{pid}.request.json").write_bytes(req)
                (rdir / f"{pid}.response.json").write_bytes(resp)
                meta = dict(
                    prediction_id=pid,
                    model="boltz-2.1",
                    request_sha256=rca.sha(req),
                    response_sha256=rca.sha(resp),
                    use_potentials="unknown",
                    fk_steering="unknown",
                    physical_guidance_update="unknown",
                    bonds="unknown",
                    postprocessing="unknown",
                )
                (rdir / f"{pid}.metadata.json").write_text(json.dumps(meta), encoding="utf-8")
            rep = rca.report(root=ROOT, archive_dir=adir, receipt_dir=rdir)
            self.assertEqual(len(rep["RCA04"]["archived_remeasurement"]), 11)
            self.assertEqual(len(rep["RCA03"]["external_sidecars"]), 11)
            self.assertEqual(rep["RCA08"]["gate"], "HOLD")
            self.assertIn("independent raw replay", rep["RCA08"]["missing"])

    def test_sensitivity_and_axial_scales(self):
        self.assertFalse(rca.sensitivity(4.18, 4.27, 0.1))
        self.assertTrue(rca.sensitivity(5.06, 4.333, 0.2))
        self.assertFalse(rca.sensitivity(5.06, 4.333, 0.4))
        self.assertTrue(rca.sensitivity(5.708, 4.193, 0.7))
        self.assertFalse(rca.sensitivity(5.718, 4.333, 0.7))

        r = rca.report()["RCA06"]
        self.assertEqual(set(r["wt_axial_c2_minus_c3_A"]), {"-0.7", "-0.4", "-0.2", "0", "0.2", "0.4", "0.7"})
        self.assertTrue(all(x > 0 for x in r["wt_axial_c2_minus_c3_A"].values()))
        self.assertEqual(sum(x["guaranteed_order"]["0.1"] for x in r["fixed_ligand"].values()), 8)
        self.assertEqual(sum(x["guaranteed_order"]["0.2"] for x in r["fixed_ligand"].values()), 6)
        self.assertEqual(sum(x["guaranteed_order"]["0.4"] for x in r["fixed_ligand"].values()), 3)
        self.assertEqual(sum(x["guaranteed_order"]["0.7"] for x in r["fixed_ligand"].values()), 1)

        qc = rca.parse((ROOT / "COFOLD/bcifs_wt_geometry_qc.json").read_bytes())
        for bad in (True, False, float("nan"), float("inf"), float("-inf")):
            with self.assertRaises(ValueError):
                rca.axial_scenario(qc, bad)
            with self.assertRaises(ValueError):
                rca.sensitivity(5.0, 4.0, bad)
        with self.assertRaises(ValueError):
            rca.sensitivity(5.0, 4.0, -0.1)

    def test_density_controls_conflict_and_2h7q(self):
        rca07 = rca.report()["RCA07"]
        chains = rca07["chains"]
        self.assertEqual(chains["2VE3/A"]["role"], "holdout_sensitivity_chain")
        self.assertEqual(chains["2VE3/B"]["role"], "holdout_candidate")
        self.assertEqual(chains["8X3E/A"]["role"], "stress_only")
        self.assertEqual(chains["8X3E/A"]["ligand_rscc"], "0.485")
        self.assertNotIn("rscc", chains["8X3E/A"])

        # 3G5H/A conflict explicitly flagged
        self.assertEqual(rca07["annotation_conflicts"], ["3G5H/A"])
        conflict = chains["3G5H/A"]["annotation_conflict"]
        self.assertIn("CYP121A1", conflict["audit_enzyme"])
        self.assertIn("CYP107H1", conflict["density_enzyme"])
        self.assertIn("cyclo(L-Tyr-L-Tyr)", conflict["audit_ligand"])
        self.assertIn("tetradecanoic acid", conflict["density_ligand"])

        # 2H7Q/A explicitly accounted for
        self.assertIn("2H7Q/A", rca07["density_only_excluded"])
        self.assertEqual(rca07["density_only_excluded"]["2H7Q/A"]["role"], "development_coordination_only")
        self.assertEqual(rca07["density_only_excluded"]["2H7Q/A"]["ligand_rscc"], "0.921")

        # CCD mismatch and unexpected conflict must fail loudly
        audit = rca.parse((ROOT / "ACT-BENCH/bench_r01_audit.json").read_bytes())
        density_lines = (ROOT / "PHASE-V/density.tsv").read_text(encoding="utf-8").splitlines()
        import csv
        import io
        density = list(csv.DictReader(io.StringIO("\n".join(density_lines)), delimiter="\t"))

        bad_audit = copy.deepcopy(audit)
        bad_audit[0]["expected_ccd"] = "XXX"
        with self.assertRaisesRegex(ValueError, "ccd mismatch"):
            rca.controls(bad_audit, density)

        bad_density = copy.deepcopy(density)
        bad_density[0]["enzyme"] = "CYP999Z1"
        with self.assertRaisesRegex(ValueError, "unexpected annotation conflict"):
            rca.controls(audit, bad_density)

    def test_references_template_column_scope(self):
        import csv
        import io
        pdb = list(csv.DictReader(io.StringIO((ROOT / "STR-R02/str_r02_heme_atlas.csv").read_text(encoding="utf-8"))))
        af = list(csv.DictReader(io.StringIO((ROOT / "STR-R03/af3_heme_panel_metrics.csv").read_text(encoding="utf-8"))))
        tpl = list(csv.DictReader(io.StringIO((ROOT / "STR-R03/template_manifest.tsv").read_text(encoding="utf-8")), delimiter="\t"))

        # Injecting 8E83 into template_4 must fail
        bad_tpl = copy.deepcopy(tpl)
        bad_tpl[0]["template_4"] = "8E83"
        with self.assertRaisesRegex(ValueError, "templates"):
            rca.references(pdb, af, bad_tpl)

        # Removing 5YLW from template_1 even if present in job name must still fail
        bad_tpl2 = copy.deepcopy(tpl)
        bad_af2 = copy.deepcopy(af)
        old_job = bad_tpl2[0]["job"]
        bad_tpl2[0]["job"] = "5YLW"
        bad_tpl2[0]["template_1"] = "XXXX"
        for row in bad_af2:
            if row["job"] == old_job:
                row["job"] = "5YLW"
        with self.assertRaisesRegex(ValueError, "templates"):
            rca.references(pdb, bad_af2, bad_tpl2)

    def test_invalid_inputs_and_strict_json(self):
        with self.assertRaisesRegex(ValueError, "duplicate field"):
            rca.parse('{"x":1,"x":2}')
        for bad_json in ('{"x":NaN}', '{"x":Infinity}', '{"x":-Infinity}'):
            with self.assertRaisesRegex(ValueError, "non-standard JSON constant"):
                rca.parse(bad_json)
        for v in (0, -1, True, False, "nan", "inf"):
            with self.assertRaises(ValueError):
                rca.distance(v)

    def test_cli_self_test_and_out_json(self):
        proc = subprocess.run(
            [sys.executable, "-IBS", "-X", "utf8", str(ROOT / "tools/heme_rca.py"), "--self-test"],
            capture_output=True,
            text=True,
            encoding="utf-8",
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertIn("PASS: heme_rca self-test", proc.stdout)

        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "replay.json"
            proc2 = subprocess.run(
                [sys.executable, "-IBS", "-X", "utf8", str(ROOT / "tools/heme_rca.py"), "--out-json", str(out)],
                capture_output=True,
                text=True,
                encoding="utf-8",
                check=False,
            )
            self.assertEqual(proc2.returncode, 0, msg=proc2.stderr)
            got = out.read_bytes()
            self.assertNotIn(b"\r\n", got)
            self.assertEqual(got, (ROOT / "docs/heme_rca.json").read_bytes())
