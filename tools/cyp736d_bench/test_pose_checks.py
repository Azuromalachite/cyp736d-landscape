"""CPU-only probes for geometric replay and scientific review gates."""
import unittest

import benchmark as b
import pose_checks as pc
import test_benchmark as fixtures


def example():
    atoms = {}
    for elem, name, pt in fixtures.synthetic_hem_atoms((0.0, 0.0, 0.0)):
        key = "fe" if name == "FE" else (name if name in ("NA", "NB", "NC", "ND") else "hem_" + name)
        atoms[key] = (("B", "HEM", "."), elem.upper(), name, pt)
    seq = fixtures.synthetic_sequences()[b.WT]
    for pos, aa in enumerate(seq, 1):
        comp, atom_defs = fixtures.RESIDUE_ATOMS[aa]
        if pos == 464:
            coords = {
                "SG": (0.0, 0.0, 3.0), "CA": (2.0, 0.0, 3.0),
                "N": (2.0, 1.4, 4.0), "C": (3.4, 0.0, 4.0),
                "O": (4.6, 0.0, 4.0), "CB": (1.2, 0.0, 4.0),
            }
            for elem, name in atom_defs:
                key = "sg" if name == "SG" else ("ca" if name == "CA" else f"cys464_{name}")
                atoms[key] = (("A", comp, "464"), elem, name, coords[name])
        else:
            base_z = 12.0 + pos * 0.5
            for a_i, (elem, name) in enumerate(atom_defs):
                atoms[f"p{pos}_{name}"] = (("A", comp, str(pos)), elem, name, (10.0 + a_i * 1.4, 10.0, base_z))
    mapping = dict(fe="fe", sg="sg", ligand={k: k for k in b.ATOMS})
    for i, label in enumerate(sorted(b.ATOMS)):
        atoms[label] = (("L", "LIG", "."), label[0], label, (i/5, 1, -4))
    return atoms, mapping


def move(atoms, transform):
    return {i: (*v[:3], transform(i, *v[3])) for i, v in atoms.items()}


def inspect(atoms, mapping, count=0):
    return pc.inspect_model(atoms, mapping, {"clashes_lt2A": count})


class PoseTests(unittest.TestCase):
    def setUp(self):
        self.atoms, self.mapping = example()
        self.ref = inspect(self.atoms, self.mapping)

    def test_format_invariance(self):
        renamed = {str(i): (v[0], v[1], "other", tuple(map(float, v[3])))
                   for i, v in enumerate(reversed(list(self.atoms.values())))}
        self.assertEqual(self.ref["digest"], pc.coordinate_id(renamed))
        self.assertNotEqual(self.ref["digest"], pc.coordinate_id(
            move(self.atoms, lambda i, x, y, z: (x, y, z + (i == "O7")))))

    def test_clash_counts_and_boundary(self):
        for target, probe_id in (("protein", "p1_CB"), ("heme", "hem_O1A")):
            atoms = self.atoms.copy()
            atoms[probe_id] = (*atoms[probe_id][:3], (0, 1, -6))
            inspect(atoms, self.mapping)
            atoms[probe_id] = (*atoms[probe_id][:3], (0, 1, -5.999))
            with self.assertRaises(ValueError):
                inspect(atoms, self.mapping)
            self.assertEqual(inspect(atoms, self.mapping, 1)["clashes"][target], 1)

    def test_heme_and_protein_completeness_guards(self):
        # 42-atom HEM rejected.
        less_hem = {k: v for k, v in self.atoms.items() if k != "hem_O1A"}
        with self.assertRaisesRegex(ValueError, "43-atom HEM"):
            inspect(less_hem, self.mapping)
        # 44-atom HEM rejected.
        more_hem = dict(self.atoms, hem_extra=(("B", "HEM", "."), "C", "C99", (6, 0, 0)))
        with self.assertRaisesRegex(ValueError, "43-atom HEM"):
            inspect(more_hem, self.mapping)
        # Wrong HEM stoichiometry (43 atoms, wrong elements) rejected.
        bad_elem = dict(self.atoms)
        bad_elem["hem_C1"] = (*bad_elem["hem_C1"][:1], "N", *bad_elem["hem_C1"][2:])
        with self.assertRaisesRegex(ValueError, "43-atom HEM"):
            inspect(bad_elem, self.mapping)
        # Missing protein sidechain heavy atom rejected.
        missing_sc = {k: v for k, v in self.atoms.items() if k != "p1_CB"}
        with self.assertRaisesRegex(ValueError, "incomplete protein residue"):
            inspect(missing_sc, self.mapping)
        # Truncated protein (< 400 residues) rejected.
        truncated = {k: v for k, v in self.atoms.items()
                     if v[0][0] != "A" or int(v[0][2]) <= 10 or v[0][2] == "464"}
        with self.assertRaisesRegex(ValueError, "incomplete or non-contiguous"):
            inspect(truncated, self.mapping)
        # C-terminal OXT on final residue (470) is accepted.
        with_oxt = dict(self.atoms, p470_OXT=(("A", "ALA", "470"), "O", "OXT", (19.0, 10.0, 247.0)))
        inspect(with_oxt, self.mapping)

    def test_distal_hemisphere_enforced_in_score(self):
        self.assertTrue(self.ref["distal"])
        proximal = move(self.atoms, lambda i, x, y, z: (x, y - 6.0, -z) if i in b.ATOMS else (x, y, z))
        prox_info = inspect(proximal, self.mapping)
        self.assertFalse(prox_info["distal"])
        self.assertGreater(prox_info["centroid_z_A"], 0)
        x, geo = self.panel()
        geo[b.WT, 101, "reference"] = dict(prox_info, digest=geo[b.WT, 101, "reference"]["digest"])
        geo[b.WT, 101, "candidate"] = dict(prox_info, digest=geo[b.WT, 101, "candidate"]["digest"])
        result = b.score(x.rows, x.data, x.checked, geo)
        self.assertEqual(result["cases"][b.WT]["holds"][0], [101, "geometry_hold", "geometry_hold"])
        self.assertFalse(result["controls_preserved"])
        self.assertTrue(result["review_required"])
        self.assertIsNone(result["median_case_speedup"])

    def test_degenerate_frame(self):
        atoms = move(self.atoms, lambda i, x, y, z: (0 if i == "ca" else x, y, z))
        with self.assertRaises(ValueError):
            inspect(atoms, self.mapping)

    def test_global_rigid_motion(self):
        atoms = move(self.atoms, lambda i, x, y, z: (7-z, 5+x, 2-y))
        self.assertEqual(pc.compare(self.ref, inspect(atoms, self.mapping))["max_A"], 0)

    def test_ligand_rotation(self):
        atoms = move(self.atoms, lambda i, x, y, z: (-x, -y, z) if i in b.ATOMS else (x, y, z))
        self.assertTrue(pc.compare(self.ref, inspect(atoms, self.mapping))["alert"])

    def test_coherent_swap_only(self):
        self.mapping["ligand"].update(pc.SWAP)
        pose = pc.compare(self.ref, inspect(self.atoms, self.mapping))
        self.assertTrue(pose["swap"])
        self.assertEqual(pose["max_A"], 0)
        self.mapping["ligand"].update(C3p="C3p", C5p="C5p")
        self.assertGreater(pc.compare(self.ref, inspect(self.atoms, self.mapping))["max_A"], 0)

    def panel(self):
        x = fixtures.Audit()
        x.setUp()
        geo = {}
        for row in x.rows:
            key = (row["case"], row["seed"], row["arm"])
            geo[key] = dict(self.ref, digest=b.fingerprint(list(key)+["geo"]))
        return x, geo

    def test_coordinate_reuse(self):
        x, geo = self.panel()
        a, c, other = list(geo)[:3]
        geo[c]["digest"] = geo[a]["digest"]
        result = b.score(x.rows, x.data, x.checked, geo)
        self.assertTrue(result["cases"][b.WT]["poses"][0]["identical_coordinates"])
        for digest in (geo[a]["digest"], x.checked["cases"][b.WT]["coordinate_sha256"]):
            geo[other]["digest"] = digest
            with self.assertRaises(ValueError):
                b.score(x.rows, x.data, x.checked, geo)

    def test_pose_veto_and_swap_before_drift(self):
        x, geo = self.panel()
        cand = geo[b.WT, 101, "candidate"]
        cand["local"] = dict(self.ref["local"], O7=(20, 0, 0))
        result = b.score(x.rows, x.data, x.checked, geo)
        self.assertIsNone(result["median_case_speedup"])
        self.assertEqual(result["timing_only_speedup"], 2)
        cand["local"] = {pc.SWAP.get(k, k): v for k, v in self.ref["local"].items()}
        cand["heme"] = {pc.SWAP.get(k, k): v for k, v in self.ref["heme"].items()}
        for i, atom in enumerate(sorted(pc.SWAP)):
            x.rows[0]["metrics"]["atom_to_Fe_A"][atom] = 8+i
            x.rows[1]["metrics"]["atom_to_Fe_A"][pc.SWAP[atom]] = 8+i
        result = b.score(x.rows, x.data, x.checked, geo)
        self.assertFalse(result["review_required"])
        self.assertTrue(result["cases"][b.WT]["poses"][0]["swap"])

    def test_cross_seed_labels(self):
        x, geo = self.panel()
        for row in x.rows:
            if row["case"] != b.WT:
                continue
            key = (b.WT, row["seed"], row["arm"])
            flip = (row["seed"] % 2 == 0) ^ (row["arm"] == "candidate")
            if flip:
                for frame in ("local", "heme"):
                    geo[key][frame] = {pc.SWAP.get(k, k): v for k, v in self.ref[frame].items()}
            name = "C6p" if flip else "C2p"
            m = row["metrics"]
            m["closest_atom_to_Fe"] = name
            m["atom_to_Fe_A"][name] = 3.3 + (0.15 if row["arm"] == "candidate" else 0)
        wt = b.score(x.rows, x.data, x.checked, geo)["cases"][b.WT]
        self.assertEqual({v[2] for v in wt["nearest_margins_A"]}, {"C2p"})
        self.assertEqual(wt["exact"], 4)
        self.assertEqual(wt["systematic_A"], {"C2p_to_Fe_A": 0.15})

    def test_independent_heme_frame(self):
        for moving in ({"ca"}, {"ca"} | b.ATOMS, b.ATOMS):
            atoms = move(self.atoms, lambda k,x,y,z: (-y,x,z) if k in moving else (x,y,z))
            result = pc.dual_frame(self.ref, inspect(atoms, self.mapping))
            self.assertEqual(result["cys_alert"], moving != ({"ca"} | b.ATOMS))
            self.assertEqual(result["heme"]["alert"], "C2" in moving)
            self.assertTrue(result["alert"])
            self.assertEqual(result["frame_disagreement"], "ca" in moving)
        with self.assertRaises(ValueError):
            inspect({k:v for k,v in self.atoms.items() if k!="NA"}, self.mapping)
