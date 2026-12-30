"""CPU-only probes for geometric replay and scientific review gates."""
import unittest

import benchmark as b
import pose_checks as pc
import test_benchmark as fixtures


def example():
    atoms = {
        "fe": (("B", "HEM", "."), "FE", "FE", (0, 0, 0)),
        "heme": (("B", "HEM", "."), "C", "CHA", (1, 0, 0)),
        "sg": (("A", "CYS", "464"), "S", "SG", (0, 0, 3)),
        "ca": (("A", "CYS", "464"), "C", "CA", (2, 0, 3)),
    }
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
        for target in ("protein", "heme"):
            atoms = self.atoms.copy()
            group = atoms["ca" if target == "protein" else "heme"][0]
            atoms["probe"] = (group, "C", "probe", (0, 1, -6))
            inspect(atoms, self.mapping)
            atoms["probe"] = (group, "C", "probe", (0, 1, -5.999))
            with self.assertRaises(ValueError):
                inspect(atoms, self.mapping)
            self.assertEqual(inspect(atoms, self.mapping, 1)["clashes"][target], 1)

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
        for i, atom in enumerate(sorted(pc.SWAP)):
            x.rows[0]["metrics"]["atom_to_Fe_A"][atom] = 8+i
            x.rows[1]["metrics"]["atom_to_Fe_A"][pc.SWAP[atom]] = 8+i
        result = b.score(x.rows, x.data, x.checked, geo)
        self.assertFalse(result["review_required"])
        self.assertTrue(result["cases"][b.WT]["poses"][0]["swap"])
