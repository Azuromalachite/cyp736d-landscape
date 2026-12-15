# /// script
# requires-python = ">=3.10"
# dependencies = ["gemmi==0.7.5", "numpy>=1.24"]
# ///
"""Recompute alignment sensitivity, sulfate topology and packing from wwPDB coordinates."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import gemmi
import numpy as np

from audit_atlas import atlas, flag, group, table

WINDOWS = {
    "proximal_16ca": range(-2, 14),
    "l_helix_12ca": range(3, 15),
    "extended_19ca": range(-4, 15),
}
# Plant CYP76AH1 and sorghum cinnamate 4-hydroxylase, plus a bacterial sulfated P450 and
# a bacterial high-tilt control. All have chain A in the source atlas.
REFERENCES = (("5YLW", "A"), ("6VBY", "A"), ("1N40", "A"), ("4TPN", "A"))
PROPIONATES = {"O1A", "O2A", "O1D", "O2D"}
POLAR = {"N", "O", "S"}
ARG_N = {"NE", "NH1", "NH2"}
TOPOLOGY_CUTOFF = 4.0
PACKING_CUTOFF = 4.0


def atoms(residue):
    return [
        atom for atom in residue
        if atom.altloc in ("\x00", "A") and atom.occ > 0 and not atom.element.is_hydrogen
    ]


def point(atom):
    return np.array([atom.pos.x, atom.pos.y, atom.pos.z])


def residue_key(chain, residue):
    return f"{chain}:{residue.name}{str(residue.seqid).strip()}"


def angle(vector, other, unsigned=False):
    dot = float(vector @ other / (np.linalg.norm(vector) * np.linalg.norm(other)))
    return math.degrees(math.acos(np.clip(abs(dot) if unsigned else dot, -1.0, 1.0)))


def prepare(model, row):
    chain = model[row["cys_chain"]]
    hemes = [(res, {a.name: a for a in atoms(res)}) for res in model[row["chain"]] if res.name == "HEM"]
    cysteines = [(res, a) for res in chain if res.name == "CYS" for a in atoms(res) if a.name == "SG"]
    candidates = []
    for heme, sites in hemes:
        if not {"FE", "NA", "NB", "NC", "ND"}.issubset(sites):
            continue
        for cys, sulfur in cysteines:
            distance = sites["FE"].pos.dist(sulfur.pos)
            if distance < 4.5:
                candidates.append((abs(distance - float(row["fe_sg_A"])), heme, sites, cys, sulfur))
    if not candidates:
        raise ValueError("no eligible heme/cysteine pair")
    candidates.sort(key=lambda item: item[0])
    error, heme, sites, cys, sulfur = candidates[0]
    if error > 0.005 or (len(candidates) > 1 and candidates[1][0] - error < 0.001):
        raise ValueError(f"ambiguous or discordant atlas Fe–S match ({error:.4f} Å error)")
    fe = point(sites["FE"])
    normal = np.cross(point(sites["NA"]) - point(sites["NC"]), point(sites["NB"]) - point(sites["ND"]))
    if normal @ (point(sulfur) - fe) < 0:
        normal *= -1
    center = cys.seqid.num
    ca = {}
    for residue in chain:
        if residue.entity_type == gemmi.EntityType.Polymer and residue.seqid.icode == " ":
            for atom in atoms(residue):
                if atom.name == "CA":
                    ca[residue.seqid.num - center] = point(atom)
    return heme, sites, center, fe, normal, ca


def alignment(query, reference, offsets):
    if not all(offset in query[-1] and offset in reference[-1] for offset in offsets):
        return None
    mobile = np.array([query[-1][offset] for offset in offsets])
    fixed = np.array([reference[-1][offset] for offset in offsets])
    mobile_center, fixed_center = mobile.mean(axis=0), fixed.mean(axis=0)
    left, _, right = np.linalg.svd((mobile - mobile_center).T @ (fixed - fixed_center))
    sign = np.sign(np.linalg.det(left @ right))
    rotation = left @ np.diag([1, 1, sign]) @ right
    shift = fixed_center - mobile_center @ rotation
    rmsd = np.sqrt(np.mean(np.sum((mobile @ rotation + shift - fixed) ** 2, axis=1)))
    return rotation, shift, rmsd


def contacts(model, row, frame):
    _, sites, center, *_ = frame
    chain = model[row["cys_chain"]]
    polymer = [res for res in chain if res.entity_type == gemmi.EntityType.Polymer]
    loop = [(res, atom) for res in polymer if -5 <= res.seqid.num - center <= 2 for atom in atoms(res)]
    protein = [(res, atom) for res in polymer for atom in atoms(res) if atom.element.name in POLAR]
    prop = [sites[name] for name in sorted(PROPIONATES & sites.keys())]
    sulfates = [
        (mate.name, res) for mate in model for res in mate if res.name == "SO4"
        and any(a.pos.dist(b.pos) <= 4.5 for a in atoms(res) for _, b in loop)
    ]
    edges = []
    shared = []
    for side, source, ligand_atoms in [
        ("propionate", row["chain"], prop),
        *((residue_key(mate, res), mate, [a for a in atoms(res) if a.element.name == "O"])
          for mate, res in sulfates),
    ]:
        for ligand in ligand_atoms:
            for res, atom in protein:
                distance = ligand.pos.dist(atom.pos)
                if distance <= TOPOLOGY_CUTOFF:
                    edges.append((side, source, ligand.name, residue_key(chain.name, res),
                                  res.seqid.num - center, atom.name, distance,
                                  res.name == "ARG" and atom.name in ARG_N))
    for cutoff in (3.2, 3.5, 4.0):
        heme_arg = {e[3] for e in edges if e[0] == "propionate" and e[6] <= cutoff and e[7]}
        for mate, res in sulfates:
            label = residue_key(mate, res)
            sulfate_arg = {e[3] for e in edges if e[0] == label and e[6] <= cutoff and e[7]}
            shared.append((label, cutoff, ",".join(sorted(heme_arg)), ",".join(sorted(sulfate_arg)),
                           ",".join(sorted(heme_arg & sulfate_arg))))
    return edges, shared, sulfates


def heme_network(model, row, frame):
    _, sites, center, *_ = frame
    network = []
    for res in model[row["cys_chain"]]:
        if res.entity_type != gemmi.EntityType.Polymer:
            continue
        protein_atoms = atoms(res)
        if not protein_atoms:
            continue
        for part, names in (
            ("iron", {"FE"}),
            ("propionate_oxygen", PROPIONATES),
            ("remainder", sites.keys() - PROPIONATES - {"FE"}),
        ):
            pairs = [(sites[name], protein) for name in names & sites.keys() for protein in protein_atoms]
            if pairs:
                ligand, protein = min(pairs, key=lambda pair: (
                    pair[0].pos.dist(pair[1].pos), pair[0].name, pair[1].name,
                ))
                distance = ligand.pos.dist(protein.pos)
                if distance <= 4.0:
                    network.append((part, residue_key(row["cys_chain"], res), res.seqid.num - center,
                                    ligand.name, protein.name, distance))
    return network


def packing(structure, row, frame, sulfates):
    model = structure[0]
    _, sites, center, *_ = frame
    chain = model[row["cys_chain"]]
    search = gemmi.NeighborSearch(model, structure.cell, PACKING_CUTOFF).populate(include_h=False)
    sources = [
        ("loop", chain.name, residue_key(chain.name, res), atom)
        for res in chain if res.entity_type == gemmi.EntityType.Polymer
        and -5 <= res.seqid.num - center <= 2 for atom in atoms(res)
    ]
    sources.extend(("propionate", row["chain"], row["chain"], sites[name])
                   for name in sorted(PROPIONATES & sites.keys()))
    sources.extend(("sulfate", mate, residue_key(mate, res), atom)
                   for mate, res in sulfates for atom in atoms(res))
    records = []
    for kind, source_chain, source, atom in sources:
        for mark in search.find_atoms(atom.pos, atom.altloc, radius=PACKING_CUTOFF):
            neighbor = mark.to_cra(model)
            if (neighbor.residue.entity_type != gemmi.EntityType.Polymer
                or neighbor.atom.altloc not in ("\x00", "A") or neighbor.atom.occ <= 0):
                continue
            image = structure.cell.find_nearest_pbc_image(atom.pos, neighbor.atom.pos, mark.image_idx)
            if (image.same_asu() and neighbor.chain.name == source_chain) or image.dist() > PACKING_CUTOFF:
                continue
            category = "asu_other_chain" if image.same_asu() else "symmetry_mate"
            records.append((kind, source, atom.name, residue_key(neighbor.chain.name, neighbor.residue),
                            neighbor.atom.name, category, image.symmetry_code(), image.dist()))
    return sorted(set(records))


def run(cache, out):
    by_pdb = group(atlas(), "pdb_id")
    frames = {}
    provenance, issues = [], []
    edges, topology, overlaps, packing_rows, network = [], [], [], [], []
    coordinate_panel = set(REFERENCES)
    for pdb_id, rows in by_pdb.items():
        path = cache / f"{pdb_id}.cif.gz"
        if not path.is_file():
            path = cache / f"pdb_0000{pdb_id.lower()}.cif.gz"
        if not path.is_file():
            issues.append((pdb_id, "", "missing mmCIF"))
            continue
        structure = gemmi.read_structure(str(path))
        provenance.append((pdb_id, hashlib.sha256(path.read_bytes()).hexdigest()))
        for row in rows:
            key = (pdb_id, row["chain"])
            try:
                frame = prepare(structure[0], row)
            except (KeyError, ValueError) as error:
                issues.append((*key, str(error)))
                continue
            frames[key] = frame
            if pdb_id == "8E83" or key in coordinate_panel or (
                flag(row, "so4_near_cys_loop") and not flag(row, "so4_distal")
            ):
                contacts_found, shared, sulfates = contacts(structure[0], row, frame)
                edges.extend((*key, *edge) for edge in contacts_found)
                topology.extend((*key, *record) for record in shared)
                overlaps.extend((*key, residue_key(mate, res), np.array([point(a) for a in atoms(res)
                                 if a.element.name == "O"])) for mate, res in sulfates)
                if pdb_id == "8E83":
                    packing_rows.extend((*key, *record) for record in packing(structure, row, frame, sulfates))
                if pdb_id == "8E83" or key in coordinate_panel:
                    network.extend((*key, *record) for record in heme_network(structure[0], row, frame))
    absent_refs = set(REFERENCES) - frames.keys()
    if absent_refs:
        raise ValueError(f"Required reference frames missing: {sorted(absent_refs)}")
    geometry, internal = [], []
    for key, frame in frames.items():
        _, _, _, fe, normal, ca = frame
        for label, first, last in (("cys_loop", -2, 0), ("l_helix", 3, 14)):
            if first in ca and last in ca:
                internal.append((*key, label, angle(normal, ca[last] - ca[first], unsigned=True)))
        for ref_key in REFERENCES:
            reference = frames[ref_key]
            for window, offsets in WINDOWS.items():
                fitted = alignment(frame, reference, offsets)
                if fitted is None:
                    continue
                rotation, shift, rmsd = fitted
                geometry.append((*key, *ref_key, window, len(offsets), float(rmsd),
                                 angle(normal @ rotation, reference[4]),
                                 float(np.linalg.norm(fe @ rotation + shift - reference[3]))))
    prop_overlap = []
    for pdb_id, chain, sulfate, oxygen in overlaps:
        key = (pdb_id, chain)
        reference = frames[REFERENCES[0]]
        fitted = alignment(reference, frames[key], WINDOWS["proximal_16ca"])
        if fitted is not None and len(oxygen):
            rotation, shift, rmsd = fitted
            for name in sorted(PROPIONATES & reference[1].keys()):
                projected = point(reference[1][name]) @ rotation + shift
                distance = np.min(np.linalg.norm(oxygen - projected, axis=1))
                prop_overlap.append((*key, sulfate, name, float(rmsd), float(distance)))
    for name, columns, records in [
        ("coordinate_manifest", ("pdb", "sha256_cif_gz"), provenance),
        ("coordinate_exclusions", ("pdb", "chain", "reason"), issues),
        ("intrinsic_geometry", ("pdb", "chain", "axis", "angle_deg"), internal),
        ("alignment_sensitivity", ("pdb", "chain", "reference_pdb", "reference_chain", "window", "n_ca",
                                   "core_rmsd_A", "heme_tilt_deg", "fe_shift_A"), geometry),
        ("polar_contacts", ("pdb", "chain", "ligand_site", "ligand_chain", "ligand_atom", "protein_residue",
                            "protein_offset_from_cys", "protein_atom", "distance_A", "arginine_sidechain"), edges),
        ("sulfate_topology", ("pdb", "chain", "sulfate", "cutoff_A", "propionate_arg",
                             "sulfate_arg", "shared_arg"), topology),
        ("sulfate_reference_overlap", ("pdb", "chain", "sulfate", "5YLW_propionate_oxygen", "core_rmsd_A",
                                      "nearest_sulfate_oxygen_A"), prop_overlap),
        ("packing_contacts", ("pdb", "chain", "source_kind", "source_residue", "source_atom",
                              "polymer_residue", "polymer_atom", "category", "symmetry_code",
                              "distance_A"), packing_rows),
        ("heme_network", ("pdb", "chain", "heme_part", "protein_residue", "protein_offset_from_cys",
                          "heme_atom", "protein_atom", "distance_A"), network),
    ]:
        table(out / f"{name}.tsv", columns, records)
    print(json.dumps({"entries": len(provenance), "frames": len(frames), "exclusions": len(issues),
                      "alignments": len(geometry), "packing_contacts": len(packing_rows)}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--structures-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    run(args.structures_dir, args.out_dir)


if __name__ == "__main__":
    main()
