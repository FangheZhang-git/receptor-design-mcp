#!/usr/bin/env python3
"""Prepare protein complexes, detect static ProLIF contacts, and build one PyMOL session."""
import argparse
from collections import defaultdict
import hashlib
from importlib.metadata import version
import io
import json
import os
from pathlib import Path
import random
import re
import subprocess
import sys
import tempfile


TYPES = (
    "HBDonor", "HBAcceptor", "Cationic", "Anionic", "Hydrophobic",
    "PiStacking", "CationPi", "PiCation", "VdWContact",
)
RESIDUES = dict(zip(
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
    "ACDEFGHIKLMNPQRSTVWY",
))


def chain_sequence(text, chain):
    residues = {}
    for line in text.splitlines():
        if line.startswith("ATOM  ") and line[21] == chain:
            residues[line[22:27]] = RESIDUES.get(line[17:20], "X")
    return "".join(residues.values())


def atom_key(line):
    return line[21], line[22:26].strip() + line[26].strip(), line[12:16].strip()


def read_atoms(text):
    return {
        atom_key(line): tuple(float(line[i:i+8]) for i in (30, 38, 46))
        for line in text.splitlines() if line.startswith("ATOM  ")
    }


def extend_termini(text, receptor, ligand, np):
    chains = {}
    serial = 0
    model_count = 0
    for line in text.splitlines():
        record = line[:6].strip()
        if record == "MODEL":
            model_count += 1
        if record == "HETATM":
            raise ValueError("Use an ATOM-only protein complex without heterogens.")
        if record != "ATOM":
            continue
        if len(line) < 54 or line[16] != " ":
            raise ValueError("Resolve alternate locations and supply complete coordinate records.")
        serial = max(serial, int(line[6:11]))
        element = line[76:78].strip() or next(ch for ch in line[12:16] if ch.isalpha())
        if element.upper() in {"H", "D"}:
            continue
        chain, residue, atom = atom_key(line)
        atoms = chains.setdefault(chain, {}).setdefault(residue, {})
        if atom in atoms:
            raise ValueError(f"Duplicate atom {chain}:{residue}:{atom}.")
        atoms[atom] = line
    if model_count > 1 or receptor == ligand or set(chains) != {receptor, ligand}:
        raise ValueError("Each PDB must have one model and exactly the two specified chains.")

    output = []
    added = []
    for chain, residues in chains.items():
        original = [line for atoms in residues.values() for line in atoms.values()]
        output.extend(original)
        if chain == " ":
            # OpenMM's PDB writer may assign an ID to an unnamed chain. Use an
            # unambiguous ID during conversion and restore it in the final PDB.
            alias = "X" if "X" not in chains else "Y"
            output[-len(original):] = [line[:21] + alias + line[22:] for line in original]
        else:
            alias = chain
        terminal = next(reversed(residues))
        atoms = residues[terminal]
        if "OXT" not in atoms:
            if not {"C", "CA", "O"} <= atoms.keys():
                raise ValueError(f"Terminal residue {chain}:{terminal} needs C, CA and O for OXT placement.")
            c = np.array([float(atoms["C"][i:i+8]) for i in (30, 38, 46)])
            ca = np.array([float(atoms["CA"][i:i+8]) for i in (30, 38, 46)])
            o = np.array([float(atoms["O"][i:i+8]) for i in (30, 38, 46)])
            if min(np.linalg.norm(c - ca), np.linalg.norm(o - c)) < 0.1:
                raise ValueError(f"Degenerate terminal geometry at {chain}:{terminal}.")
            axis = (ca - c) / np.linalg.norm(ca - c)
            direction = (o - c) / np.linalg.norm(o - c)
            xyz = c + 1.25 * (2 * np.dot(direction, axis) * axis - direction)
            serial += 1
            if serial > 99999:
                raise ValueError("Atom serial exceeds the legacy PDB format.")
            output.append(f"ATOM  {serial:5}  OXT " + atoms["O"][17:21] + alias
                          + atoms["O"][22:30] + "".join(f"{v:8.3f}" for v in xyz)
                          + "  1.00  0.00           O")
            added.append(f"{chain.strip() or '<blank>'}:{terminal}")
        output.append("TER")
    return "\n".join(output + ["END", ""]), added


def prepare(text, receptor, ligand, path, np):
    import MDAnalysis as mda
    from openmm import Platform, unit
    from openmm.app import ForceField, Modeller, PDBFile

    # Work with a temporary chain label for a blank chain so all toolkits
    # agree on atom order. Restore the blank label in the display structure.
    alias = None
    if " " in (receptor, ligand):
        alias = "X" if "X" not in (receptor, ligand) else "Y"
    staged_text, added = extend_termini(text, receptor, ligand, np)
    original = read_atoms(staged_text)
    if not np.isfinite(list(original.values())).all():
        raise ValueError("Heavy-atom coordinates must be finite.")
    pdb = PDBFile(io.StringIO(staged_text))
    model = Modeller(pdb.topology, pdb.positions)
    expected = np.array(pdb.positions.value_in_unit(unit.angstrom))
    if len(expected) != len(original) or not np.allclose(
        expected, list(original.values()), rtol=0, atol=0.0001
    ):
        raise ValueError("OpenMM changed the input heavy-atom order, count, or coordinates.")
    random.seed(42)
    cpu = Platform.getPlatformByName("CPU")
    cpu.setPropertyDefaultValue("Threads", "1")
    model.addHydrogens(ForceField("amber14/protein.ff14SB.xml"), pH=7.4, platform=cpu)
    positions = np.array(model.positions.value_in_unit(unit.angstrom))
    heavy = [atom.index for atom in model.topology.atoms() if atom.element.symbol != "H"]
    displacement = float(np.linalg.norm(positions[heavy] - expected, axis=1).max())
    if displacement > 0.0001 or not np.isfinite(positions).all():
        raise ValueError("Hydrogen preparation moved heavy atoms or created invalid coordinates.")

    bonds = [(a.index, b.index) for a, b in model.topology.bonds()]
    elements = [atom.element.symbol for atom in model.topology.atoms()]
    hydrogen_lengths = [np.linalg.norm(positions[a] - positions[b]) for a, b in bonds
                        if "H" in (elements[a], elements[b])]
    if not hydrogen_lengths or max(hydrogen_lengths) > 1.5:
        raise ValueError("Hydrogen topology contains missing or implausibly long covalent bonds.")
    stream = io.StringIO()
    PDBFile.writeFile(model.topology, model.positions, stream, keepIds=True)
    prepared = stream.getvalue()
    readback = mda.Universe(io.StringIO(prepared), format="PDB")
    if len(readback.atoms) != len(elements) or not np.allclose(
        readback.atoms.positions, positions, rtol=0, atol=0.001
    ):
        raise ValueError("Prepared PDB atom order or coordinates differ from OpenMM.")
    readback.add_TopologyAttr("bonds", bonds)
    if alias:
        prepared = "\n".join(
            line[:21] + " " + line[22:] if line.startswith(("ATOM  ", "TER   "))
            and len(line) > 21 and line[21] == alias else line
            for line in prepared.splitlines()
        ) + "\n"
    path.write_text(prepared, encoding="ascii")
    actual_receptor = alias if receptor == " " else receptor
    actual_ligand = alias if ligand == " " else ligand
    return readback, actual_receptor, actual_ligand, added, displacement


def detect(universe, receptor, ligand, sites, np):
    import prolif as plf

    receptor_atoms = universe.atoms[universe.atoms.chainIDs == receptor]
    ligand_atoms = universe.atoms[universe.atoms.chainIDs == ligand]
    if len(receptor_atoms) + len(ligand_atoms) != len(universe.atoms) or not (
        len(receptor_atoms) and len(ligand_atoms)
    ):
        raise ValueError("The prepared structure does not have the two requested chains.")
    original = {
        residue.ix: f"{residue.resid}{residue.icode.strip()}"
        for residue in universe.residues
    }
    available = {original[residue.ix] for residue in receptor_atoms.residues}
    if not sites <= available:
        raise ValueError(f"Receptor sites not found: {', '.join(sorted(sites - available))}.")
    # ProLIF residue IDs do not include PDB insertion codes. Keep a distinct
    # internal position for each residue and map display atoms to the PDB.
    universe.residues.resids = np.arange(1, len(universe.residues) + 1)
    receptor_mol = plf.Molecule.from_mda(receptor_atoms, use_segid=False)
    ligand_mol = plf.Molecule.from_mda(ligand_atoms, use_segid=False)
    for mol, atom_group in ((receptor_mol, receptor_atoms), (ligand_mol, ligand_atoms)):
        if (len(mol.residues) != len(atom_group.residues)
            or not np.allclose(mol.GetConformer().GetPositions(), atom_group.positions,
                               rtol=0, atol=0.0001)):
            raise ValueError("ProLIF altered residue identities or atom order during conversion.")

    fingerprint = plf.Fingerprint(interactions=list(TYPES), count=True,
                                  implicit_hydrogens=False, use_segid=False)
    assignments = fingerprint.generate(receptor_mol, ligand_mol, residues="all", metadata=True)
    display = defaultdict(list)
    for (site, _), interactions in assignments.items():
        if sites and original[site.number - 1] not in sites:
            continue
        for kind, matches in interactions.items():
            match = min(matches, key=lambda item: item["distance"])
            receptor_index = match["parent_indices"]["ligand"]
            ligand_index = match["parent_indices"]["protein"]
            a = receptor_atoms.indices[list(receptor_index)].tolist()
            b = ligand_atoms.indices[list(ligand_index)].tolist()
            if kind not in {"PiStacking", "PiCation", "CationPi"}:
                distance = float(np.linalg.norm(
                    universe.atoms.positions[a[0]] - universe.atoms.positions[b[0]]
                ))
                if abs(distance - float(match["distance"])) > 0.002:
                    raise ValueError(f"Contact atom mapping disagrees with the ProLIF {kind} distance.")
            if kind not in {"PiStacking", "PiCation"}:
                a = [a[1] if kind == "HBDonor" else a[0]]
            if kind not in {"PiStacking", "CationPi"}:
                b = [b[1] if kind == "HBAcceptor" else b[0]]
            display[kind].append((a, b))
    return dict(display)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--complex", nargs=3, action="append", required=True,
                        metavar=("PDB", "RECEPTOR", "LIGAND"))
    parser.add_argument("--site", action="append", default=[], help="PDB position such as 42 or 57A")
    parser.add_argument("--candidate-id", action="append", help="BindPred ID for each --complex in input order")
    parser.add_argument("--pymol-python", default=sys.executable, help="Python that can import pymol2")
    parser.add_argument("--out", type=Path, required=True, help="New .pse file")
    args = parser.parse_args()
    output = args.out.resolve()
    if args.out.suffix.lower() != ".pse" or args.out.is_symlink() or output.exists():
        raise ValueError("Choose an unused .pse output path.")
    counts_path = output.with_suffix(".contacts.json")
    if counts_path.exists() or counts_path.is_symlink():
        raise ValueError("Choose an unused contact summary path beside the .pse.")
    ids = args.candidate_id
    if ids and (len(ids) != len(args.complex) or len(set(ids)) != len(ids)
                or any(not item.strip() or item != item.strip() for item in ids)):
        raise ValueError("Supply one unique, nonblank --candidate-id for each --complex, in input order.")
    if any(not re.fullmatch(r"-?\d+[A-Za-z]?", site) for site in args.site):
        raise ValueError("Sites must use PDB positions such as 42 or 57A.")

    import numpy as np

    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".prolif-", dir=output.parent) as work:
        directory = Path(work)
        records = []
        summaries = []
        for index, (filename, receptor, ligand) in enumerate(args.complex, 1):
            label = f"complex_{index:02}"
            try:
                receptor, ligand = (" " if c == "<blank>" else c for c in (receptor, ligand))
                if any(c != " " and not re.fullmatch(r"[A-Za-z0-9]", c) for c in (receptor, ligand)):
                    raise ValueError("Specify each chain with one alphanumeric ID or <blank>.")
                input_path = Path(filename)
                source = input_path.read_bytes()
                text = source.decode("ascii")
                prepared_path = directory / f"{label}.pdb"
                universe, rec, lig, oxt, displacement = prepare(
                    text, receptor, ligand, prepared_path, np
                )
                contacts = detect(universe, rec, lig, set(args.site), np)
            except (ValueError, OSError) as error:
                raise ValueError(f"{filename}: {error}") from error
            records.append({
                "group": label, "source": input_path.name, "sha256": hashlib.sha256(source).hexdigest(),
                "receptor": receptor.strip(), "ligand": ligand.strip(), "sites": args.site,
                "added_OXT": oxt, "heavy_atom_displacement_A": displacement, "contacts": contacts,
            })
            summaries.append({
                "group": label, "source": input_path.name, "sha256": records[-1]["sha256"],
                "candidate_id": ids[index - 1] if ids else None,
                "receptor_sequence": chain_sequence(text, receptor),
                "ligand_sequence": chain_sequence(text, ligand),
                "counts": {kind: len(contacts.get(kind, [])) for kind in TYPES},
            })
            print(f"{label}: {input_path.name}, {sum(map(len, contacts.values()))} displayed pair-category assignments",
                  flush=True)
        payload = {
            "inputs": records,
            "versions": {pkg: version(pkg) for pkg in ("prolif", "MDAnalysis", "rdkit", "openmm")},
        }
        (directory / "session.json").write_text(json.dumps(payload), encoding="utf-8")
        subprocess.run([args.pymol_python, "-E", str(Path(__file__).with_name("render.py")), str(directory)],
                       check=True)
        summary = {"scope": "selected_sites" if args.site else "whole_interface", "complexes": summaries}
        saved = directory / "counts.json"
        saved.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        os.link(saved, counts_path)
        try:
            os.link(directory / "contacts.pse", output)
        except OSError:
            counts_path.unlink()
            raise
    print(output)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, ImportError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"ProLIF session: {error}") from None
