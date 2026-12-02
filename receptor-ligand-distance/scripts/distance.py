#!/usr/bin/env python3
"""Inspect a legacy PDB and measure minimum receptor–ligand distances."""
import argparse
import csv
from decimal import Decimal, InvalidOperation
import hashlib
import json
import math
from pathlib import Path
import platform
import re


def read_models(source):
    models = {}
    current = None
    explicit = False
    for line in source.splitlines():
        record = line[:6].strip()
        if record == "MODEL":
            explicit = True
            current = int(line[10:14])
            if current in models:
                raise ValueError(f"Duplicate MODEL serial {current}.")
            models[current] = {}
        elif record == "ENDMDL":
            current = None
        elif record == "ATOM":
            if len(line) < 54:
                raise ValueError("Incomplete ATOM record.")
            if current is None and explicit:
                raise ValueError("ATOM record outside a MODEL block.")
            model = models.setdefault(current if explicit else 1, {})
            chain = line[21].strip() or "<blank>"
            residue = (int(line[22:26]), line[26].strip())
            model.setdefault(chain, {}).setdefault(residue, []).append(line)
    if not any(models.values()):
        raise ValueError("No ATOM records found. Supply a legacy PDB complex.")
    return models


def element(line):
    return line[76:78].strip().upper() or next(
        (letter.upper() for letter in line[12:16] if letter.isalpha()), ""
    )


def retain_atoms(records):
    heavy = [line for line in records if element(line) not in {"H", "D"}]
    occupancies = {}
    for line in heavy:
        label = line[16].strip()
        if label:
            occupancy = float(line[54:60])
            if not math.isfinite(occupancy):
                raise ValueError("Alternate-location occupancy must be finite.")
            occupancies.setdefault(label, []).append(occupancy)
    selected = min(
        occupancies, key=lambda label: (-sum(occupancies[label]) / len(occupancies[label]), label),
        default="",
    )
    atoms = {}
    for line in heavy:
        label = line[16].strip()
        if label and label != selected:
            continue
        name = line[12:16].strip()
        previous = atoms.get(name)
        if previous and previous[16].strip() == label:
            raise ValueError("Duplicate atom name in a selected residue and alternate location.")
        if previous is None or label:
            atoms[name] = line
    retained = list(atoms.values())
    if len({line[17:20] for line in retained}) > 1:
        raise ValueError("Multiple residue names remain at one selected PDB position.")
    return retained


def coordinates(records):
    points = []
    for line in records:
        fields = [line[start:start + 8].strip() for start in (30, 38, 46)]
        if not all(re.fullmatch(r"[+-]?\d+\.\d{3}", field) for field in fields):
            raise ValueError("Expected finite PDB coordinates with three decimal places.")
        points.append([int(field.replace(".", "")) for field in fields])
    return points


def write_histogram(path, squared_distances, np):
    counts = np.bincount([math.isqrt(squared) // 1000 for squared in squared_distances])
    upper = len(counts)
    left, top, width, height = 85, 55, 680, 285
    bottom = top + height
    interval = max(1, math.ceil(int(max(counts)) / 5))
    y_max = interval * math.ceil(int(max(counts)) / interval)

    def label(x, y, value, extra=""):
        return f'<text x="{x}" y="{y}" text-anchor="middle" {extra}>{value}</text>'

    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 800 425" role="img">',
        '<title>Receptor minimum-distance distribution</title>',
        '<desc>Receptor residue counts in one ångström bins.</desc>',
        '<rect width="800" height="425" fill="white"/>',
        '<g font-family="sans-serif" font-size="13" fill="#172735">',
        label(425, 32, "Receptor minimum-distance distribution", 'font-size="22"'),
    ]
    for count in range(0, y_max + 1, interval):
        y = bottom - height * count / y_max
        svg.append(f'<path d="M {left} {y} h {width}" stroke="#d8e1e8"/>')
        svg.append(label(left - 22, y + 4, count))
    bin_width = width / upper
    for index, count in enumerate(counts):
        if count:
            x = left + bin_width * index
            bar_height = height * count / y_max
            svg.append(
                f'<rect x="{x:.4f}" y="{bottom - bar_height:.4f}" '
                f'width="{bin_width:.4f}" height="{bar_height:.4f}" fill="#28678a"/>'
            )
    svg.append(f'<path d="M {left} {top} v {height} h {width}" fill="none" stroke="#172735"/>')
    for tick in range(0, upper + 1, max(1, math.ceil(upper / 10))):
        x = left + tick * bin_width
        svg.append(f'<path d="M {x} {bottom} v 5" stroke="#172735"/>')
        svg.append(label(x, bottom + 23, tick))
    svg.append(label(425, 399, "Minimum heavy-atom distance to ligand (Å)"))
    svg.append(label(21, 197, "Receptor residues", 'transform="rotate(-90 21 197)"'))
    path.write_text("\n".join(svg + ["</g>", "</svg>"]) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdb", type=Path)
    parser.add_argument("--list-chains", action="store_true")
    parser.add_argument("--model", type=int, help="PDB MODEL serial")
    parser.add_argument("--receptor", help="Receptor chain ID")
    parser.add_argument("--ligand", help="Ligand chain ID")
    parser.add_argument("--out", type=Path, help="New output directory")
    parser.add_argument("--cutoff", type=Decimal, default=Decimal("8"), help="Inclusive cutoff in Å")
    args = parser.parse_args()

    original = args.pdb.read_bytes()
    models = read_models(original.decode("ascii"))
    if args.model is not None and args.model not in models:
        raise ValueError(f"Model {args.model} is absent. Available models: {list(models)}.")
    if args.list_chains:
        for serial, chains in models.items():
            if args.model is None or args.model == serial:
                inventory = ", ".join(f"{chain} ({len(residues)} residues)"
                                      for chain, residues in chains.items())
                print(f"Model {serial}: {inventory}")
        return

    if args.model is None and len(models) != 1:
        raise ValueError(f"Supply --model. Available models: {list(models)}.")
    serial = args.model if args.model is not None else next(iter(models))
    chains = models[serial]
    if args.receptor is None or args.ligand is None:
        raise ValueError(f"Supply both --receptor and --ligand. Available chains: {list(chains)}.")
    if args.receptor == args.ligand or any(
        chain not in chains for chain in (args.receptor, args.ligand)
    ):
        raise ValueError(f"Choose two distinct chains from {list(chains)}.")
    if args.out is None:
        raise ValueError("Supply --out with a new output directory.")
    if not args.cutoff.is_finite() or args.cutoff < 0:
        raise ValueError("Cutoff must be finite and nonnegative.")

    try:
        import numpy as np
    except ImportError as error:
        raise ValueError("Install NumPy in this Python environment to calculate distances.") from error

    selected = {}
    for chain in (args.receptor, args.ligand):
        selected[chain] = {}
        for residue, records in chains[chain].items():
            atoms = retain_atoms(records)
            if atoms:
                selected[chain][residue] = atoms
        if not selected[chain]:
            raise ValueError(f"Chain {chain} has no retained heavy atoms.")

    ligand_points = np.array(
        coordinates(line for atoms in selected[args.ligand].values() for line in atoms),
        dtype=np.int64,
    )
    # The PDB coordinate fields cannot represent a separation of 20,000 Å.
    cutoff_squared = int((min(args.cutoff, Decimal("20000")) * 1000) ** 2)
    rows = []
    within_cutoff = []
    squared_distances = []
    for (number, insertion), atoms in selected[args.receptor].items():
        points = np.array(coordinates(atoms), dtype=np.int64)
        squared = min(int(np.sum((ligand_points - point) ** 2, axis=1).min()) for point in points)
        distance = math.sqrt(squared) / 1000
        chain_id = "" if args.receptor == "<blank>" else args.receptor
        row = (chain_id, number, insertion, atoms[0][17:20].strip(), distance)
        rows.append(row)
        squared_distances.append(squared)
        if squared <= cutoff_squared:
            within_cutoff.append(row)

    names = {
        "complex": "selected_complex.pdb",
        "all_distances": "receptor_minimum_distances.csv",
        "within_cutoff": "receptor_residues_within_cutoff.csv",
        "histogram": "minimum_distance_distribution.svg",
    }
    args.out.mkdir(parents=True)
    with (args.out / names["complex"]).open("w", encoding="ascii") as handle:
        for residues in selected.values():
            for atoms in residues.values():
                for line in atoms:
                    handle.write(line[:16] + " " + line[17:] + "\n")
            handle.write("TER\n")
        handle.write("END\n")

    columns = ["chain", "residue_number", "insertion_code", "residue_name",
               "minimum_heavy_atom_distance_A"]
    for key, data in (("all_distances", rows), ("within_cutoff", within_cutoff)):
        with (args.out / names[key]).open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(columns)
            writer.writerows(data)

    distances = [row[-1] for row in rows]
    write_histogram(args.out / names["histogram"], squared_distances, np)
    manifest = {
        "schema_version": 1,
        "input_sha256": hashlib.sha256(original).hexdigest(),
        "model": serial,
        "receptor_chain": args.receptor,
        "ligand_chain": args.ligand,
        "atom_selection": "ATOM excluding H and D; highest mean altloc occupancy per residue",
        "distance_definition": "Minimum Euclidean distance from each receptor residue to ligand",
        "units": "angstrom",
        "cutoff_A": str(args.cutoff),
        "cutoff_inclusive": True,
        "histogram_bin_width_A": 1,
        "receptor_residue_count": len(rows),
        "ligand_residue_count": len(selected[args.ligand]),
        "within_cutoff_count": len(within_cutoff),
        "zero_distance_count": distances.count(0),
        "distance_range_A": [min(distances), max(distances)],
        "python_version": platform.python_version(),
        "numpy_version": np.__version__,
        "files": names,
    }
    (args.out / "distance_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, InvalidOperation, ImportError) as error:
        raise SystemExit(f"Distance analysis: {error}") from None
