#!/usr/bin/env python3
"""Calculate and plot per-residue Rosetta cross-interface scores."""
import argparse
from collections import Counter
import csv
from decimal import Decimal, InvalidOperation
import hashlib
import math
from pathlib import Path
import re
import subprocess


DISTANCE_FIELDS = (
    "chain", "residue_number", "insertion_code", "residue_name",
    "minimum_heavy_atom_distance_A",
)


def select_residues(path, cutoff, names):
    rows = {}
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or not set(DISTANCE_FIELDS).issubset(reader.fieldnames):
            raise ValueError("Supply the full minimum-distance CSV with the documented columns.")
        for line in reader:
            chain, number, insertion, name, distance = (line[field] for field in DISTANCE_FIELDS)
            if None in (chain, number, insertion, name, distance):
                raise ValueError(f"Incomplete distance CSV row {reader.line_num}.")
            key = (chain.strip(), int(number), insertion.strip())
            value = Decimal(distance)
            if key in rows or not value.is_finite() or value < 0:
                raise ValueError(f"Duplicate residue or invalid distance in CSV row {reader.line_num}.")
            rows[key] = (name.strip().upper(), value)
    if len({chain for chain, _, _ in rows}) != 1:
        raise ValueError("The distance CSV must contain residues from exactly one receptor chain.")

    if cutoff is not None:
        if not cutoff.is_finite() or cutoff < 0:
            raise ValueError("The cutoff must be finite and nonnegative.")
        selected = {key for key, (_, distance) in rows.items() if distance <= cutoff}
    else:
        selected = set()
        for name in names:
            match = re.fullmatch(r"([A-Za-z]{3})(-?\d+)?([A-Za-z]?)", name)
            if match is None or (match[2] is None and match[3]):
                raise ValueError(f"Invalid residue name {name!r}. Use e.g. LYS42 or GLU57A.")
            residue_name, number, insertion = match.groups()
            hits = {
                key for key, (record_name, _) in rows.items()
                if record_name == residue_name.upper()
                and (number is None or key[1:] == (int(number), insertion))
            }
            if not hits:
                raise ValueError(f"No receptor residue matches {name!r}.")
            selected.update(hits)
    if not selected:
        raise ValueError("The selection contains no receptor residues.")
    return rows, selected


def read_complex(text, rows):
    residues = {}
    model_count = 0
    for line in text.splitlines():
        record = line[:6].strip()
        if record == "MODEL":
            model_count += 1
        if record == "HETATM":
            raise ValueError("Use the two-chain ATOM-only PDB from the distance stage.")
        if record == "ATOM":
            if len(line) < 54 or line[16] != " ":
                raise ValueError("Use a PDB with complete coordinate fields and resolved alternate locations.")
            key = (line[21].strip(), int(line[22:26]), line[26].strip())
            name = line[17:20].strip()
            if residues.setdefault(key, name) != name:
                raise ValueError(f"Multiple residue types at PDB position {key}.")
    chains = {chain for chain, _, _ in residues}
    receptor = next(iter(rows))[0]
    if model_count > 1 or len(chains) != 2 or receptor not in chains:
        raise ValueError("The PDB must contain one model and two chains, including the CSV receptor.")
    if {key: name for key, name in residues.items() if key[0] == receptor} != {
        key: name for key, (name, _) in rows.items()
    }:
        raise ValueError("The PDB receptor and full distance CSV differ in residue IDs or names.")
    ligand, = chains - {receptor}
    return residues, receptor, ligand


def read_breakdown(path, expected, selected, ligand):
    totals = dict.fromkeys(selected, Decimal("0.000"))
    counts = Counter()
    residues = {}
    pairs = set()
    columns = None
    fields = {"resi1", "resi2", "pdbid1", "pdbid2", "restype1", "restype2", "total"}
    with path.open() as handle:
        for line in handle:
            if not line.startswith("SCORE:"):
                continue
            parts = line.split()[1:]
            if fields.issubset(parts):
                columns = parts
                continue
            if columns is None or len(parts) != len(columns):
                raise ValueError("Unexpected Rosetta score table format.")
            row = dict(zip(columns, parts))
            first_index = int(row["resi1"])
            first = row["pdbid1"]
            if row["restype2"] == "onebody":
                if first_index in residues or first not in expected or expected[first][1] != row["restype1"]:
                    raise ValueError(f"Rosetta changed or duplicated residue {first}.")
                residues[first_index] = first
                continue
            second_index = int(row["resi2"])
            second = row["pdbid2"]
            if (
                residues.get(first_index) != first or residues.get(second_index) != second
                or expected[first][1] != row["restype1"] or expected[second][1] != row["restype2"]
            ):
                raise ValueError("Rosetta pair identities do not match the pose residue mapping.")
            first_key, second_key = expected[first][0], expected[second][0]
            if second_key in selected and first_key[0] == ligand:
                first_key, second_key = second_key, first_key
            if first_key in selected and second_key[0] == ligand:
                pair = (first_key, second_key)
                value = Decimal(row["total"])
                if pair in pairs or not value.is_finite():
                    raise ValueError("Duplicate or non-finite Rosetta cross-chain pair.")
                pairs.add(pair)
                totals[first_key] += value
                counts[first_key] += 1
    if len(residues) != len(expected) or set(residues.values()) != set(expected):
        raise ValueError("Rosetta did not retain the complete two-chain residue mapping.")
    return totals, counts


def write_histogram(path, scores):
    bins = Counter(math.floor(score) for score in scores)
    lower = min(bins)
    upper = max(bins) + 1
    span = upper - lower
    maximum = max(bins.values())
    interval = max(1, (maximum + 4) // 5)
    y_max = interval * ((maximum + interval - 1) // interval)
    left, top, width, height = 85, 55, 680, 285
    bottom = top + height

    def label(x, y, text, extra=""):
        return f'<text x="{x}" y="{y}" text-anchor="middle" {extra}>{text}</text>'

    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 800 425" role="img">',
        '<title>Rosetta receptor residue energy distribution</title>',
        '<desc>Selected receptor residue counts in one REU bins.</desc>',
        '<rect width="800" height="425" fill="white"/>',
        '<g font-family="sans-serif" font-size="13" fill="#172735">',
        label(425, 32, "Rosetta receptor residue energy distribution", 'font-size="22"'),
    ]
    for tick in range(0, y_max + 1, interval):
        y = bottom - height * tick / y_max
        svg.append(f'<path d="M {left} {y} h {width}" stroke="#d8e1e8"/>')
        svg.append(label(left - 22, y + 4, tick))
    bin_width = width / span
    for edge, count in sorted(bins.items()):
        x = left + bin_width * (edge - lower)
        bar_height = height * count / y_max
        svg.append(f'<rect x="{x:.4f}" y="{bottom - bar_height:.4f}" '
                   f'width="{bin_width:.4f}" height="{bar_height:.4f}" fill="#28678a"/>')
    svg.append(f'<path d="M {left} {top} v {height} h {width}" fill="none" stroke="#172735"/>')
    tick_step = max(1, (span + 9) // 10)
    for tick in range(lower, upper + 1, tick_step):
        x = left + (tick - lower) * bin_width
        svg.append(f'<path d="M {x} {bottom} v 5" stroke="#172735"/>')
        svg.append(label(x, bottom + 23, tick))
    svg.append(label(425, 399, "Summed receptor–ligand pair score (REU)"))
    svg.append(label(21, 197, "Selected receptor residues", 'transform="rotate(-90 21 197)"'))
    path.write_text("\n".join(svg + ["</g>", "</svg>"]) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("distances", type=Path, help="Full receptor minimum-distance CSV")
    parser.add_argument("pdb", type=Path, help="Matching two-chain PDB")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--residues", nargs="+", help="Receptor identifiers such as LYS42 or GLU57A")
    mode.add_argument("--cutoff", type=Decimal, help="Inclusive distance cutoff in Å")
    parser.add_argument("--preview", action="store_true", help="Validate and list selection only")
    parser.add_argument("--rosetta", type=Path, help="Rosetta residue_energy_breakdown executable")
    parser.add_argument("--database", type=Path, help="Matching Rosetta database directory")
    parser.add_argument("--out", type=Path, help="New output directory")
    args = parser.parse_args()

    rows, selected = select_residues(args.distances, args.cutoff, args.residues)
    original = args.pdb.read_bytes()
    text = original.decode("ascii")
    residues, receptor, ligand = read_complex(text, rows)
    print(f"Receptor {receptor or '<blank>'}; ligand {ligand or '<blank>'}; "
          f"{len(selected)} of {len(rows)} receptor residues selected.")
    if args.preview:
        for key, (name, distance) in rows.items():
            if key in selected:
                print(f"{name}{key[1]}{key[2]}  {distance} Å")
        return
    if not (args.rosetta and args.rosetta.is_file() and args.database and args.database.is_dir()):
        raise ValueError("Supply an installed --rosetta executable and its matching --database.")
    if args.out is None:
        raise ValueError("Supply --out with a new output directory.")

    alias = ("X" if "X" not in (receptor, ligand) else "Y") if "" in (receptor, ligand) else None
    expected = {}
    for key, name in residues.items():
        chain, number, insertion = key
        pdbid = f"{number}{chain or alias}" + (f":{insertion}" if insertion else "")
        expected[pdbid] = (key, name)

    out = args.out.resolve()
    out.mkdir(parents=True)
    staged = out / "complex.pdb"
    command = [
        str(args.rosetta.resolve()), "-database", str(args.database.resolve()), "-in:no_fconfig",
        "-in:file:s", staged.name, "-out:file:silent", "rosetta_breakdown.sc",
        "-score:weights", "ref2015", "-constant_seed", "-jran", "42",
        "-packing:pack_missing_sidechains", "true", "-packing:no_optH", "true",
    ]
    if alias:
        text = "\n".join(
            line[:21] + alias + line[22:] if line.startswith(("ATOM  ", "TER   "))
            and len(line) > 21 and line[21] == " " else line for line in text.splitlines()
        ) + "\n"
    staged.write_text(text, encoding="ascii")
    log_path = out / "rosetta.log"
    try:
        with log_path.open("w", encoding="utf-8") as log:
            log.write(f"Input PDB SHA-256: {hashlib.sha256(original).hexdigest()}\n")
            log.write(f"Distance CSV SHA-256: {hashlib.sha256(args.distances.read_bytes()).hexdigest()}\n")
            selection = f"distance <= {args.cutoff} Å" if args.cutoff is not None else ", ".join(args.residues)
            log.write(f"Receptor {receptor or '<blank>'}; ligand {ligand or '<blank>'}; selection {selection}\n")
            if alias:
                log.write(f"Temporary Rosetta ID for blank chain: {alias}\n")
            log.flush()
            subprocess.run(command, cwd=out, stdout=log, stderr=subprocess.STDOUT, check=True)
    except subprocess.CalledProcessError as error:
        raise ValueError(f"Rosetta exited with code {error.returncode}. Inspect {log_path}.") from error
    finally:
        staged.unlink()

    totals, counts = read_breakdown(out / "rosetta_breakdown.sc", expected, selected, ligand)
    with (out / "rosetta_residue_scores.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow((*DISTANCE_FIELDS, "reported_pair_count", "cross_interface_score_REU"))
        for key, (name, distance) in rows.items():
            if key in selected:
                writer.writerow((*key, name, distance, counts[key], f"{totals[key] + Decimal(0):.3f}"))
    write_histogram(out / "rosetta_energy_distribution.svg", totals.values())
    print(f"Score range: {min(totals.values()):.3f} to {max(totals.values()):.3f} REU. "
          f"{sum(counts[key] == 0 for key in selected)} residues had no reported pairs.")
    print(out)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, InvalidOperation) as error:
        raise SystemExit(f"Rosetta residue energy: {error}") from None
