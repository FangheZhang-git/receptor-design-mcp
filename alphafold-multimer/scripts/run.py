"""Prepare AlphaFold-Multimer sequence pairs and summarize trusted local predictions."""

import argparse
import csv
import json
import math
from pathlib import Path
import pickle
import re
from tempfile import NamedTemporaryFile

INPUT_COLUMNS = ("candidate_id", "receptor_sequence", "ligand_sequence")
RESIDUES = dict(zip(
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
    "ACDEFGHIKLMNPQRSTVWY",
))
OUTPUT_COLUMNS = (
    "candidate_id", "rank", "model_name", "pdb_path", "iptm", "ptm", "ranking_confidence",
    "mean_plddt_ligand_A", "mean_plddt_receptor_B",
    "mean_pae_A_rows_B_columns_Angstrom", "mean_pae_B_rows_A_columns_Angstrom",
)
REVIEW = (
    "Review ipTM, pTM, interface residue pLDDT, and both cross-chain PAE blocks "
    "before using selected structures for interaction analysis."
)


def read_pairs(path):
    rows = []
    seen = set()
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        names = reader.fieldnames or []
        if not set(INPUT_COLUMNS).issubset(names) or len(names) != len(set(names)):
            raise ValueError(f"{path}: expected columns {', '.join(INPUT_COLUMNS)}")
        for row in reader:
            label = f"{path}:{reader.line_num}"
            target = row["candidate_id"] or ""
            if None in row or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,99}", target):
                raise ValueError(f"{label}: candidate_id must be a safe alphanumeric file stem")
            if target.casefold() in seen:
                raise ValueError(f"{label}: duplicate candidate_id {target}")
            seen.add(target.casefold())
            for column in INPUT_COLUMNS[1:]:
                if not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", row[column] or ""):
                    raise ValueError(f"{label}: {column} must contain uppercase canonical amino acids")
            rows.append({column: row[column] for column in INPUT_COLUMNS})
    if not rows:
        raise ValueError(f"{path}: supply at least one sequence pair")
    return rows


def save_csv(path, columns, rows):
    with NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=path.parent,
                            delete=False) as handle:
        temporary = Path(handle.name)
        try:
            writer = csv.DictWriter(handle, fieldnames=columns)
            writer.writeheader()
            writer.writerows(rows)
            handle.close()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def fasta_text(row):
    return f">ligand\n{row['ligand_sequence']}\n>receptor\n{row['receptor_sequence']}\n"


def prepare(source, root):
    rows = read_pairs(source)
    root.mkdir(parents=True, exist_ok=False)
    fastas = root / "fastas"
    fastas.mkdir()
    for row in rows:
        (fastas / f"{row['candidate_id']}.fasta").write_text(fasta_text(row), encoding="ascii")
    save_csv(root / "inputs.csv", INPUT_COLUMNS, rows)
    print(f"Prepared {len(rows)} FASTA inputs in {fastas}")


def verify_pdb(path, row):
    chains = {}
    with path.open(encoding="ascii") as handle:
        for line in handle:
            if line.startswith("ATOM  "):
                chain = chains.setdefault(line[21], {})
                residue_id = line[22:27]
                chain[residue_id] = RESIDUES.get(line[17:20], "X")
    expected = {"A": row["ligand_sequence"], "B": row["receptor_sequence"]}
    observed = {chain: "".join(residues.values()) for chain, residues in chains.items()}
    if observed != expected:
        raise ValueError(f"{path.name}: model chains do not match prepared ligand A and receptor B")


def collect_target(root, row, expected_count, np):
    target = row["candidate_id"]
    source = root / "models" / target
    if (root / "fastas" / f"{target}.fasta").read_text(encoding="ascii") != fasta_text(row):
        raise ValueError("prepared FASTA does not match inputs.csv")
    ranking = json.loads((source / "ranking_debug.json").read_text(encoding="utf-8"))
    names = ranking["order"]
    scores = ranking["iptm+ptm"]
    if len(names) != expected_count or len(set(names)) != len(names) or set(names) != set(scores):
        raise ValueError(f"expected {expected_count} ranked Multimer predictions")
    ligand_end = len(row["ligand_sequence"])
    length = ligand_end + len(row["receptor_sequence"])
    collected = []
    for index, name in enumerate(names):
        if not re.fullmatch(r"[A-Za-z0-9_-]+", name):
            raise ValueError(f"invalid prediction name {name!r}")
        pdb = source / f"ranked_{index}.pdb"
        verify_pdb(pdb, row)
        # These files must be from the researcher's trusted local AlphaFold run.
        with (source / f"result_{name}.pkl").open("rb") as handle:
            result = pickle.load(handle)
        iptm, ptm = float(result["iptm"]), float(result["ptm"])
        if not (0 <= iptm <= 1 and 0 <= ptm <= 1):
            raise ValueError(f"{name}: invalid ipTM or pTM")
        score = float(scores[name])
        if not math.isclose(score, 0.8 * iptm + 0.2 * ptm, rel_tol=0, abs_tol=1e-6):
            raise ValueError(f"{name}: ranking confidence disagrees with ipTM and pTM")
        plddt = np.asarray(result["plddt"])
        pae = np.asarray(result["predicted_aligned_error"])
        if plddt.shape != (length,) or not np.all((plddt >= 0) & (plddt <= 100)):
            raise ValueError(f"{name}: invalid per-residue pLDDT")
        if pae.shape != (length, length) or not np.all(np.isfinite(pae) & (pae >= 0)):
            raise ValueError(f"{name}: invalid PAE matrix")
        collected.append({
            "candidate_id": target, "rank": index + 1, "model_name": name,
            "pdb_path": pdb.relative_to(root).as_posix(), "iptm": iptm, "ptm": ptm,
            "ranking_confidence": score,
            "mean_plddt_ligand_A": float(plddt[:ligand_end].mean()),
            "mean_plddt_receptor_B": float(plddt[ligand_end:].mean()),
            "mean_pae_A_rows_B_columns_Angstrom": float(pae[:ligand_end, ligand_end:].mean()),
            "mean_pae_B_rows_A_columns_Angstrom": float(pae[ligand_end:, :ligand_end].mean()),
        })
    return collected


def summarize(root, samples):
    import numpy as np

    if samples < 1:
        raise ValueError("--predictions-per-model must be positive")
    rows = read_pairs(root / "inputs.csv")
    completed = []
    errors = []
    for row in rows:
        try:
            completed.extend(collect_target(root, row, 5 * samples, np))
        except (OSError, ValueError, TypeError, KeyError, EOFError, pickle.UnpicklingError) as error:
            errors.append({"candidate_id": row["candidate_id"], "error": str(error)})
    save_csv(root / "confidence.csv", OUTPUT_COLUMNS, completed)
    save_csv(root / "incomplete_targets.csv", ("candidate_id", "error"), errors)
    print(f"Collected {len(completed)} models from {len(rows) - len(errors)}/{len(rows)} targets.")
    if errors:
        print(f"See {root / 'incomplete_targets.csv'} for incomplete targets.")
    print(REVIEW)
    return 1 if errors else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    prep = commands.add_parser("prepare")
    prep.add_argument("sequence_csv", type=Path)
    prep.add_argument("run_directory", type=Path)
    summary = commands.add_parser("summarize")
    summary.add_argument("run_directory", type=Path)
    summary.add_argument("--predictions-per-model", type=int, default=5)
    args = parser.parse_args()
    try:
        if args.command == "prepare":
            prepare(args.sequence_csv, args.run_directory)
            return 0
        return summarize(args.run_directory, args.predictions_per_model)
    except (OSError, ValueError, ImportError) as error:
        parser.exit(1, f"AlphaFold-Multimer: {error}\n")


if __name__ == "__main__":
    raise SystemExit(main())
