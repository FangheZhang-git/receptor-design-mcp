#!/usr/bin/env python3
"""Screen completed RFdiffusion structures and record a reviewed ProteinMPNN cohort."""
import argparse
from collections import Counter
import gzip
import json
import os
from pathlib import Path
import warnings

from run import BACKBONE, digest, read_pdb


POLICY = {
    "intraresidue_backbone_bond_allowed_A": (0.9, 1.9),
    "peptide_C_N_allowed_A": (1.0, 1.8),
    "nonadjacent_backbone_overlap_below_A": 1.5,
    "reference_disulfide_SG_SG_allowed_A": (1.7, 2.5),
}


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def create_json(path, data):
    with path.open("x", encoding="utf-8") as handle:
        json.dump(data, handle, indent=2, allow_nan=False)
        handle.write("\n")


def completed_jobs(root, plan, plan_hash):
    complete, unavailable = {}, {}
    for job in plan["jobs"]:
        job_id = job["id"]
        directory = root / "results" / job_id
        path = directory / "status.json"
        status = load_json(path) if path.is_file() else {}
        if status.get("state") != "generated_pending_geometry_review":
            unavailable[job_id] = status.get("state", "not_started")
            continue
        if status.get("job") != job or status.get("plan_sha256") != plan_hash:
            raise ValueError(f"Completed job {job_id} does not match this plan.")
        hashes = status["structures"]
        native, = [name for name in hashes if name.endswith(".cif.gz")]
        if set(hashes) != {native, "backbone.pdb"}:
            raise ValueError(f"Job {job_id} lacks its native and PDB structures.")
        for name, checksum in hashes.items():
            structure = directory / name
            if not structure.is_file() or digest(structure) != checksum:
                raise ValueError(f"Structure hash mismatch for {job_id}: {name}.")
        complete[job_id] = {"native": directory / native, "pdb": directory / "backbone.pdb",
                            "native_sha256": hashes[native], "pdb_sha256": hashes["backbone.pdb"]}
    return complete, unavailable


def read_native(path):
    from Bio.PDB import MMCIFParser
    from Bio.PDB.PDBExceptions import PDBConstructionException

    try:
        with warnings.catch_warnings(record=True) as caught, gzip.open(path, "rt") as handle:
            warnings.simplefilter("always")
            structure = MMCIFParser(QUIET=False).get_structure("generated", handle)
    except PDBConstructionException as error:
        raise ValueError(str(error)) from error
    models = list(structure)
    if len(models) != 1:
        raise ValueError("Expected one model in the native structure.")
    residues, atoms = {}, {}
    for chain in models[0]:
        for residue in chain:
            hetero, number, insertion = residue.id
            if hetero != " " or insertion.strip() or residue.is_disordered():
                raise ValueError(f"Residue {chain.id}{number} needs mapping review.")
            key = (chain.id, number)
            if key in residues:
                raise ValueError(f"Duplicate residue {key}.")
            residues[key] = residue.resname
            for atom in residue:
                atom_key = (*key, atom.name)
                if atom.is_disordered() or atom_key in atoms:
                    raise ValueError(f"Alternate or duplicate atom {atom_key}.")
                atoms[atom_key] = atom.coord.astype(float)
    return residues, atoms, [str(item.message) for item in caught]


def atom_label(key):
    chain, position, name = key
    return f"{chain}{position}:{name}"


def pair_label(left, right):
    return f"{atom_label(left)}--{atom_label(right)}"


def distance(atoms, left, right, np):
    return float(np.linalg.norm(np.asarray(atoms[left]) - np.asarray(atoms[right])))


def geometry_flags(residues, atoms, np):
    bonds = {}
    lo, hi = POLICY["intraresidue_backbone_bond_allowed_A"]
    peptide_lo, peptide_hi = POLICY["peptide_C_N_allowed_A"]
    for chain, number in sorted(residues):
        for name_a, name_b in (("N", "CA"), ("CA", "C"), ("C", "O")):
            a, b = (chain, number, name_a), (chain, number, name_b)
            if a in atoms and b in atoms:
                value = distance(atoms, a, b, np)
                if not lo <= value <= hi:
                    bonds[pair_label(a, b)] = value
        a, b = (chain, number, "C"), (chain, number + 1, "N")
        if (chain, number + 1) in residues and a in atoms and b in atoms:
            value = distance(atoms, a, b, np)
            if not peptide_lo <= value <= peptide_hi:
                bonds[pair_label(a, b)] = value

    overlaps = {}
    keys = sorted(key for key in atoms if key[2] in BACKBONE)
    points = np.asarray([atoms[key] for key in keys])
    limit_squared = POLICY["nonadjacent_backbone_overlap_below_A"] ** 2
    for i, left in enumerate(keys):
        squared = np.sum((points[i + 1:] - points[i]) ** 2, axis=1)
        for offset in np.flatnonzero(squared < limit_squared):
            right = keys[i + 1 + offset]
            if left[0] == right[0] and abs(left[1] - right[1]) <= 1:
                continue
            overlaps[pair_label(left, right)] = float(np.sqrt(squared[offset]))
    return bonds, overlaps


def reference_disulfides(residues, atoms, np):
    from itertools import combinations

    sulfurs = sorted(key for key in atoms if key[2] == "SG" and residues[key[:2]] == "CYS")
    lo, hi = POLICY["reference_disulfide_SG_SG_allowed_A"]
    return [(left, right) for left, right in combinations(sulfurs, 2)
            if lo <= distance(atoms, left, right, np) <= hi]


def screen_job(item, expected, masks, ref_bonds, ref_overlaps, disulfides, np):
    bad, review = [], []
    report = {"severe_defects": bad, "review_reasons": review}
    try:
        residues, atoms, parser_warnings = read_native(item["native"])
        report["parser_warnings"] = parser_warnings
        if parser_warnings:
            review.append("Parser warnings; inspect the report.")
        if residues.keys() != expected.keys():
            raise ValueError("Chain and residue positions differ from the reference.")
        missing = [atom_label((*key, name)) for key in sorted(expected) for name in BACKBONE
                   if (*key, name) not in atoms]
        report["missing_backbone_atoms"] = missing
        if missing:
            bad.append("Missing required backbone atoms.")
        nonfinite = [atom_label(key) for key, xyz in atoms.items() if not np.isfinite(xyz).all()]
        report["nonfinite_atoms"] = nonfinite
        if nonfinite:
            bad.append("Nonfinite coordinates.")
        else:
            bonds, overlaps = geometry_flags(residues, atoms, np)
            report["gross_bond_flags_A"] = bonds
            report["severe_backbone_overlaps_A"] = overlaps
            if bonds.keys() - ref_bonds.keys():
                bad.append("New gross backbone or peptide bond distortion.")
            if overlaps.keys() - ref_overlaps.keys():
                bad.append("New nonadjacent backbone overlap below 1.5 Å.")
            if bonds.keys() & ref_bonds.keys() or overlaps.keys() & ref_overlaps.keys():
                review.append("Flag also present in the reference; compare severity.")

        unexpected = [f"{c}{n}" for (c, n), name in expected.items()
                      if (c, n) not in masks and residues[c, n] != name]
        report["identity_changes_outside_targets"] = unexpected
        if unexpected:
            review.append("Unexpected sequence changes outside the mutation sites.")

        report["disulfides"] = []
        lo, hi = POLICY["reference_disulfide_SG_SG_allowed_A"]
        for a, b in disulfides:
            pair = pair_label(a, b)
            if a not in atoms or b not in atoms:
                bad.append(f"Missing reference disulfide sulfur: {pair}.")
                report["disulfides"].append({"pair": pair, "distance_A": None})
                continue
            value = distance(atoms, a, b, np)
            if not lo <= value <= hi:
                bad.append(f"Disrupted reference disulfide: {pair}.")
            report["disulfides"].append({"pair": pair, "distance_A": value if np.isfinite(value) else None})

        metadata_path = item["native"].with_suffix("").with_suffix(".json")
        metrics = load_json(metadata_path).get("metrics", {})
        count = metrics.get("n_clashing.interresidue_clashes_w_sidechain", 0)
        report["reported_sidechain_clashes"] = count
        report["native_metadata_sha256"] = digest(metadata_path)
        if count > 0:
            review.append("RFdiffusion reported side-chain clashes.")
    except (ValueError, OSError, KeyError) as error:
        review.append(f"Inspection error: {error}")
    report["status"] = "severe_defect" if bad else "needs_review" if review else "passes_coarse_screen"
    return report


def screen(root, plan, plan_hash, completed, unavailable, out):
    import numpy as np
    import Bio

    chains, atoms = read_pdb((root / "input.pdb").read_text())
    expected = {(c, n): name for c, residues in chains.items() for n, name in residues.items()}
    masks = {(plan["receptor"], n) for n in plan["sequence_mask"]}
    ref_bonds, ref_overlaps = geometry_flags(expected, atoms, np)
    disulfides = reference_disulfides(expected, atoms, np)
    reports = {}
    for job_id, item in completed.items():
        report = screen_job(item, expected, masks, ref_bonds, ref_overlaps, disulfides, np)
        report["native_sha256"] = item["native_sha256"]
        report["pdb_sha256"] = item["pdb_sha256"]
        reports[job_id] = report
        reasons = report["severe_defects"] + report["review_reasons"]
        if reasons:
            print(f"{job_id}: {report['status']}. {' '.join(reasons)}")
    counts = dict(Counter(report["status"] for report in reports.values()))
    by_level = {}
    for job in plan["jobs"]:
        if job["id"] in reports:
            level = str(job["partial_t_A"])
            by_level.setdefault(level, Counter())[reports[job["id"]]["status"]] += 1
    out.parent.mkdir(parents=True, exist_ok=True)
    create_json(out, {
        "plan_sha256": plan_hash, "policy": POLICY, "biopython": Bio.__version__,
        "reference_bond_flags_A": ref_bonds, "reference_overlap_flags_A": ref_overlaps,
        "reference_disulfides": [pair_label(a, b) for a, b in disulfides],
        "counts": counts, "by_partial_t": by_level,
        "unavailable_jobs": unavailable, "reports": reports,
    })
    print(f"Screened {len(reports)} structures: {counts}. Unavailable jobs: {len(unavailable)}.")
    print(out)


def handoff(root, plan, plan_hash, completed, unavailable, args):
    exclusions = {}
    for job_id, reason in args.exclude:
        if job_id not in completed or job_id in exclusions or not reason.strip():
            raise ValueError(f"Each exclusion needs a unique completed job ID and a reason: {job_id}")
        exclusions[job_id] = reason.strip()

    reports = {}
    screen_record = None
    out = args.out.resolve()
    if args.screen_report:
        check = load_json(args.screen_report)
        reports = check["reports"]
        if check["plan_sha256"] != plan_hash or reports.keys() != completed.keys():
            raise ValueError("Screen report does not cover the current completed jobs for this plan.")
        for job_id, item in completed.items():
            if any(reports[job_id][field] != item[field] for field in ("native_sha256", "pdb_sha256")):
                raise ValueError(f"Screen report hash mismatch for {job_id}.")
        screen_record = {"path": os.path.relpath(args.screen_report.resolve(), out.parent),
                         "sha256": digest(args.screen_report)}

    kept = []
    for job_id, item in completed.items():
        if job_id not in exclusions:
            kept.append({
                "job_id": job_id, "pdb": os.path.relpath(item["pdb"], out.parent),
                "pdb_sha256": item["pdb_sha256"],
                "native_structure": os.path.relpath(item["native"], out.parent),
                "native_sha256": item["native_sha256"],
                "screen_status": reports.get(job_id, {}).get("status"),
            })
    out.parent.mkdir(parents=True, exist_ok=True)
    create_json(out, {
        "plan_sha256": plan_hash, "reference_pdb": os.path.relpath(root / "input.pdb", out.parent),
        "reference_pdb_sha256": plan["input_sha256"], "receptor": plan["receptor"],
        "ligand": plan["ligand"], "mutation_sites": plan["sequence_mask"],
        "screen": "performed" if args.screen_report else "skipped_by_researcher",
        "screen_record": screen_record, "proteinmpnn_inputs": kept,
        "planned_backbone_order": [job["id"] for job in sorted(
            plan["jobs"], key=lambda job: (job["partial_t_A"], job["seed"])
        )],
        "researcher_exclusions": [{"job_id": job_id, "reason": reason}
                                  for job_id, reason in exclusions.items()],
        "unavailable_jobs": unavailable,
    })
    print(f"ProteinMPNN handoff: {len(kept)} structures, {len(exclusions)} researcher exclusions, "
          f"{len(unavailable)} unavailable jobs.")
    print(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    run_screen = commands.add_parser("screen", help="Run the optional historical coarse screen")
    make_handoff = commands.add_parser("handoff", help="Record the researcher-reviewed cohort")
    for command in (run_screen, make_handoff):
        command.add_argument("run_directory", type=Path)
        command.add_argument("--out", type=Path, required=True, help="New JSON output path")
    mode = make_handoff.add_mutually_exclusive_group(required=True)
    mode.add_argument("--screen-report", type=Path)
    mode.add_argument("--skip-screen", action="store_true")
    make_handoff.add_argument("--exclude", action="append", nargs=2, default=[],
                              metavar=("JOB_ID", "REASON"))
    args = parser.parse_args()
    root = args.run_directory.resolve()
    plan_path = root / "plan.json"
    plan = load_json(plan_path)
    plan_hash = digest(plan_path)
    if digest(root / "input.pdb") != plan["input_sha256"]:
        raise ValueError("The staged input PDB changed after planning.")
    if args.out.suffix.lower() != ".json" or args.out.exists() or args.out.is_symlink():
        raise ValueError("Choose an unused .json output path.")
    completed, unavailable = completed_jobs(root, plan, plan_hash)
    if not completed:
        raise ValueError("There are no completed structures to review.")
    if args.action == "screen":
        screen(root, plan, plan_hash, completed, unavailable, args.out.resolve())
    else:
        handoff(root, plan, plan_hash, completed, unavailable, args)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, ImportError) as error:
        raise SystemExit(f"RFdiffusion3 review: {error}") from None
