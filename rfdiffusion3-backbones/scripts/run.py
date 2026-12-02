#!/usr/bin/env python3
"""Plan and run two-chain RFdiffusion3 partial diffusion with recorded settings."""
import argparse
import gzip
import hashlib
import importlib.metadata
import inspect
import json
import math
from pathlib import Path
import re
import sys
import traceback


LEVELS = (2, 6, 10, 14)
SEEDS = range(26092701, 26092716)
CHECKPOINT_HASH = "9b3f85923e0d51e9453e15cdd2f8c666e7ce096a60577f57d11bbc54ae6d67c1"
BACKBONE = ("N", "CA", "C", "O")


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def read_pdb(text):
    chains = {}
    fields = {}
    model_count = 0
    for line in text.splitlines():
        record = line[:6].strip()
        if record == "MODEL":
            model_count += 1
        if record == "HETATM":
            raise ValueError("Use the ATOM-only two-chain coordinate extract.")
        if record != "ATOM":
            continue
        if len(line) < 54 or line[16] != " " or line[26] != " ":
            raise ValueError("The compatible PDB input has complete coordinate fields, resolved alternate sites, and no insertion codes.")
        chain = line[21]
        if not re.fullmatch(r"[A-Za-z0-9]", chain):
            raise ValueError("Each partner needs a one-character alphanumeric chain ID.")
        number, name = int(line[22:26]), line[17:20].strip()
        residues = chains.setdefault(chain, {})
        if residues.setdefault(number, name) != name:
            raise ValueError(f"Residue {chain}{number} has conflicting identities.")
        atom = line[12:16].strip()
        key = (chain, number, atom)
        xyz = tuple(float(line[i:i+8]) for i in (30, 38, 46))
        if key in fields or not all(map(math.isfinite, xyz)):
            raise ValueError(f"Duplicate atom or non-finite coordinate at {key}.")
        fields[key] = xyz
    if model_count > 1 or len(chains) != 2:
        raise ValueError("The PDB must have one model and exactly two chains.")
    for chain, residues in chains.items():
        if list(residues) != list(range(min(residues), max(residues) + 1)) or min(residues) < 1:
            raise ValueError(f"Chain {chain} needs contiguous positive residue numbers in PDB order.")
        for number in residues:
            if not all((chain, number, atom) in fields for atom in BACKBONE):
                raise ValueError(f"Missing backbone atom at {chain}{number}.")
    return chains, fields


def prepare_plan(args):
    original = args.pdb.read_bytes()
    chains, _ = read_pdb(original.decode("ascii"))
    if args.receptor == args.ligand or set(chains) != {args.receptor, args.ligand}:
        raise ValueError(f"Choose distinct receptor and ligand IDs from {list(chains)}.")
    receptor = args.receptor
    receptor_positions = set(chains[receptor])
    masked = set(args.sequence_mask)
    if not masked <= receptor_positions:
        raise ValueError("Every mutation site must be present in the receptor chain.")
    movable = set()
    for window in args.movable or []:
        if not re.fullmatch(r"\d+(?:-\d+)?", window):
            raise ValueError(f"Invalid coordinate window {window!r}.")
        start, end = (map(int, window.split("-")) if "-" in window else (int(window), int(window)))
        if start > end or start not in receptor_positions or end not in receptor_positions:
            raise ValueError(f"Coordinate window {window} is outside the receptor.")
        movable.update(range(start, end + 1))
    if args.movable is None:
        for site in masked:
            movable.update(n for n in range(site - 2, site + 3) if n in receptor_positions)
    if not masked <= movable:
        raise ValueError("Every sequence-masked residue must lie in a movable window.")
    if not receptor_positions - movable:
        raise ValueError("At least one receptor residue must remain fixed for this protocol.")

    out = args.out.resolve()
    out.mkdir(parents=True)
    path = out / "input.pdb"
    path.write_bytes(original)
    settings_path = Path(__file__).resolve().parents[1] / "references" / "inference-settings.json"
    config = json.loads(settings_path.read_text())
    # Use the ligand first, matching the reference contig convention.
    contig = ",/0,".join(f"{chain}{min(chains[chain])}-{max(chains[chain])}"
                       for chain in (args.ligand, receptor))
    fixed = {}
    for chain in (args.ligand, receptor):
        for number in chains[chain]:
            if chain != receptor or number not in movable:
                fixed[f"{chain}{number}"] = "ALL"
    jobs = []
    for seed in SEEDS:
        for level in LEVELS:
            jobs.append({"id": f"t{level:02}_seed{seed}", "partial_t_A": level, "seed": seed})
    plan = {
        "input_sha256": digest(path), "checkpoint_sha256": CHECKPOINT_HASH, "foundry": "0.2.0",
        "receptor": receptor, "ligand": args.ligand, "movable": sorted(movable),
        "sequence_mask": sorted(masked), "jobs": jobs, "config": config,
        "specification": {
            "input": "input.pdb", "contig": contig, "select_fixed_atoms": fixed,
            "select_unfixed_sequence": {f"{receptor}{n}": "ALL" for n in sorted(masked)},
            "redesign_motif_sidechains": False,
        },
    }
    write_json(out / "plan.json", plan)
    print(f"Plan: {len(jobs)} backbones, contig {contig}, movable residues {sorted(movable)}, "
          f"sequence mask {sorted(masked)}.")
    print(out / "plan.json")


def inspect_structure(native, export, chains, reference, plan):
    import numpy as np
    from biotite.structure.io import pdb, pdbx

    with gzip.open(native, "rt") as handle:
        cif = pdbx.CIFFile.read(handle)
    stack = pdbx.get_structure(cif, use_author_fields=True)
    if stack.stack_depth() != 1 or not np.isfinite(stack.coord).all():
        raise ValueError("RFdiffusion output must have one model with finite coordinates.")
    atoms = stack[0]
    coords = {}
    identity = {}
    for chain, number, name, atom, xyz in zip(
        atoms.chain_id, atoms.res_id, atoms.res_name, atoms.atom_name, atoms.coord
    ):
        key = (str(chain), int(number), str(atom))
        if key in coords or identity.setdefault(key[:2], str(name)) != name:
            raise ValueError(f"Duplicate atom or conflicting residue identity at {key}.")
        coords[key] = xyz
    expected = {(chain, n): name for chain, residues in chains.items() for n, name in residues.items()}
    if identity.keys() != expected.keys():
        raise ValueError("RFdiffusion output changed the chain and residue position mapping.")
    receptor = plan["receptor"]
    masked = set(plan["sequence_mask"])
    for key, name in expected.items():
        if identity[key] != name and not (key[0] == receptor and key[1] in masked):
            raise ValueError(f"RFdiffusion changed a fixed sequence identity at {key}.")
        if not all((*key, atom) in coords for atom in BACKBONE):
            raise ValueError(f"RFdiffusion output lacks a backbone atom at {key}.")

    anchors = [(receptor, n, atom) for n in chains[receptor] if n not in plan["movable"]
               for atom in BACKBONE]
    x = np.array([coords[key] for key in anchors], dtype=float)
    y = np.array([reference[key] for key in anchors], dtype=float)
    x_centered, y_centered = x - x.mean(axis=0), y - y.mean(axis=0)
    if min(np.linalg.matrix_rank(x_centered), np.linalg.matrix_rank(y_centered)) < 2:
        raise ValueError("Fixed receptor backbone atoms do not define a reliable rigid fit.")
    u, _, vh = np.linalg.svd(x_centered.T @ y_centered)
    correction = np.eye(3)
    if np.linalg.det(u @ vh) < 0:
        correction[-1, -1] = -1
    displacement = np.linalg.norm(x_centered @ u @ correction @ vh - y_centered, axis=1)
    peptide_ranges = {}
    for chain, residues in chains.items():
        numbers = list(residues)
        distances = [float(np.linalg.norm(coords[chain, a, "C"] - coords[chain, b, "N"]))
                     for a, b in zip(numbers, numbers[1:])]
        peptide_ranges[chain] = [min(distances), max(distances)] if distances else []

    pdb_file = pdb.PDBFile()
    pdb_file.set_structure(atoms)
    pdb_file.write(str(export))
    exported, roundtrip = read_pdb(export.read_text())
    if (
        {(c, n): name for c, res in exported.items() for n, name in res.items()} != identity
        or roundtrip.keys() != coords.keys()
        or any(not np.allclose(roundtrip[key], xyz, rtol=0, atol=0.001) for key, xyz in coords.items())
    ):
        raise ValueError("PDB export changed atom identities or coordinates beyond PDB precision.")
    return {
        "fixed_receptor_fit_atoms": len(anchors),
        "fixed_receptor_backbone_RMSD_A": float(np.sqrt(np.mean(displacement ** 2))),
        "fixed_receptor_backbone_max_displacement_A": float(displacement.max()),
        "peptide_C_N_range_A_by_chain": peptide_ranges,
    }


def run_job(root, job, plan, checkpoint, chains, reference, runtime):
    import numpy as np
    import torch
    from omegaconf import OmegaConf
    from rfd3.inference.input_parsing import DesignInputSpecification
    from rfd3.model.inference_sampler import SampleDiffusionWithMotif
    from rfd3.run_inference import run_inference

    directory = root / "results" / job["id"]
    status_path = directory / "status.json"
    if directory.exists():
        status = json.loads(status_path.read_text()) if status_path.is_file() else {}
        if (
            status.get("state") == "generated_pending_geometry_review"
            and status.get("plan_sha256") == runtime["plan_sha256"]
            and all(
                (directory / path).is_file() and digest(directory / path) == checksum
                for path, checksum in status["structures"].items()
            )
        ):
            print(f"Reusing verified outputs: {job['id']}", flush=True)
            return
        raise ValueError(f"Existing incomplete or changed attempt: {directory}")

    directory.mkdir(parents=True)
    try:
        spec = {**plan["specification"], "input": str(root / "input.pdb"),
                "partial_t": float(job["partial_t_A"])}
        write_json(directory / "inputs.json", {"design": spec})
        config = OmegaConf.create({
            **plan["config"], "inputs": str(directory / "inputs.json"),
            "out_dir": str(directory / "native"), "ckpt_path": str(checkpoint), "seed": job["seed"],
        })
        OmegaConf.save(config, directory / "resolved_config.yaml", resolve=True)
        write_json(directory / "environment.json", runtime)
        write_json(status_path, {"state": "running", "job": job})

        atoms = DesignInputSpecification(**spec).build()
        keys = list(zip(atoms.chain_id.tolist(), atoms.res_id.tolist()))
        if set(keys) != {(c, n) for c, residues in chains.items() for n in residues}:
            raise ValueError("RFdiffusion input contig changed the chain or residue mapping.")
        receptor = plan["receptor"]
        movable, masked = set(plan["movable"]), set(plan["sequence_mask"])
        if not (
            np.isfinite(atoms.coord).all()
            and np.array_equal(atoms.is_motif_atom_with_fixed_coord.astype(bool),
                               [c != receptor or n not in movable for c, n in keys])
            and np.array_equal(atoms.is_motif_atom_with_fixed_seq.astype(bool),
                               [c != receptor or n not in masked for c, n in keys])
            and np.allclose(atoms.partial_t, job["partial_t_A"])
        ):
            raise ValueError("RFdiffusion parser did not apply the planned masks or partial noise.")

        original_schedule = SampleDiffusionWithMotif._construct_inference_noise_schedule
        calls = []

        def checked_schedule(self, device, partial_t=None):
            if partial_t is None:
                raise ValueError("RFdiffusion sampler received no partial noise.")
            value = torch.as_tensor(partial_t).detach().float().cpu()
            if not torch.isfinite(value).all() or not torch.allclose(
                value, torch.full_like(value, job["partial_t_A"])
            ):
                raise ValueError("RFdiffusion sampler received the wrong partial noise.")
            schedule = original_schedule(self, device=device, partial_t=partial_t)
            if not torch.isfinite(schedule).all() or float(schedule.max()) > job["partial_t_A"] + 1e-5:
                raise ValueError("RFdiffusion sampler constructed an unexpected noise schedule.")
            calls.append({"partial_t_A": job["partial_t_A"], "entries": schedule.numel(),
                          "maximum_noise_A": float(schedule.max())})
            write_json(directory / "sampler_verification.json", calls)
            return schedule

        SampleDiffusionWithMotif._construct_inference_noise_schedule = checked_schedule
        try:
            run_inference(config)
        finally:
            SampleDiffusionWithMotif._construct_inference_noise_schedule = original_schedule
        structures = list((directory / "native").glob("*.cif.gz"))
        if len(structures) != 1 or not calls:
            raise ValueError("Expected one native structure and verified sampler evidence.")
        native, = structures
        export = directory / "backbone.pdb"
        report = inspect_structure(native, export, chains, reference, plan)
        write_json(directory / "geometry.json", report)
        write_json(status_path, {"state": "generated_pending_geometry_review", "job": job,
                                 "plan_sha256": runtime["plan_sha256"],
                                 "structures": {str(p.relative_to(directory)): digest(p)
                                                for p in (native, export)}})
        print(f"{job['id']}: {export}", flush=True)
    except BaseException:
        write_json(status_path, {"state": "failed", "job": job, "error": traceback.format_exc()})
        raise


def generate(args):
    import torch
    from rfd3.inference.input_parsing import DesignInputSpecification
    from rfd3.model.inference_sampler import SampleDiffusionWithMotif

    root = args.run_directory.resolve()
    plan_path = root / "plan.json"
    plan = json.loads(plan_path.read_text())
    source = root / "input.pdb"
    checkpoint = args.checkpoint.resolve()
    if digest(source) != plan["input_sha256"]:
        raise ValueError("The staged input PDB changed after planning.")
    actual = importlib.metadata.version("rc-foundry")
    if actual != plan["foundry"]:
        raise ValueError(f"RFdiffusion3 requires rc-foundry {plan['foundry']} for this plan, found {actual}.")
    if not torch.cuda.is_available():
        raise ValueError("Generation requires a CUDA runtime.")
    checksum = digest(checkpoint)
    if checksum != plan["checkpoint_sha256"]:
        raise ValueError("The checkpoint differs from the recorded RFdiffusion3 checkpoint.")
    jobs = [job for job in plan["jobs"] if args.job is None or args.job == job["id"]]
    if not jobs:
        raise ValueError("The requested job ID is absent from the plan.")
    chains, reference = read_pdb(source.read_text())
    runtime = {
        "plan_sha256": digest(plan_path), "checkpoint_sha256": checksum,
        "gpu": torch.cuda.get_device_name(0),
        "cuda": torch.version.cuda, "python": sys.version,
        "versions": {pkg: importlib.metadata.version(pkg)
                     for pkg in ("rc-foundry", "atomworks", "torch", "numpy", "biotite", "omegaconf")},
        "source_sha256": {
            symbol.__name__: digest(Path(inspect.getfile(symbol)))
            for symbol in (DesignInputSpecification, SampleDiffusionWithMotif)
        },
    }
    failures = []
    for job in jobs:
        try:
            run_job(root, job, plan, checkpoint, chains, reference, runtime)
        except Exception as error:
            failures.append(job["id"])
            print(f"{job['id']}: {error}", file=sys.stderr, flush=True)
    if failures:
        raise ValueError(f"{len(failures)} job(s) failed or have incomplete records under {root / 'results'}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    plan = commands.add_parser("plan", help="Prepare a CPU-only plan")
    plan.add_argument("pdb", type=Path)
    plan.add_argument("--receptor", required=True)
    plan.add_argument("--ligand", required=True)
    plan.add_argument("--movable", nargs="+", help="Custom coordinate windows; defaults to ±2 receptor residues per site")
    plan.add_argument("--sequence-mask", nargs="+", type=int, required=True)
    plan.add_argument("--out", type=Path, required=True)
    execute = commands.add_parser("generate", help="Run a prepared plan on CUDA")
    execute.add_argument("run_directory", type=Path)
    execute.add_argument("--checkpoint", type=Path, required=True)
    execute.add_argument("--job", help="Run a single named job from the plan")
    args = parser.parse_args()
    if args.action == "plan":
        prepare_plan(args)
    else:
        generate(args)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, ImportError) as error:
        raise SystemExit(f"RFdiffusion3: {error}") from None
