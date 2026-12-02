#!/usr/bin/env python3
"""Prepare, sample, and verify constrained ProteinMPNN proposals."""
import argparse
from collections import Counter, defaultdict
import copy
import csv
from datetime import datetime, timezone
import fcntl
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys


ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"
BACKBONE = ("N", "CA", "C", "O")
TEMPERATURES = (0.1, 0.2, 0.3)
PER_TEMPERATURE = 4
PROPOSALS = len(TEMPERATURES) * PER_TEMPERATURE
FIRST_SEED = 26100401
MODEL = "v_48_020"
UPSTREAM_HASHES = {
    "protein_mpnn_run.py": "61f2c519a7f73fa12da9eb90da97b97ec2f8d5f31d42605639c7600cbd321cbe",
    "protein_mpnn_utils.py": "74c8f9b7553422a7a0bbd705874844ee103c8926c2c96f154a87e0b824071e1b",
    "vanilla_model_weights/v_48_020.pt": "c9cb4a671d79604111231f8dbfc7c590e06f1197453b7a6854ac6661a642f5bd",
}


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def save_json(path, data, indent=2):
    path.write_text(json.dumps(data, indent=indent, allow_nan=False) + "\n", encoding="utf-8")


def require_hash(path, expected):
    if digest(path) != expected:
        raise ValueError(f"SHA-256 mismatch: {path}")


def load_upstream(repo):
    for name, checksum in UPSTREAM_HASHES.items():
        require_hash(repo / name, checksum)
    sys.path.insert(0, str(repo))
    import protein_mpnn_utils as mpnn
    return mpnn


def read_structure(path, chain_roles, np):
    from Bio.PDB import MMCIFParser, PDBParser
    from Bio.SeqUtils import seq1

    name = path.name.lower()
    if name.endswith(".cif.gz"):
        with gzip.open(path, "rt") as handle:
            structure = MMCIFParser(QUIET=True).get_structure("input", handle)
    elif name.endswith((".cif", ".mmcif")):
        structure = MMCIFParser(QUIET=True).get_structure("input", path)
    else:
        structure = PDBParser(PERMISSIVE=False, QUIET=True).get_structure("input", path)
    models = list(structure)
    if len(models) != 1 or {c.id for c in models[0]} != set(chain_roles):
        raise ValueError(f"Expected one model with the two specified chains: {path}")
    residues = {}
    for chain in chain_roles:
        for residue in models[0][chain]:
            hetero, number, insertion = residue.id
            aa = seq1(residue.resname)
            if hetero != " " or insertion.strip() or residue.is_disordered() or aa not in ALPHABET[:-1]:
                raise ValueError(f"Unsupported or ambiguous residue {chain}{number}: {path}")
            if not all(a in residue and not residue[a].is_disordered() for a in BACKBONE):
                raise ValueError(f"Missing or ambiguous backbone atoms at {chain}{number}: {path}")
            coords = np.array([residue[a].coord for a in BACKBONE], dtype=float)
            if not np.isfinite(coords).all():
                raise ValueError(f"Nonfinite backbone coordinates at {chain}{number}: {path}")
            residues[chain, number] = (aa, coords)
    return residues


def build_inputs(job_id, reference, model, positions, receptor, ligand, targets):
    if reference.keys() != model.keys():
        raise ValueError(f"Residue mapping differs from reference: {job_id}")
    record = {"name": job_id, "num_of_chains": 2}
    mapping = []
    fixed, omit = {}, {}
    for chain in (ligand, receptor):
        numbers = positions[chain]
        seq, coords = [], {f"{atom}_chain_{chain}": [] for atom in BACKBONE}
        fixed[chain], omit[chain] = [], []
        for index, number in enumerate(numbers, 1):
            original = reference[chain, number][0]
            intermediate, coordinates = model[chain, number]
            mutable = chain == receptor and number in targets
            if mutable:
                omit[chain].append([[index], original])
            else:
                fixed[chain].append(index)
                if intermediate != original:
                    raise ValueError(f"Unexpected fixed identity at {job_id} {chain}{number}.")
            seq.append(original)
            for atom, xyz in zip(BACKBONE, coordinates):
                coords[f"{atom}_chain_{chain}"].append(xyz.tolist())
            mapping.append((job_id, chain, number, index, original, intermediate, mutable))
        record[f"seq_chain_{chain}"] = "".join(seq)
        record[f"coords_chain_{chain}"] = coords
    record["seq"] = record[f"seq_chain_{ligand}"] + record[f"seq_chain_{receptor}"]
    return record, mapping, fixed, omit


def features(mpnn, torch, record, chain_masks, fixed, omit, device):
    return mpnn.tied_featurize([copy.deepcopy(record)], torch.device(device),
                              copy.deepcopy(chain_masks), fixed, omit)


def verify_features(f, reference, model, positions, receptor, targets, np):
    order = f[6][0]
    if len(order) != 2 or set(order) != set(positions):
        raise ValueError("ProteinMPNN features changed the two chain roles.")
    sites = [(c, n) for c in order for n in positions[c]]
    expected_mutable = np.array([c == receptor and n in targets for c, n in sites])
    effective_mutable = (f[2] * f[4] * f[10])[0].numpy().astype(bool)
    if not np.array_equal(effective_mutable, expected_mutable) or int(f[2].sum()) != len(sites):
        raise ValueError("ProteinMPNN feature mask or backbone coverage differs from the plan.")
    expected_omit = np.zeros((len(sites), len(ALPHABET)))
    for i, key in enumerate(sites):
        original_index = ALPHABET.index(reference[key][0])
        if int(f[1][0, i]) != original_index:
            raise ValueError("ProteinMPNN feature identities differ from the reference.")
        if expected_mutable[i]:
            expected_omit[i, original_index] = 1
    if not np.array_equal(f[11][0].numpy(), expected_omit) or not np.allclose(
        f[0][0].numpy(), [model[key][1] for key in sites], rtol=0, atol=1e-5
    ):
        raise ValueError("ProteinMPNN feature omission mask or coordinates differ from the plan.")


def prepare(args):
    import numpy as np
    import torch

    mpnn = load_upstream(args.repo.resolve())
    handoff_path = args.handoff.resolve()
    handoff = read_json(handoff_path)
    base = handoff_path.parent
    receptor, ligand = handoff["receptor"], handoff["ligand"]
    targets = set(handoff["mutation_sites"])
    if receptor == ligand or not all(re.fullmatch(r"[A-Za-z0-9]", c) for c in (receptor, ligand)):
        raise ValueError("Supply two distinct one-character chain IDs.")
    reference_path = base / handoff["reference_pdb"]
    require_hash(reference_path, handoff["reference_pdb_sha256"])
    reference = read_structure(reference_path, (ligand, receptor), np)
    positions = {c: sorted(n for chain, n in reference if chain == c) for c in (ligand, receptor)}
    if not targets or not targets <= set(positions[receptor]):
        raise ValueError("The handoff must contain mutation sites on the original receptor.")

    inputs = {row["job_id"]: row for row in handoff["proteinmpnn_inputs"]}
    excluded = {row["job_id"] for row in handoff.get("researcher_exclusions", [])}
    order = handoff.get("planned_backbone_order") or sorted(
        inputs.keys() | excluded | handoff.get("unavailable_jobs", {}).keys()
    )
    if (
        not inputs or len(inputs) != len(handoff["proteinmpnn_inputs"])
        or not inputs.keys() <= set(order) or len(order) != len(set(order))
        or bool(inputs.keys() & excluded)
        or any(not re.fullmatch(r"[A-Za-z0-9_-]+", key) for key in inputs)
    ):
        raise ValueError("Invalid retained backbone IDs or seed order in the handoff.")

    root = args.out.resolve()
    job_dir = root / "inputs"
    job_dir.mkdir(parents=True)
    chain_masks, fixed_masks, omit_masks = {}, {}, {}
    jobs, mapping = [], []
    masks = [[receptor], [ligand]]
    for offset, job_id in enumerate(order):
        if job_id not in inputs:
            continue
        item = inputs[job_id]
        native = item.get("native_structure")
        path = base / (native or item["pdb"])
        require_hash(path, item["native_sha256"] if native else item["pdb_sha256"])
        model = read_structure(path, (ligand, receptor), np)
        record, rows, fixed, omit = build_inputs(job_id, reference, model, positions, receptor, ligand, targets)
        chain_masks[job_id], fixed_masks[job_id], omit_masks[job_id] = masks, fixed, omit
        record_path = job_dir / f"{job_id}.jsonl"
        save_json(record_path, record, indent=None)
        f = features(mpnn, torch, read_json(record_path), chain_masks, fixed_masks, omit_masks, "cpu")
        verify_features(f, reference, model, positions, receptor, targets, np)
        mapping.extend(rows)
        jobs.append({"id": job_id, "seed": FIRST_SEED + offset,
                     "source_format": "native_mmCIF" if native else "PDB"})
        print(f"Verified coordinates and masks: {job_id}", flush=True)
    for name, data in (("chain_id", chain_masks), ("fixed_positions", fixed_masks), ("omit_AA", omit_masks)):
        save_json(job_dir / f"{name}.jsonl", data, indent=None)
    with (root / "residue_mapping.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("job_id", "chain", "original_residue_number", "mpnn_chain_position",
                         "reference_identity", "rfdiffusion_identity", "mutable"))
        writer.writerows(mapping)
    save_json(root / "prepared.json", {
        "handoff_sha256": digest(handoff_path), "reference_sha256": digest(reference_path),
        "receptor": receptor, "ligand": ligand, "positions": positions, "mutation_sites": sorted(targets),
        "model": MODEL, "temperatures": TEMPERATURES, "per_temperature": PER_TEMPERATURE,
        "batch_size": 1, "backbone_noise_A": 0.0, "jobs": jobs,
        "input_hashes": {str(p.relative_to(root)): digest(p) for p in sorted(job_dir.iterdir())},
    })
    print(f"Prepared {len(jobs)} backbones for {PROPOSALS} proposals each.")


def forward_check(repo, mpnn, torch, f):
    checkpoint = torch.load(repo / "vanilla_model_weights" / f"{MODEL}.pt",
                            map_location="cpu", weights_only=True)
    if checkpoint["num_edges"] != 48:
        raise ValueError("Unexpected ProteinMPNN checkpoint edge count.")
    model = mpnn.ProteinMPNN(ca_only=False, num_letters=len(ALPHABET), node_features=128,
                           edge_features=128, hidden_dim=128, num_encoder_layers=3,
                           num_decoder_layers=3, augment_eps=0.0, k_neighbors=48).to("cuda").eval()
    model.load_state_dict(checkpoint["model_state_dict"], strict=True)
    torch.manual_seed(FIRST_SEED)
    with torch.no_grad():
        output = model(f[0], f[1], f[2], f[4] * f[10], f[12], f[5], torch.randn_like(f[4]))
    if output.shape != (*f[1].shape, len(ALPHABET)) or not torch.isfinite(output).all():
        raise ValueError("ProteinMPNN forward check returned invalid output.")
    torch.cuda.synchronize()


def sampling_command(repo, root, job, out):
    inputs = root / "inputs"
    return [
        sys.executable, "-u", str(repo / "protein_mpnn_run.py"),
        "--path_to_model_weights", str(repo / "vanilla_model_weights"), "--model_name", MODEL,
        "--jsonl_path", str(inputs / f"{job['id']}.jsonl"),
        "--chain_id_jsonl", str(inputs / "chain_id.jsonl"),
        "--fixed_positions_jsonl", str(inputs / "fixed_positions.jsonl"),
        "--omit_AA_jsonl", str(inputs / "omit_AA.jsonl"), "--omit_AAs", "X",
        "--sampling_temp", " ".join(map(str, TEMPERATURES)),
        "--num_seq_per_target", str(PER_TEMPERATURE), "--batch_size", "1", "--backbone_noise", "0.0",
        "--seed", str(job["seed"]), "--save_score", "1", "--save_probs", "1", "--out_folder", str(out),
    ]


def fasta_entries(path):
    entries = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            entries.append([line[1:], ""])
        elif line.strip():
            if not entries:
                raise ValueError(f"Missing FASTA header: {path}")
            entries[-1][1] += line.strip()
    return entries


def verify_outputs(out, job, record, plan, np):
    job_id, receptor, ligand = job["id"], plan["receptor"], plan["ligand"]
    fasta = out / "seqs" / f"{job_id}.fa"
    score_path = out / "scores" / f"{job_id}.npz"
    probability_path = out / "probs" / f"{job_id}.npz"
    entries = fasta_entries(fasta)
    baseline = {chain: record[f"seq_chain_{chain}"] for chain in (receptor, ligand)}
    if len(entries) != PROPOSALS + 1 or entries[0][1] != baseline[receptor]:
        raise ValueError(f"{job_id}: wrong FASTA baseline or proposal count.")
    with np.load(score_path, allow_pickle=False) as data:
        scores = data["score"]
    with np.load(probability_path, allow_pickle=False) as data:
        encoded = data["S"]
        order = data["chain_order"].tolist()[0]
        design_mask = data["mask"]
        probabilities = data["probs"]
    total = sum(map(len, baseline.values()))
    if (
        scores.shape != (PROPOSALS,) or not np.isfinite(scores).all()
        or encoded.shape != (PROPOSALS, total) or sorted(order) != sorted(baseline)
        or probabilities.shape != (PROPOSALS, total, len(ALPHABET))
        or not np.isfinite(probabilities).all() or not np.issubdtype(encoded.dtype, np.integer)
        or encoded.min() < 0 or encoded.max() >= len(ALPHABET)
    ):
        raise ValueError(f"{job_id}: invalid score, probability, or sequence arrays.")
    numbers = plan["positions"][receptor]
    mutable = {i for i, n in enumerate(numbers) if n in plan["mutation_sites"]}
    offsets = {}
    offset = 0
    for chain in order:
        offsets[chain] = offset
        offset += len(baseline[chain])
    mask = np.zeros(total)
    for i in mutable:
        mask[offsets[receptor] + i] = 1
    if not len(design_mask) or not np.all(design_mask == mask):
        raise ValueError(f"{job_id}: output design mask differs from the approved sites.")

    proposals = []
    for i, (header, fasta_sequence) in enumerate(entries[1:]):
        fields = dict(part.strip().split("=", 1) for part in header.split(",") if "=" in part)
        seq = {}
        for chain, start in offsets.items():
            seq[chain] = "".join(ALPHABET[x] for x in encoded[i, start:start + len(baseline[chain])])
        changes = {j for j, (a, b) in enumerate(zip(baseline[receptor], seq[receptor])) if a != b}
        if (seq[ligand] != baseline[ligand] or seq[receptor] != fasta_sequence
            or "X" in seq[receptor] or changes != mutable):
            raise ValueError(f"{job_id} proposal {i + 1}: output violates the sequence mask.")
        proposals.append({
            "proposal_id": f"{job_id}_sample{i + 1:02}", "backbone_job": job_id, "seed": job["seed"],
            "temperature": float(fields["T"]), "mpnn_score": float(scores[i]),
            "receptor_sequence": seq[receptor], "ligand_sequence": seq[ligand],
            "mutations": [f"{baseline[receptor][j]}{numbers[j]}{seq[receptor][j]}" for j in sorted(mutable)],
        })
    if Counter(p["temperature"] for p in proposals) != dict.fromkeys(TEMPERATURES, PER_TEMPERATURE):
        raise ValueError(f"{job_id}: wrong counts at the three sampling temperatures.")
    return proposals, (fasta, score_path, probability_path)


def run_job(repo, root, job, plan, signature, np):
    job_dir = root / "results" / job["id"]
    status_file = job_dir / "complete.json"
    record = read_json(root / "inputs" / f"{job['id']}.jsonl")
    if status_file.is_file():
        saved = read_json(status_file)
        if saved["run_signature"] != signature:
            raise ValueError(f"{job['id']}: completed outputs belong to a different run.")
        for path, checksum in saved["hashes"].items():
            require_hash(job_dir / path, checksum)
        return verify_outputs(job_dir / saved["out"], job, record, plan, np)[0]
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    attempt = job_dir / stamp
    attempt.mkdir(parents=True)
    out = attempt / "outputs"
    command = sampling_command(repo, root, job, out)
    save_json(attempt / "command.json", command)
    with (attempt / "execution.log").open("w", encoding="utf-8") as log:
        result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
    if result.returncode != 0:
        raise ValueError(f"{job['id']}: ProteinMPNN failed. See {attempt / 'execution.log'}.")
    proposals, checked_files = verify_outputs(out, job, record, plan, np)
    save_json(attempt / "verified_proposals.json", proposals)
    save_json(status_file, {
        "out": str(out.relative_to(job_dir)), "run_signature": signature,
        "hashes": {str(p.relative_to(job_dir)): digest(p) for p in checked_files},
    })
    print(f"{job['id']}: verified {len(proposals)} proposals.", flush=True)
    return proposals


def export_pairs(root, proposals, jobs):
    groups = defaultdict(list)
    for row in proposals:
        pair = row["ligand_sequence"], row["receptor_sequence"]
        groups[pair].append(row["proposal_id"])
    unique = [
        {"candidate_id": f"sequence_{i:04}", "receptor_sequence": r, "ligand_sequence": l,
         "proposal_ids": groups[l, r]}
        for i, (l, r) in enumerate(sorted(groups), 1)
    ]
    save_json(root / "all_verified_proposals.json", proposals)
    save_json(root / "unique_sequences_with_links.json", unique)
    with (root / "bindpred_input.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=("candidate_id", "receptor_sequence", "ligand_sequence"),
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(unique)
    counts = {"completed_backbones": len(jobs), "proposals_per_backbone": PROPOSALS,
              "verified_proposals": len(proposals), "unique_pairs": len(unique)}
    save_json(root / "summary.json", counts)
    print(json.dumps(counts))


def generate(args):
    import numpy as np
    import torch

    root, repo = args.run_directory.resolve(), args.repo.resolve()
    with (root / ".generation.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        plan_path = root / "prepared.json"
        plan = read_json(plan_path)
        if not torch.cuda.is_available():
            raise ValueError("Generation requires a CUDA runtime for this protocol.")
        mpnn = load_upstream(repo)
        for name, checksum in plan["input_hashes"].items():
            require_hash(root / name, checksum)
        runtime = {"python": sys.version, "torch": torch.__version__, "numpy": np.__version__,
                   "cuda": torch.version.cuda, "gpu": torch.cuda.get_device_name(0)}
        signature = hashlib.sha256(json.dumps(
            {"prepared_sha256": digest(plan_path), "runtime": runtime, "model": UPSTREAM_HASHES},
            sort_keys=True
        ).encode()).hexdigest()
        inputs = root / "inputs"
        jobs = plan["jobs"]
        first = read_json(inputs / f"{jobs[0]['id']}.jsonl")
        f = features(mpnn, torch, first, read_json(inputs / "chain_id.jsonl"),
                     read_json(inputs / "fixed_positions.jsonl"), read_json(inputs / "omit_AA.jsonl"), "cuda")
        forward_check(repo, mpnn, torch, f)
        save_json(root / "environment.json", {**runtime, "forward_pass_checked": True})
        proposals = []
        for job in jobs:
            proposals.extend(run_job(repo, root, job, plan, signature, np))
        export_pairs(root, proposals, jobs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    stage = commands.add_parser("prepare", help="Prepare and verify input masks on CPU")
    stage.add_argument("handoff", type=Path)
    stage.add_argument("--out", type=Path, required=True)
    sample = commands.add_parser("generate", help="Generate the prepared cohort on CUDA")
    sample.add_argument("run_directory", type=Path)
    for command in (stage, sample):
        command.add_argument("--repo", type=Path, required=True, help="Pinned ProteinMPNN checkout")
    args = parser.parse_args()
    if args.action == "prepare":
        prepare(args)
    else:
        generate(args)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, ImportError) as error:
        raise SystemExit(f"ProteinMPNN: {error}") from None
