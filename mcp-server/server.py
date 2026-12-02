"""Local MCP adapters for the public researcher toolkit."""

import argparse
from datetime import date
import fcntl
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from threading import Thread
from typing import Any, Literal
from uuid import uuid4

from mcp.server.fastmcp import FastMCP
from pydantic import BaseModel

SKILLS = Path(__file__).resolve().parent.parent
STAGES = {
    "distance": "receptor-ligand-distance",
    "rosetta": "rosetta-residue-energy",
    "rfdiffusion": "rfdiffusion3-backbones",
    "pymol": "pymol-structure-review",
    "proteinmpnn": "proteinmpnn-receptor-design",
    "bindpred": "bindpred-affinity-ranking",
    "alphafold": "alphafold-multimer",
    "prolif": "prolif-pymol-review",
}
mcp = FastMCP(
    "Research Pipeline",
    instructions=(
        "Follow the stage's workflow instructions before submitting work. "
        "Reuse recorded inputs. Confirm researcher choices before mutagenesis, optional geometry screening "
        "or exclusions, GPU runs, structure selection, and cohort interpretation. "
        "Follow each submitted job through job_status before using its outputs."
    ),
)
workspace: Path


class Complex(BaseModel):
    path: str
    receptor: str
    ligand: str
    candidate_id: str | None = None


class Exclusion(BaseModel):
    job_id: str
    reason: str


def local(value: str, kind: str = "file") -> Path:
    path = (workspace / value).resolve()
    if not path.is_relative_to(workspace) or path.is_relative_to(workspace / ".mcp-jobs"):
        raise ValueError("Supply a path within the configured research workspace.")
    if kind == "file" and not path.is_file():
        raise ValueError(f"Input file missing: {path}")
    if kind == "directory" and not path.is_dir():
        raise ValueError(f"Input directory missing: {path}")
    if kind == "new" and (path.exists() or (workspace / value).is_symlink()):
        raise ValueError(f"Choose an unused output path: {path}")
    return path


def setting(name: str, optional: bool = False) -> str:
    value = os.environ.get(name)
    if value is None and optional:
        return sys.executable
    if not value:
        raise ValueError(f"Configure {name} in the MCP server environment.")
    path = Path(value).expanduser()
    if not path.is_absolute() or not path.exists():
        raise ValueError(f"Configure {name} as an existing absolute path.")
    return str(path)


def command(stage: str, script: str, *args) -> list[str]:
    python = setting(f"PIPELINE_{stage.upper()}_PYTHON", optional=True)
    runner = SKILLS / STAGES[stage] / "scripts" / script
    return [python, "-u", str(runner), *(str(arg) for arg in args)]


def option(name, value):
    return [name, str(value)] if value is not None else []


def tokens(values):
    if any(not value or value.startswith("--") for value in values):
        raise ValueError("Supply data values without command-line flags.")
    return values


def approval(approved: bool):
    if not approved:
        raise ValueError("This stage requires the researcher's explicit choice to proceed.")


def save_json(path, value):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
    temp.replace(path)


def submit(commands, outputs=(), cwd=None, reminder=None, run_lock=None):
    # One durable worker keeps a long computation independent of the MCP call timeout.
    job_id = uuid4().hex
    location = workspace / ".mcp-jobs" / job_id
    if location.parent.is_symlink():
        raise ValueError("The MCP job directory must be local to the workspace.")
    location.mkdir(parents=True)
    save_json(location / "request.json", {
        "commands": commands, "cwd": str(cwd or workspace),
        "outputs": [str(path) for path in outputs],
        "run_lock": str(run_lock or outputs[0]) if run_lock or outputs else None,
        "reminder": reminder,
    })
    with (location / "log.txt").open("wb") as log:
        process = subprocess.Popen(
            [sys.executable, str(Path(__file__).resolve()), "--worker", str(location)],
            stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT, start_new_session=True,
        )
    # Retain a Popen reference until the worker is reaped while the server stays open.
    Thread(target=process.wait, daemon=True).start()
    save_json(location / "worker.json", {"pid": process.pid})
    return {"job_id": job_id, "status": "submitted", "log": str(location / "log.txt")}


def worker(location: Path):
    request = json.loads((location / "request.json").read_text(encoding="utf-8"))
    code = 0
    lock = None
    try:
        if request["run_lock"]:
            key = sha256(request["run_lock"].encode()).hexdigest()
            lock = (location.parent / f"{key}.lock").open("a")
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        for argv in request["commands"]:
            print(f"Running {Path(argv[2]).name}", flush=True)
            code = subprocess.run(argv, cwd=request["cwd"], stdin=subprocess.DEVNULL).returncode
            if code:
                break
    except BlockingIOError:
        print("Another MCP job is active for this output or run directory.", flush=True)
        code = 1
    except OSError as exc:
        print(str(exc), flush=True)
        code = 1
    finally:
        if lock is not None:
            lock.close()
    status = {"status": "completed" if code == 0 else "failed", "return_code": code,
              "existing_outputs": [path for path in request["outputs"] if Path(path).exists()]}
    if code == 0 and request["reminder"]:
        status["review"] = request["reminder"]
    save_json(location / "result.json", status)


def skill_catalog() -> str:
    """List the public skills and their guide identifiers."""
    return "\n".join(f"{key}: {slug}" for key, slug in STAGES.items())


def skill_resource(stage: str) -> str:
    """Read one public workflow guide."""
    return skill_guide(stage)


def skill_guide(stage: str) -> str:
    """Read a stage's instructions and protocol. Stages: distance, rosetta, rfdiffusion, pymol, proteinmpnn, bindpred, alphafold, prolif."""
    if stage not in STAGES:
        raise ValueError(f"Choose one of: {', '.join(STAGES)}.")
    folder = SKILLS / STAGES[stage]
    docs = [folder / "SKILL.md", *sorted((folder / "references").glob("*.md"))]
    return "\n\n".join(path.read_text(encoding="utf-8") for path in docs)


def research_workflow() -> str:
    """Guide the agent through the workflow with researcher review."""
    return (
        "Use skill_guide to read each relevant protocol. Start with the user's local complex and "
        "confirm the chain roles. Proceed stage by stage through distance, Rosetta, RFdiffusion, "
        "ProteinMPNN, BindPred, AlphaFold and ProLIF. Use PyMOL for structure review as requested. "
        "Wait for job_status to report completion before using outputs. Review unusual REU values "
        "and obtain the user's mutation-site choices. Obtain choices for optional geometry screening, "
        "structure exclusions, GPU launches, confidence-based structure selection and whether to "
        "interpret a completed BindPred cohort. Reuse decisions already made by the researcher. "
        "When interpretation is selected, read the generated evidence and write interpretation.md "
        "as specified by the ProLIF skill."
    )


@mcp.tool()
def job_status(job_id: str) -> dict[str, Any]:
    """Read a submitted job's current state, output paths, and recent log."""
    if not re.fullmatch(r"[a-f0-9]{32}", job_id):
        raise ValueError("Invalid MCP job ID.")
    location = workspace / ".mcp-jobs" / job_id
    if not location.is_dir():
        raise ValueError("Unknown MCP job ID.")
    result = location / "result.json"
    if result.is_file():
        status = json.loads(result.read_text(encoding="utf-8"))
    else:
        worker_info = json.loads((location / "worker.json").read_text(encoding="utf-8"))
        try:
            os.kill(worker_info["pid"], 0)
            status = {"status": "running"}
        except ProcessLookupError:
            status = {"status": "interrupted"}
        if result.is_file():
            status = json.loads(result.read_text(encoding="utf-8"))
    with (location / "log.txt").open("rb") as handle:
        handle.seek(max(0, os.fstat(handle.fileno()).st_size - 6000))
        tail = handle.read(6000).decode("utf-8", errors="replace")
    return {"job_id": job_id, **status, "log": str(location / "log.txt"), "log_tail": tail}


@mcp.tool()
def distance(pdb: str, operation: Literal["list_chains", "calculate"] = "list_chains",
             receptor: str | None = None, ligand: str | None = None, output: str | None = None,
             cutoff: float = 8.0, model: int | None = None) -> dict[str, Any]:
    """Inspect chain roles or calculate receptor–ligand distances and export the selected two-chain PDB."""
    args = [local(pdb), *option("--model", model)]
    if operation == "list_chains":
        return submit([command("distance", "distance.py", *args, "--list-chains")])
    if receptor is None or ligand is None or output is None:
        raise ValueError("Provide confirmed chains and a new output directory.")
    out = local(output, "new")
    tokens([receptor, ligand])
    return submit([command("distance", "distance.py", *args, "--receptor", receptor, "--ligand",
                           ligand, "--cutoff", cutoff, "--out", out)],
                  [out, out / "selected_complex.pdb", out / "receptor_minimum_distances.csv"])


@mcp.tool()
def rosetta(distances: str, pdb: str, residues: list[str] | None = None,
            cutoff: float | None = None, output: str | None = None, preview: bool = False) -> dict[str, Any]:
    """Preview or score reviewed receptor residues on a two-chain complex."""
    if bool(residues) == (cutoff is not None):
        raise ValueError("Choose exactly one residue list or distance cutoff.")
    selection = ["--residues", *tokens(residues)] if residues else ["--cutoff", cutoff]
    args = [local(distances), local(pdb), *selection]
    if preview:
        return submit([command("rosetta", "score.py", *args, "--preview")])
    if not output:
        raise ValueError("Provide a new output directory.")
    out = local(output, "new")
    return submit([command(
        "rosetta", "score.py", *args, "--out", out,
        "--rosetta", setting("PIPELINE_ROSETTA_EXECUTABLE"),
        "--database", setting("PIPELINE_ROSETTA_DATABASE"),
    )], [out], reminder="Review unusual REU values, then choose mutation sites from the highest-scoring residues.")


@mcp.tool()
def rfdiffusion(operation: Literal["plan", "generate", "screen", "handoff"], run_directory: str,
                pdb: str | None = None, receptor: str | None = None, ligand: str | None = None,
                mutation_sites: list[int] | None = None, movable: list[str] | None = None,
                job: str | None = None, output: str | None = None, screen_report: str | None = None,
                skip_screen: bool = False, exclusions: list[Exclusion] | None = None,
                researcher_approved: bool = False) -> dict[str, Any]:
    """Plan approved receptor sites, run generation, or record the researcher-reviewed cohort."""
    if operation == "plan":
        if not pdb or receptor is None or ligand is None or not mutation_sites:
            raise ValueError("Supply the PDB, confirmed chains, and researcher-selected mutation sites.")
        out = local(run_directory, "new")
        tokens([receptor, ligand])
        windows = ["--movable", *tokens(movable)] if movable else []
        return submit([command("rfdiffusion", "run.py", "plan", local(pdb), "--receptor",
                               receptor, "--ligand", ligand, "--sequence-mask", *mutation_sites,
                               *windows, "--out", out)], [out])
    approval(researcher_approved)
    root = local(run_directory, "directory")
    if operation == "generate":
        args = option("--job", tokens([job])[0] if job is not None else None)
        return submit([command("rfdiffusion", "run.py", "generate", root,
                               "--checkpoint", setting("PIPELINE_RFDIFFUSION_CHECKPOINT"), *args)], [root])
    if not output:
        raise ValueError("Supply a new JSON output file.")
    out = local(output, "new")
    args = []
    if operation == "handoff":
        if bool(screen_report) == skip_screen:
            raise ValueError("Supply the screen report or explicitly skip screening.")
        args = ["--screen-report", local(screen_report)] if screen_report else ["--skip-screen"]
        for exclusion in exclusions or ():
            args.extend(["--exclude", *tokens([exclusion.job_id, exclusion.reason])])
    return submit([command("rfdiffusion", "review.py", operation, root, "--out", out, *args)], [out])


def model_args(models, flag):
    if not models:
        raise ValueError("Supply at least one model with verified chain roles.")
    args = []
    for model in models:
        args.extend([flag, local(model.path), *tokens([model.receptor, model.ligand])])
    return args


@mcp.tool()
def pymol(models: list[Complex], output: str, movable: list[str] | None = None,
          unaligned: bool = False) -> dict[str, Any]:
    """Build a PyMOL structure-comparison session."""
    out = local(output, "new")
    windows = ["--movable", *tokens(movable)] if movable else []
    mode = ["--unaligned"] if unaligned else []
    return submit([command("pymol", "view_models.py", *model_args(models, "--model"),
                           *windows, *mode, "--out", out)], [out])


@mcp.tool()
def proteinmpnn(operation: Literal["prepare", "generate"], run_directory: str,
                handoff: str | None = None, researcher_approved: bool = False) -> dict[str, Any]:
    """Prepare masks from the reviewed handoff or run the approved CUDA stage."""
    repo = setting("PIPELINE_PROTEINMPNN_REPO")
    if operation == "prepare":
        if handoff is None:
            raise ValueError("Supply the researcher-reviewed RFdiffusion handoff.")
        out = local(run_directory, "new")
        return submit([command("proteinmpnn", "run.py", "prepare", local(handoff),
                               "--repo", repo, "--out", out)], [out])
    approval(researcher_approved)
    root = local(run_directory, "directory")
    return submit([command("proteinmpnn", "run.py", "generate", root, "--repo", repo)],
                  [root / "bindpred_input.csv", root / "unique_sequences_with_links.json",
                   root / "residue_mapping.csv"], run_lock=root)


@mcp.tool()
def bindpred(sequences: str, output: str, cache: str, controls: str | None = None,
             residue_mapping: str | None = None, mutation_sites: list[int] | None = None,
             researcher_approved: bool = False) -> dict[str, Any]:
    """Rank approved sequence pairs and write the skill's affinity reports."""
    approval(researcher_approved)
    out = local(output, "new")
    args = option("--controls", local(controls) if controls else None)
    args += option("--residue-mapping", local(residue_mapping) if residue_mapping else None)
    for site in mutation_sites or ():
        args.extend(["--mutation-site", site])
    return submit([command("bindpred", "run.py", local(sequences), out, "--cache-dir",
                           local(cache, "path"), *args)], [out / "ranked_affinity_overview.png",
                           out / "predictions_ranked.csv", out / "ranked_receptor_sequences.pdf",
                           out / "mutation_site_distributions", out / "COMPLETED.json"])


@mcp.tool()
def alphafold(operation: Literal["prepare", "predict", "summarize"], run_directory: str,
              selected_pairs: str | None = None, max_template_date: str | None = None,
              predictions_per_model: int = 5, researcher_approved: bool = False) -> dict[str, Any]:
    """Prepare selected pairs, run installed AlphaFold-Multimer, or summarize trusted local results."""
    if operation == "prepare":
        if not selected_pairs:
            raise ValueError("Supply the researcher-selected sequence pairs and controls.")
        out = local(run_directory, "new")
        return submit([command("alphafold", "run.py", "prepare", local(selected_pairs), out)], [out])
    root = local(run_directory, "directory")
    if predictions_per_model < 1:
        raise ValueError("Predictions per model must be positive.")
    summarize = command("alphafold", "run.py", "summarize", root,
                        "--predictions-per-model", predictions_per_model)
    reminder = "Review ipTM, pTM, interface pLDDT and both cross-chain PAE blocks before selecting models."
    if operation == "summarize":
        approval(researcher_approved)
        return submit([summarize], [root / "confidence.csv", root / "incomplete_targets.csv"],
                      reminder=reminder, run_lock=root)
    approval(researcher_approved)
    template_date = date.fromisoformat(max_template_date or "").isoformat()
    if (root / "models").exists():
        raise ValueError("Use a prepared run directory with an unused models path.")
    repo = Path(setting("PIPELINE_ALPHAFOLD_REPO"))
    launcher = repo / "docker" / "run_docker.py"
    if not launcher.is_file():
        raise ValueError("The configured AlphaFold checkout lacks docker/run_docker.py.")
    data = setting("PIPELINE_ALPHAFOLD_DATA")
    fastas = sorted((root / "fastas").glob("*.fasta"))
    if not fastas:
        raise ValueError("Prepare the AlphaFold FASTAs first.")
    python = setting("PIPELINE_ALPHAFOLD_PYTHON", optional=True)
    commands = [
        [python, "-u", str(launcher), f"--fasta_paths={fasta}", f"--output_dir={root / 'models'}",
         f"--data_dir={data}", f"--max_template_date={template_date}", "--model_preset=multimer",
         "--db_preset=full_dbs", f"--num_multimer_predictions_per_model={predictions_per_model}",
         "--models_to_relax=best"]
        for fasta in fastas
    ]
    return submit([*commands, summarize], [root / "models", root / "confidence.csv",
                                          root / "incomplete_targets.csv"], cwd=repo,
                  reminder=reminder, run_lock=root)


@mcp.tool()
def prolif(operation: Literal["session", "interpret"], output: str,
           models: list[Complex] | None = None, sites: list[str] | None = None,
           ranking: str | None = None, contacts: list[str] | None = None,
           researcher_approved: bool = False) -> dict[str, Any]:
    """Build a contact session or create plots and evidence for an approved BindPred interpretation."""
    out = local(output, "new")
    if operation == "session":
        models = models or []
        args = model_args(models, "--complex")
        ids = [model.candidate_id for model in models]
        if any(ids) and not all(ids):
            raise ValueError("Supply all candidate IDs or leave all blank.")
        for value in ids:
            args += option("--candidate-id", tokens([value])[0] if value is not None else None)
        for value in tokens(sites or ()):
            args.extend(["--site", value])
        python = os.environ.get("PIPELINE_PYMOL_PYTHON")
        if python:
            args.extend(["--pymol-python", setting("PIPELINE_PYMOL_PYTHON")])
        return submit([command("prolif", "run.py", *args, "--out", out)],
                      [out, out.with_suffix(".contacts.json")],
                      reminder="Choose cohort interpretation only after BindPred has completed.")
    approval(researcher_approved)
    if not ranking or not contacts:
        raise ValueError("Supply the full completed BindPred CSV and ProLIF contact summaries.")
    args = []
    for path in contacts:
        args.extend(["--contacts", local(path)])
    return submit([command("prolif", "interpret.py", local(ranking), *args, "--out", out)],
                  [out], reminder="Read both diagrams and the generated evidence, then write interpretation.md.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--workspace", type=Path, help="Existing research directory containing inputs and outputs")
    mode.add_argument("--worker", type=Path, help=argparse.SUPPRESS)
    parser.add_argument("--tools-only", action="store_true",
                        help="Expose stage tools and job status without serving skill guides or prompts")
    parsed = parser.parse_args()
    if parsed.worker:
        worker(parsed.worker)
    else:
        workspace = parsed.workspace.resolve()
        if not workspace.is_dir():
            parser.error("--workspace must be an existing directory")
        if not parsed.tools_only:
            mcp.resource("pipeline://skills")(skill_catalog)
            mcp.resource("pipeline://skills/{stage}")(skill_resource)
            mcp.tool()(skill_guide)
            mcp.prompt()(research_workflow)
        mcp.run(transport="stdio")
