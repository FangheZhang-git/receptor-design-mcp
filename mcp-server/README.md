# Research Pipeline MCP server

This local stdio server exposes the eight public research skills, their guides, and a workflow prompt. It reuses the existing stage scripts and their input formats. Keep this directory next to the eight skill directories when moving the toolkit.

## Install and connect

From this directory, use Python 3.12 or newer to set up the server environment.

```sh
python -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

In your MCP client's local server configuration, set:

| Field | Value |
|---|---|
| Transport | stdio |
| Command | Absolute path to `.venv/bin/python` |
| Arguments | Absolute path to `server.py`, followed by `--workspace` and the absolute path to an existing research work directory |

In Codex you can register this command from the server directory. Set `research_dir` to your research work directory first.

```sh
codex mcp add research-pipeline -- "$PWD/.venv/bin/python" "$PWD/server.py" --workspace "$research_dir"
```

Use a dedicated research work directory that contains only the inputs and outputs you intend to make available to the MCP client. Tools accept paths relative to that directory or absolute paths inside it. Use trusted local scientific runtimes, model files and manifests. AlphaFold's result pickles must come from trusted runs. The workspace path check applies to direct tool arguments. The scientific tools also read references inside their own manifests and operate with the permissions of the local user.

Use `--tools-only` to expose the stage tools and job status while keeping the skill guides and workflow prompt private. The server still uses local stdio and a single trusted workspace in this mode.

The server records background jobs in `.mcp-jobs/` inside the work directory. Save the returned job ID and call `job_status` to obtain the final state, existing output paths and recent log. Jobs can outlive the client session. A failed job can leave useful diagnostic or partial outputs. Review the log before starting another attempt.

## Scientific environments

The server environment is enough for the distance calculation, Rosetta selection preview and basic sequence preparation. Configure other dependencies in the host's MCP server environment. Settings are absolute paths chosen by the operator. The Python overrides let the server reuse existing stage environments.

| Stage | Environment settings |
|---|---|
| Distance | Optional `PIPELINE_DISTANCE_PYTHON` with NumPy |
| Rosetta | `PIPELINE_ROSETTA_EXECUTABLE` and `PIPELINE_ROSETTA_DATABASE` for scoring. Optional `PIPELINE_ROSETTA_PYTHON` |
| RFdiffusion3 | `PIPELINE_RFDIFFUSION_PYTHON` with the skill dependencies. `PIPELINE_RFDIFFUSION_CHECKPOINT` for generation |
| PyMOL | `PIPELINE_PYMOL_PYTHON` with NumPy and PyMOL |
| ProteinMPNN | `PIPELINE_PROTEINMPNN_PYTHON` and `PIPELINE_PROTEINMPNN_REPO` with the pinned upstream checkout |
| BindPred | `PIPELINE_BINDPRED_PYTHON` with the skill dependencies and CUDA |
| AlphaFold-Multimer | `PIPELINE_ALPHAFOLD_REPO` and `PIPELINE_ALPHAFOLD_DATA` for prediction. `PIPELINE_ALPHAFOLD_PYTHON` for the Docker launcher and confidence summary environment |
| ProLIF | `PIPELINE_PROLIF_PYTHON` with the skill dependencies. Also configure `PIPELINE_PYMOL_PYTHON` if session rendering uses a separate environment |

Use `skill_guide` to read the scientific setup and the stage contract. GPU and Docker tools run where the server is hosted. On a CPU-only workstation, use the supported stage environments on the GPU host for inference. Move verified handoff outputs between hosts as needed.

## Tools and review

| Tool | Operations |
|---|---|
| `distance` | List chains or write the selected complex and receptor–ligand distances |
| `rosetta` | Preview the residue selection or run scoring |
| `rfdiffusion` | Plan, generate, optionally screen or export the reviewed handoff |
| `pymol` | Build a structure-review session |
| `proteinmpnn` | Prepare masks or generate sequence proposals |
| `bindpred` | Score sequence pairs and generate the affinity reports |
| `alphafold` | Prepare selected FASTAs, predict with AlphaFold-Multimer or summarize confidence |
| `prolif` | Build a contact session, or generate cohort figures and evidence for agent interpretation |
| `job_status` | Read job status, output paths and logs |
| `skill_guide` | Read the workflow instructions and method references |

The `research_workflow` prompt tells the client to reuse stage outputs and researcher decisions. The researcher chooses mutation sites after reviewing Rosetta scores, decides on optional geometry screening and exclusions, approves GPU runs, and selects structures after reviewing confidence. After ProLIF session generation, the client offers cohort interpretation only when the full BindPred ranking is available. If selected, the client uses the generated evidence to write the interpretation.

[MCP Python SDK v1 documentation](https://py.sdk.modelcontextprotocol.io/v1/)
