# Receptor Design MCP

A local Model Context Protocol (MCP) server for a staged receptor–ligand research workflow. Connect once from Codex or Claude Code to use the eight bundled stage tools. The server also supplies the corresponding skill guides, so the agent can read the method, reuse stage outputs, and pause for researcher decisions.

## Quickstart

Clone or download this repository. From its root on macOS or Linux, create a Python 3.12+ environment and copy the synthetic test input into a local work directory.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r mcp-server/requirements.txt
mkdir -p workspace
cp -n examples/two_chain.pdb workspace/
```

Register the local server in one client.

**Codex**

```sh
codex mcp add research-pipeline -- "$PWD/.venv/bin/python" "$PWD/mcp-server/server.py" --workspace "$PWD/workspace"
codex mcp list
```

**Claude Code**

```sh
claude mcp add --transport stdio research-pipeline -- "$PWD/.venv/bin/python" "$PWD/mcp-server/server.py" --workspace "$PWD/workspace"
claude mcp get research-pipeline
```

Start a new client session in the checkout. Try this prompt:

> Use the research-pipeline MCP. Read the distance skill guide, inspect the chains in `two_chain.pdb`, and calculate the distance with chain A as receptor and chain B as ligand. Write the results to `demo-distance` and report the CSV path and value once the job finishes.

The synthetic test contains one Cα atom per chain, positioned 5 Å apart. Use it to verify the local server, job status, and CSV output. Scientific stages requiring complete models need real input structures.

## Run a research workflow

| Stage | Tool and guide |
|---|---|
| Distance analysis | `distance` · [Guide](receptor-ligand-distance/SKILL.md) |
| Rosetta residue scoring | `rosetta` · [Guide](rosetta-residue-energy/SKILL.md) |
| RFdiffusion3 backbone preparation and generation | `rfdiffusion` · [Guide](rfdiffusion3-backbones/SKILL.md) |
| PyMOL structure review | `pymol` · [Guide](pymol-structure-review/SKILL.md) |
| ProteinMPNN sequence proposals | `proteinmpnn` · [Guide](proteinmpnn-receptor-design/SKILL.md) |
| BindPred affinity ranking | `bindpred` · [Guide](bindpred-affinity-ranking/SKILL.md) |
| AlphaFold-Multimer complex prediction | `alphafold` · [Guide](alphafold-multimer/SKILL.md) |
| ProLIF contact review | `prolif` · [Guide](prolif-pymol-review/SKILL.md) |

Use `skill_guide` for setup and stage instructions and `job_status` for job logs, status, and result paths. Jobs and results are stored under the configured workspace. The researcher reviews Rosetta scores and chooses mutation sites, reviews structures and confidence, and decides whether to request BindPred cohort interpretation.

The base installation supports distance calculation, Rosetta selection preview, and AlphaFold FASTA preparation. See the [scientific environment settings](mcp-server/README.md#scientific-environments) to connect installed tools, model weights, and databases. GPU stages require a compatible NVIDIA CUDA environment. The AlphaFold prediction adapter uses the upstream Docker launcher. On a machine without CUDA, run the GPU stages in a compatible environment and carry forward their verified outputs.

Tool discovery, selected CPU operations, and command routing have been checked. The full GPU workflow through this server remains unverified. Rosetta and BindPred scores and predicted contact patterns support computational prioritization.

## License

The original MCP adapters, skill code, and guides are available under the [MIT License](LICENSE). Obtain external software, checkpoints, and databases from their own providers under their terms. The BindPred reference fixture uses the published 1A22 example from the [BindPred distribution](https://huggingface.co/hbp5181/BindPred).

[Codex MCP documentation](https://developers.openai.com/codex/mcp) · [Claude Code MCP documentation](https://code.claude.com/docs/en/mcp)
