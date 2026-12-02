# RFdiffusion3 protocol

## Inputs and commands

Use one single-model, ATOM-only PDB of an existing receptor and ligand from the distance stage. The recorded contig convention uses one nonblank alphanumeric chain ID per partner, contiguous original residue numbers within each chain, and no insertion codes. Use original PDB numbering when specifying the mask. Supply complete N, Cα, C, and O atoms for every residue. The runner validates those conditions before preparing a plan.

```sh
python scripts/run.py plan selected_complex.pdb --receptor R --ligand L \
  --sequence-mask 42 44 93 --out backbone-run
python scripts/run.py generate backbone-run --checkpoint /path/to/rfd3_latest.ckpt
```

By default, the movable window includes each mutation site and the two receptor residues on either side. Overlapping windows are merged and clipped to chain termini. Supply `--movable 40-46 91-95` to specify custom windows. All mutation sites must lie inside the chosen windows. Plan creation uses only Python 3.11 or later and creates no structures.

The suggested GPU is one NVIDIA B200 per worker. Generation uses one compatible CUDA device with `rc-foundry==0.2.0` and the matching checkpoint named above. The reference environments used Python 3.12, AtomWorks 2.2.1, Biotite 1.4.0, PyTorch 2.14.0, NumPy 2.5.3, and OmegaConf 2.3.1. The runner checks the Foundry release and checkpoint checksum and records actual versions and GPU. Use the [RFdiffusion3 installation and input documentation](https://github.com/RosettaCommons/foundry/tree/39671441e609aa178ac4ee64a161cd94bc4a8330/models/rfd3) for setup.

## Recorded settings

- The ligand comes first in the contig. The ligand and receptor outside the chosen coordinate windows have all provided atoms conditioned as fixed. Sequence is masked at explicitly selected receptor sites only. `redesign_motif_sidechains=false`. Backbone generation uses `read_sequence_from_sequence_head=false`; sequence identities at masked sites in generated structures are provisional.
- The grid uses `partial_t=2, 6, 10, 14` Å of input perturbation. These levels sample a range of starting noise on the same reference. Each level uses 15 seed labels, 26092701–26092715, for 60 backbones total. Different builds or hardware can change numerical outputs.
- Each job generates one structure with `n_batches=1`, `diffusion_batch_size=1`, low-memory mode, and input prevalidation. The base sampler uses 200 steps, `step_scale=1.5`, `noise_scale=1.003`, `p=7`, `gamma_0=0.6`, and `gamma_min=1.0`. The remaining resolved settings are recorded per job. Classifier-free guidance, realignment, and trajectory output are disabled. The actual truncated noise schedule varies with the chosen `partial_t`.
- The runner verifies the installed input parser's masks and checks that the requested partial-noise value reaches the sampler. See the [version-specific input documentation](https://github.com/RosettaCommons/foundry/blob/39671441e609aa178ac4ee64a161cd94bc4a8330/models/rfd3/docs/input.md) for semantics.

## Structures and review

A completed job retains the native compressed mmCIF structure, a companion PDB for downstream use, and the resolved configuration, input hashes, environment, status, and sampler evidence. Export checks preserve chain IDs, residue positions, the fixed identities, and N/Cα/C/O coverage. The run reports fixed-receptor backbone RMSD and maximum displacement after a rigid fit, plus each chain's peptide C–N distance range. The report sets no fixed-atom drift rejection threshold. Review geometry and biological suitability before advancing a backbone.

Generation skips completed jobs whose native and exported structure hashes still match. Existing failed or partial attempts remain available for investigation and their directories are left intact. Use `--job JOB_ID` to run one planned job when an initial execution check is needed.

## Optional coarse geometry screen

Ask the researcher whether to run this screen after generation. It reads the native mmCIF coordinates and compares them with the input PDB to detect severe defects. The screen uses NumPy and Biopython. It records per-structure results and counts by partial-noise level. A pass means the structure passed these checks. Full stereochemistry and biological suitability require separate review.

| Check | Rule |
| --- | --- |
| Structure identity and coverage | Same chain and residue positions as the reference, finite atom coordinates, and all N, Cα, C, and O atoms present |
| Backbone bonds within each residue | N–Cα, Cα–C, and C–O distances within 0.9–1.9 Å |
| Peptide bonds between consecutive residues | C–N distance within 1.0–1.8 Å |
| Backbone overlap | Flag distances below 1.5 Å, excluding atoms in the same residue or consecutive residues on the same chain |
| Reference disulfides | Identify CYS SG pairs 1.7–2.5 Å apart in the input. Require both atoms and the same allowed distance range in the output. |

New gross bond distortions and overlaps are severe flags. Inherited reference geometry flags, parser or mapping issues, reported side-chain clashes, and changes outside the intended sequence sites are review flags. There is no automatic rejection threshold for fixed-atom drift or Cα spacing. Present the counts and the flagged job IDs and reasons before the researcher decides which structures to exclude.

```sh
python scripts/review.py screen backbone-run --out backbone-run/geometry_screen.json
python scripts/review.py handoff backbone-run \
  --screen-report backbone-run/geometry_screen.json \
  --exclude t02_seed26092701 "Researcher-confirmed exclusion reason" \
  --out backbone-run/proteinmpnn_inputs.json
```

Use `--skip-screen` in place of `--screen-report` when the researcher declines the screen. Repeat `--exclude JOB_ID "reason"` for each confirmed exclusion or omit the option when the researcher retains all completed structures. The handoff manifest records the retained native structures and PDBs, original mutation sites, planned backbone order, and every exclusion. Downstream ProteinMPNN uses the native coordinates and original mutation sites. The paths in the manifest are relative to its location. Failed and unstarted jobs are listed separately.
