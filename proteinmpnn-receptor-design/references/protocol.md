# ProteinMPNN protocol

## Setup and inputs

Use the reviewed `proteinmpnn_inputs.json` from the RFdiffusion stage. It lists the retained complexes, original reference PDB, chain roles, and mutation sites. The runner checks input hashes and uses native mmCIF coordinates when the manifest provides them. Older manifests with only PDB files use those coordinates, with the source format recorded. Both chains must have the same positions as the reference and complete backbone N, Cα, C, and O atoms.

Use a local [ProteinMPNN checkout at revision 8907e6671bfbfc92303b5f79c4b5e6ce47cdef57](https://github.com/dauparas/ProteinMPNN/tree/8907e6671bfbfc92303b5f79c4b5e6ce47cdef57). The runner verifies both upstream Python files and the original `vanilla_model_weights/v_48_020.pt` by their recorded SHA-256 digests. Use Python 3.11 or later on Linux or macOS with Biopython, NumPy, and PyTorch. Sampling here uses a CUDA environment. The recorded run used Python 3.13.15, Biopython 1.85, NumPy 2.1.3, PyTorch 2.11.0+cu130, and a Tesla T4. The runner records the actual runtime. Different hardware or package versions can change sampled sequences.

```sh
python scripts/run.py prepare backbone-run/proteinmpnn_inputs.json \
  --repo /path/to/ProteinMPNN --out proteinmpnn-run
python scripts/run.py generate proteinmpnn-run --repo /path/to/ProteinMPNN
```

Preparation checks the actual ProteinMPNN feature tensors on CPU. Generation checks one backbone with a CUDA forward pass before sampling. Each job stores its command, execution log, FASTA, score array, probability array, and checked proposals. Completed jobs can be reused when the run signature and output hashes match. A new attempt preserves earlier failed records.

## Recorded sampling settings

| Setting | Value |
| --- | --- |
| Model | Vanilla full-backbone `v_48_020`, 48 neighbors, 0.2 Å training noise |
| Inference backbone noise | 0.0 Å |
| Sampling | Four proposals at each of 0.1, 0.2, and 0.3, for 12 per backbone |
| Batch size | 1 |
| Seeds | Start at 26100401. Assign by planned RFdiffusion noise level, then seed, reserving positions for excluded or unfinished backbones. |
| Sequence conditioning | Original reference identities on both chains. Exclude the original amino acid at each selected receptor site and omit X globally. |
| Additional conditioning | Default decoding, without PSSM, amino-acid bias, or tied positions |

The input coordinate windows from RFdiffusion may include neighboring residues. ProteinMPNN uses only the selected mutation sites in the handoff. Each proposal must replace all of those sites, preserve the ligand and every other receptor position, and match the saved FASTA and NPZ records. Training noise describes the checkpoint. The inference run uses the supplied backbone coordinates directly.

## BindPred handoff

- `all_verified_proposals.json` retains each proposal, its backbone ID, seed, temperature, sites replaced, and ProteinMPNN score.
- `unique_sequences_with_links.json` groups identical ligand–receptor sequence pairs and links each pair to every proposal that produced it. IDs follow lexicographic order by ligand sequence, then receptor sequence.
- `bindpred_input.csv` contains `candidate_id`, `receptor_sequence`, and `ligand_sequence` for the unique pairs.
- `summary.json` records the proposal counts before and after deduplication. The ProteinMPNN score describes the model’s sequence fit to the backbone. Binding predictions are a separate stage.
