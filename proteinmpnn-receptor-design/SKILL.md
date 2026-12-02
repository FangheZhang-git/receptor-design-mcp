---
name: proteinmpnn-receptor-design
description: Generate 12 ProteinMPNN receptor sequence proposals per retained RFdiffusion backbone using the original reference identities and the approved receptor-only mutation mask, and export deduplicated pairs with provenance for BindPred.
---

# ProteinMPNN receptor sequence design

1. Use the reviewed `proteinmpnn_inputs.json` from RFdiffusion. Respect the researcher’s recorded screen choice and exclusions. Read the retained structures, original two-chain reference, chain roles, and original PDB mutation sites from it. State those sites and the number of backbones before starting. Use the sequence mask from the handoff.
2. Run the preparation command in [run.py](scripts/run.py). Use native RFdiffusion mmCIF coordinates when available and the original reference sequence for the baseline. Verify the resolved design and per-site omission masks. Only the selected receptor sites may mutate, and each must differ from its original reference identity. Keep the ligand and every other receptor identity fixed. Read [settings and output format](references/protocol.md).
3. Use the pinned vanilla full-backbone checkpoint. After a one-backbone forward check on the researcher's CUDA runtime, generate 12 proposals per retained backbone, four at each temperature of 0.1, 0.2, and 0.3. Verify the proposal count, mutations, fixed identities, and saved scores and probabilities.
4. Report proposals per backbone, total proposals, and unique receptor–ligand pairs. Preserve the mapping from every unique pair to all contributing proposals and backbones. Remind the researcher to run the [BindPred affinity ranking skill](../bindpred-affinity-ranking/SKILL.md) next using the deduplicated `bindpred_input.csv`.
