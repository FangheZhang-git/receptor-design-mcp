---
name: alphafold-multimer
description: Predict two-chain protein complexes from receptor and ligand sequences with self-hosted AlphaFold2-Multimer. Use after BindPred or with standalone sequence pairs, and report model confidence before handing off structures.
---

# AlphaFold-Multimer complex prediction

1. Use a CSV with `candidate_id`, `receptor_sequence`, and `ligand_sequence`. For BindPred results, use the full ranked CSV and select the researcher-requested candidates and any matched controls, keeping full sequences and IDs. Confirm the scope if no selection was supplied. State the selected count, chain order (ligand A, receptor B), and run settings.
2. Use the self-hosted AlphaFold2-Multimer runner. Follow [the run protocol](references/protocol.md) to prepare one two-record FASTA per pair, predict each complex, and retain the ranked PDBs and native confidence outputs.
3. Summarize confidence with [the helper](scripts/run.py). Return the ranked PDBs and `confidence.csv`. Identify missing or incomplete targets before handing off models.
4. End every results report with this reminder: **Review each selected model’s interface ipTM, global pTM, per-residue pLDDT, and both off-diagonal PAE blocks before interpreting contacts or choosing a structure for ProLIF or PyMOL.** Compare plausible alternative poses where confidence is weak or inconsistent. Keep flagged models available for researcher review.
