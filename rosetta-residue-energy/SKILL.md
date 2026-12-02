---
name: rosetta-residue-energy
description: Score selected receptor residues against their ligand chain in a two-chain PDB using Rosetta ref2015, with selection by residue name or minimum-distance cutoff, and deliver a per-residue REU CSV and distribution histogram.
---

# Rosetta residue energy

1. Start by asking the researcher to upload the **full minimum-distance CSV for all receptor residues** and choose either named receptor residues (for example, `LYS42` and `GLU57A`) or an inclusive distance cutoff in ångströms. Reuse the CSV or selection already supplied for this run. Score the `selected_complex.pdb` produced by the same distance run. If it is unavailable, ask for that extract. Use the chain in the CSV as the receptor and the other chain in the extract as the ligand.
2. Confirm the chosen mode and report the resolved chain roles and selected residue count before scoring. Use the whole two-chain complex with ref2015 and no relaxation, then sum the reported cross-chain pair totals for each selected receptor residue. Keep all ligand residues eligible as partners. The chosen cutoff selects receptor residues only.
3. Run [score.py](scripts/score.py) in a fresh output directory using an installed Rosetta `residue_energy_breakdown` executable and its matching database. Read [method and outputs](references/method.md) for setup, command examples, residue notation, and score definitions.
4. Deliver `rosetta_residue_scores.csv` and `rosetta_energy_distribution.svg`. Report the score range in REU and the number of selected residues with no reported pair contributions. Retain the raw breakdown and run log alongside the results so that a later interaction review can inspect the contributing pairs and terms.
5. End every completed run with a reminder to review unusually high or low scores in the distribution. Point out conspicuous values by residue ID when the reported scores support doing so. Treat extremes as candidates for inspection and leave the decision to the researcher. Offer an optional follow-up with the `prolif-pymol-review` skill when installed. Use the raw Rosetta pair terms to explain what contributed to the REU score. Wait for the researcher to choose whether to proceed with the follow-up.
6. In the completion message, remind the researcher to review unusual scores and then choose mutation sites from the receptor residues with the highest REU scores in `rosetta_residue_scores.csv`.
