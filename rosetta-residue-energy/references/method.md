# Method and outputs

## Inputs

Use Python 3.10 or later and a local Rosetta installation with `residue_energy_breakdown` and its matching database. Consult the [Rosetta application documentation](https://docs.rosettacommons.org/docs/latest/application_documentation/analysis/residue-energy-breakdown) for executable availability and the score table format.

Supply the full receptor distance CSV and its companion `selected_complex.pdb` from the same distance run. That extract contains exactly the selected receptor and ligand chains and is the starting structure for downstream work. The CSV needs the columns `chain`, `residue_number`, `insertion_code`, `residue_name`, and `minimum_heavy_atom_distance_A`. Its receptor identifiers and names must match the complete receptor chain in the extract. A blank chain is written as an empty CSV cell. For Rosetta input only, the script assigns a temporary unused ID to a blank chain and restores the original ID in the output CSV.

Use exactly one selection mode. A name with a number selects an individual residue using PDB numbering, such as `LYS42`, `GLU57A` (insertion code A) or `GLY-1`. A three-letter name without a number selects every occurrence of that name on the receptor. Use `--cutoff` for all receptor residues with minimum distance at or below the supplied value, using the distances as written in the CSV.

```sh
python scripts/score.py receptor_minimum_distances.csv selected_complex.pdb \
  --rosetta /path/to/residue_energy_breakdown --database /path/to/database \
  --residues LYS42 GLU57A --out rosetta-results
```

For cutoff selection, replace `--residues LYS42 GLU57A` with `--cutoff 8`, using the researcher's chosen number. Add `--preview` to check the CSV, complex, and resulting selection without running Rosetta or writing output. The preview only needs the input files and selection flags.

## Scoring and reporting

The executable scores the entire complex with ref2015, seed 42, missing-side-chain packing enabled during loading, and hydrogen optimization disabled. The script applies no relaxation or additional repacking. The Rosetta application decomposes backbone hydrogen-bond terms into pair energies, combines short- and long-range contributions, and applies score weights once. It reports a pair if the absolute value of any weighted term or the weighted total reaches 0.001 REU before rounding.

Sum the printed three-decimal pair totals in decimal arithmetic for each selected receptor residue against all ligand residues. The score field records 0.000 and a pair count of zero for an empty sum. Pairs with reported terms can also sum to zero, so retain the pair count. These values represent modeled cross-interface two-body contributions in Rosetta energy units. Binding affinity and mutation effects require separate evidence.

## Files

- `rosetta_residue_scores.csv` retains the original receptor identifiers, minimum distance, number of reported cross-chain pairs, and summed pair score in REU for each selected residue.
- `rosetta_energy_distribution.svg` counts all selected residues in left-inclusive, right-exclusive 1 REU bins, including zero scores.
- `rosetta_breakdown.sc` and `rosetta.log` preserve the raw terms, pose residue mapping, Rosetta version, and execution settings. Raw scores involving a blank input chain use the temporary chain ID recorded in the log.
