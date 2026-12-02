# Method and outputs

Run the commands from the skill folder using Python 3.10 or later. Install NumPy in the researcher's environment if needed. Chain inventory uses the Python standard library alone.

```sh
python -m pip install numpy
python scripts/distance.py complex.pdb --list-chains
python scripts/distance.py complex.pdb --receptor R --ligand L --out distance-results
```

Supply `--model 2` for model serial 2 in an ensemble. If a file has a blank chain identifier, use the token `<blank>` (quoted at the shell). Use `--cutoff 6` to change the inclusive cutoff to 6 Å. If the researcher supplies a receptor-only PDB, request a complex PDB with both partners positioned in the same model.

## Coordinate rules

The analysis uses the ATOM records from a single model, excluding hydrogen and deuterium. HETATM records, including modified residues encoded that way, are excluded. If the element field is absent, the first letter in the atom name is used for hydrogen and deuterium detection. Alternate heavy-atom locations are resolved per residue by the highest mean occupancy of its labeled heavy atoms, with alphabetical tie-breaking. Shared blank-location atoms are retained. Chain IDs, residue numbers, insertion codes, and coordinate fields come from the input. Legacy PDB record layout follows the [wwPDB coordinate specification](https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html).

Minimum distances are calculated using the coordinates at the precision stored in the PDB. Threshold decisions use squared distances before converting to decimal distances for reporting. Zero-distance minima are reported so the researcher can inspect coincident coordinates.

## Files

- `selected_complex.pdb` contains only the two selected chains and retained atoms. Selected alternate-location indicators are cleared. Every downstream stage uses this extract or a structure derived from it. The original PDB is preserved for headers, connectivity records, and other annotations.
- `receptor_minimum_distances.csv` has one row per observed receptor residue with retained heavy atoms, in PDB order. Chain, residue number, and insertion code identify each row.
- `receptor_residues_within_cutoff.csv` has the same columns and only rows at or below the cutoff. A header-only file represents an empty selection.
- `minimum_distance_distribution.svg` shows counts for all receptor residues in 1 Å bins starting at 0 Å.
- `distance_manifest.json` is written last. It records the input SHA-256, model serial, chain roles, settings, counts, range, and relative output filenames. The Rosetta scoring stage uses the selected complex and full distance CSV to apply the researcher's requested selection.
