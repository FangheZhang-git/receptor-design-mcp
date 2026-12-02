# Method, styles, and controls

## Input and execution

Use one single-model protein complex PDB per input, with two explicitly identified chains in the same coordinate frame. Use a prepared structural descendant of the distance stage's two-chain extract when available. For predicted complexes, provide the selected model's two-chain PDB and verified chain roles. Use `<blank>` (quoted) for a blank chain ID. Resolve alternate locations before running.

Use Python 3.12 or 3.13 with the packages below. Supply a Python interpreter that can import `pymol2` and NumPy. The PyMOL interpreter may be the same environment or the Python supplied with a PyMOL installation.

```sh
python -m pip install prolif==2.2.3 MDAnalysis==2.11.0 rdkit==2026.9.1 openmm==8.6.1
python scripts/run.py --complex control.pdb R L --complex design.pdb B A \
  --pymol-python /path/to/pymol-python --out contacts.pse
```

Repeat `--complex PDB RECEPTOR LIGAND` once per input. The session groups follow input order. To review particular receptor positions, add repeatable `--site` values such as `--site 42 --site 57A` using PDB residue numbers and insertion codes. Omit the option for all receptor residues. A site filter applies to each complex, so provide complexes with corresponding numbering when comparing the same sites.

The runner saves a companion `contacts.contacts.json` beside `contacts.pse`, with the detected residue-pair counts, chain sequences, input hash, and PyMOL group for each complex. For a BindPred cohort, pass one repeatable `--candidate-id` per complex in input order, matching the IDs in BindPred's full ranked CSV. Omit `--site` for whole-interface counts.

## Preparation, detection, and alignment

The workflow retains both complete protein chains and their heavy-atom coordinates. For a missing terminal OXT, it reflects the carbonyl oxygen direction about the terminal C–Cα axis and places OXT 1.25 Å from C. OpenMM adds explicit hydrogens at pH 7.4 using `amber14/protein.ff14SB.xml`, uncapped termini, CPU, and seed 42. Existing H/D coordinates are replaced. Heavy-atom movement is checked and no MD trajectory is used. Structure inputs should have intact protein heavy atoms apart from the supported OXT completion.

OpenMM bond connectivity is passed explicitly to MDAnalysis. ProLIF uses the nine detectors below with the ProLIF 2.2.3 default chemical and geometric criteria, explicit hydrogens, and all cross-chain residue pairs eligible. Directional names refer to the receptor, which is passed as ProLIF's first argument. The PSE displays the shortest reported atom combination per residue pair and category so densely overlapping marks remain legible. Hydrogen-bond graphics end at the hydrogen and acceptor. Ring interactions use ring centroids. Line width, color, and style encode the category.

Alignment fits each receptor's matched Cα atoms to the first input using PyMOL sequence alignment without outlier rejection. Both chains and their contact graphics move together, so alignment preserves within-complex geometry. PyMOL reports the fitted atom count and RMSD in ångströms in the build output. This overlay is intended for comparable receptors.

## Fixed interaction legend

| ProLIF category | Meaning | Line pattern |
| --- | --- | --- |
| HBDonor | Receptor donates a hydrogen bond | Orange long dashes |
| HBAcceptor | Receptor accepts a hydrogen bond | Red alternating long and short dashes |
| Cationic | Receptor is the positive ionic partner | Blue thick solid line |
| Anionic | Receptor is the negative ionic partner | Teal double solid line |
| Hydrophobic | Hydrophobic contact | Purple spaced dots |
| PiStacking | Ring stacking | Gold double dashed lines |
| CationPi | Receptor cation to ligand ring | Violet line with a plus at the receptor end |
| PiCation | Receptor ring to ligand cation | Green line with a plus at the ligand end |
| VdWContact | Van der Waals contact | Gray fine short dashes |

The same mapping applies to every complex and run. The legend scene illustrates the categories regardless of which contacts are detected.

## PyMOL controls

The session opens in the `Overlay` scene with all complexes visible. Enter these commands in PyMOL.

```text
disable complex_02_*
enable complex_02_*
scene Style_legend, recall
scene Overlay, recall
```

The wildcard selects the structure and all contact graphics for that complex. Use `disable complex_02_Hydrophobic` to hide one detected category in one complex. The overlay scene restores its saved visibility when recalled. The named complex scenes and the build output show the input filenames. See the [PyMOL command reference](https://pymol.org/pymol-command-ref.html) and the [ProLIF fingerprint API](https://prolif.readthedocs.io/en/v2.2.3/source/modules/interaction-fingerprint.html).
