# Formats, alignment, and session controls

Run the bundled script with a Python interpreter that can import `pymol2` and NumPy. Provide one single-model two-chain complex file per `--model`, with the receptor and ligand chain IDs. Use `<blank>` (quoted) for a blank chain ID. The viewer accepts PDB and mmCIF (`.pdb`, `.cif`, or `.mmcif`) with optional `.gz` compression. State the input chain roles and alignment method when presenting results.

```sh
/path/to/pymol-python scripts/view_models.py \
  --model reference.pdb R L --model diffusion_model.cif.gz R L \
  --movable 40-46 91-95 --out diffusion_review.pse

/path/to/pymol-python scripts/view_models.py \
  --model model_1.pdb B A --model model_2.cif B A \
  --out alphafold_review.pse
```

The first input is the reference. With `--movable`, the viewer fits matching backbone N, Cα, C, and O atom IDs from receptor residues outside the listed windows. This mode requires matching receptor numbering outside the windows. With comparable AlphaFold models, omit `--movable` to fit sequence-matched receptor Cα atoms without outlier rejection. Supply `--unaligned` to retain original coordinate frames when comparing unrelated models. In both fitting modes the same rigid transform moves the receptor and ligand together. The input files are preserved.

The session contains an `Overlay` scene and an individual scene for each model. With `--unaligned`, it opens on the first individual scene. Receptor cartoon colors identify models and blue marks the ligand chains. The first model's receptor is gray. The individual scenes and console output identify each source file. The viewer displays geometry and reports an alignment RMSD in ångströms.

```text
disable model_02
enable model_02
scene model_02, recall
scene Overlay, recall
```

Use [PyMOL's command reference](https://pymol.org/pymol-command-ref.html) for additional display controls.
