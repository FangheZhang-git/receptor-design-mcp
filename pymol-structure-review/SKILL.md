---
name: pymol-structure-review
description: Build standalone PyMOL sessions for visual review of RFdiffusion and AlphaFold receptor–ligand models from PDB, mmCIF, or gzip-compressed structures.
---

# PyMOL structure review

1. Obtain one structure file per model. Resolve receptor and ligand chain roles from the input or its upstream manifest. Accept RFdiffusion native `.cif.gz` or exported `.pdb`, AlphaFold `.pdb` or `.cif`, or an original experimental complex as a reference.
2. Use [view_models.py](scripts/view_models.py) to create a self-contained `.pse`. For comparable models, place the reference first. Use the fixed receptor backbone fit when RFdiffusion movable windows and original residue numbering are known. Otherwise use the receptor Cα sequence-based fit. For unrelated models, keep individual views with the original coordinate frames. Read [format, alignment, and controls](references/usage.md) for commands.
3. Deliver the session, mapping from model names to input filenames, and alignment counts and RMSDs if applicable. Explain how to show or hide a model and open its individual scene. Create separate sessions when the researcher requests separate RFdiffusion and AlphaFold reviews.
