---
name: rfdiffusion3-backbones
description: Plan and run constrained RFdiffusion3 partial diffusion on an existing two-chain receptor complex, using explicit receptor coordinate windows and sequence masks, and export modified two-chain structures.
---

# RFdiffusion3 backbone generation

1. Use `selected_complex.pdb` from the distance stage, or its matched two-chain coordinate derivative. Resolve the receptor and ligand chain roles. Ask which receptor residues may mutate and which receptor residues may move, using original PDB numbering. Reuse explicit choices already made. If the researcher has not selected movable windows, offer the default of each mutation site plus two residues before and two after it on the receptor chain. Merge overlaps and stop at the receptor termini.
2. Use [run.py](scripts/run.py) to prepare a CPU-only plan. State both chain ranges, the resolved movable residues, the mutation sites, the partial-noise levels, seed schedule, and model build. Generate 15 structures per level for 60 total. Read [protocol and commands](references/protocol.md) for the settings and launch commands.
3. Suggest one NVIDIA B200 GPU per worker for generation. Execute the plan in the researcher's compatible CUDA environment when generation is requested. Keep the ligand coordinates and identities and the receptor outside the respective masks conditioned as fixed. Each job starts from the same input PDB.
4. Deliver the modified two-chain structures and run records. Report failures, residue and backbone checks, and aligned fixed-receptor displacement. Ask whether the researcher wants the optional [coarse geometry screen](references/protocol.md#optional-coarse-geometry-screen). Run it only if chosen. Summarize passes, severe defects, and cases needing review, with IDs and reasons for flagged structures. Use `pymol-structure-review` when installed and the researcher wants a visual comparison.
5. Ask which structures, if any, the researcher wants excluded before ProteinMPNN. Use [review.py](scripts/review.py) to record their decision and reason for each exclusion, and omit those IDs from the ProteinMPNN input manifest. Preserve all original structures and reports. Pass the manifest to `proteinmpnn-receptor-design` when installed, including the retained native structures, original reference, and mutation sites.
