---
name: receptor-ligand-distance
description: Inspect a receptor–ligand complex in legacy PDB format, select exactly one receptor chain and one ligand chain, calculate per-receptor-residue minimum heavy-atom distances, and report the distance distribution.
---

# Receptor–ligand distance

1. Use one local PDB containing both partners in the same coordinate frame. Run the bundled script with the PDB and `--list-chains` to show model numbers, chain identifiers, and observed residue counts. Ask for the model if several are present and the researcher has not specified one.
2. Use the chain roles supplied by the researcher. If the file has more than two eligible chains, show the inventory and ask which two to use if either role is unresolved. With exactly two eligible chains, assign the remaining role if the researcher supplied one role, or ask which is the receptor if neither role is known. A single eligible chain cannot be analyzed. Never infer roles from alphabetical order or merge chains.
3. Run [distance.py](scripts/distance.py) with both role flags and a fresh output directory. Preserve the uploaded PDB and write `selected_complex.pdb` as a separate coordinate extract containing only the selected receptor and ligand chains. Use every observed residue with retained heavy atoms in those chains. Compute one minimum Euclidean distance in ångströms per receptor residue against all retained ligand atoms. The default subset is distance ≤ 8 Å and the histogram uses 1 Å count bins. State the resolved model, chain roles, and settings before running.
4. Report the receptor and ligand residue counts, distance range, selected subset size, and output paths. When the researcher requests Rosetta scoring and the `rosetta-residue-energy` skill is installed, pass it the manifest, full minimum-distance CSV, and selected two-chain PDB. Carry forward any residue selection the researcher already specified.

Use `selected_complex.pdb` as the starting structure for all downstream stages. When a later stage needs a prepared or generated structure, carry forward the appropriate derivative of this two-chain extract and preserve the receptor and ligand roles.

Read [method and outputs](references/method.md) for command examples, atom selection rules, and the handoff format.
