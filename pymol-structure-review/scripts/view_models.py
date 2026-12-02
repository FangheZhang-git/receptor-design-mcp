#!/usr/bin/env python3
"""Create one PyMOL structure-review session from PDB or mmCIF models."""
import argparse
import gzip
import hashlib
import os
from pathlib import Path
import re
import shutil
import tempfile


PALETTE = (
    (0.52, 0.54, 0.58), (0.92, 0.44, 0.16), (0.21, 0.60, 0.44),
    (0.57, 0.32, 0.72), (0.76, 0.30, 0.45), (0.68, 0.55, 0.15),
)


def chain_selection(obj, chain):
    chain_id = chain or '""'
    return f"({obj} and chain {chain_id})"


def load_model(cmd, source, obj, scratch):
    name = source.name.lower()
    compressed = name.endswith(".gz")
    extension = Path(name.removesuffix(".gz")).suffix
    formats = {".pdb": "pdb", ".cif": "cif", ".mmcif": "cif"}
    if extension not in formats:
        raise ValueError(f"Unsupported input format: {source.name}")
    path = source
    if compressed:
        path = scratch / f"{obj}{extension}"
        with gzip.open(source, "rb") as read, path.open("wb") as write:
            shutil.copyfileobj(read, write)
    cmd.load(str(path), obj, format=formats[extension])
    if cmd.count_states(obj) != 1:
        raise ValueError(f"Expected one coordinate model in {source.name}.")


def fixed_backbone(cmd, receptor, windows):
    atoms = cmd.get_model(f"{receptor} and name N+CA+C+O", state=1).atom
    anchors = {}
    for atom in atoms:
        match = re.match(r"-?\d+", atom.resi)
        if not match:
            raise ValueError(f"Could not read receptor residue number: {atom.resi!r}")
        number = int(match[0])
        if any(start <= number <= end for start, end in windows):
            continue
        key = (atom.resi, atom.name)
        if key in anchors:
            raise ValueError(f"Duplicate receptor anchor {key}; resolve alternate locations first.")
        anchors[key] = atom.coord
    return anchors


def rigid_fit(cmd, mobile_obj, mobile, reference, np):
    if mobile.keys() != reference.keys() or len(mobile) < 3:
        raise ValueError(f"{mobile_obj} needs matching fixed receptor backbone atom IDs.")
    keys = sorted(reference)
    x = np.array([mobile[key] for key in keys], dtype=float)
    y = np.array([reference[key] for key in keys], dtype=float)
    xc, yc = x - x.mean(axis=0), y - y.mean(axis=0)
    if min(np.linalg.matrix_rank(xc), np.linalg.matrix_rank(yc)) < 2:
        raise ValueError("The fixed receptor atoms do not define a rigid fit.")
    u, _, vh = np.linalg.svd(xc.T @ yc)
    sign = np.eye(3)
    if np.linalg.det(u @ vh) < 0:
        sign[-1, -1] = -1
    rotation = u @ sign @ vh
    translation = y.mean(axis=0) - x.mean(axis=0) @ rotation
    xyz = cmd.get_coords(mobile_obj, state=1)
    cmd.load_coords(xyz @ rotation + translation, mobile_obj, state=1)
    deviations = x @ rotation + translation - y
    return len(keys), float(np.sqrt(np.mean(np.sum(deviations ** 2, axis=1))))


def check_ca(cmd, selection, np):
    xyz = cmd.get_coords(selection, state=1)
    if xyz is None or len(xyz) < 3 or np.linalg.matrix_rank(xyz - xyz.mean(axis=0)) < 2:
        raise ValueError("An overlay needs at least three noncollinear receptor Cα atoms per model.")


def build_session(args, windows, out, scratch, pymol2, np):
    with pymol2.PyMOL() as instance:
        cmd = instance.cmd
        cmd.set("retain_order", 1)
        cmd.set("cif_use_auth", 1)
        cmd.set("auto_zoom", 0)
        cmd.set("orthoscopic", 1)
        cmd.set("scene_buttons", 1)
        cmd.set("antialias", 2)
        cmd.bg_color("white")
        cmd.viewport(1200, 850)
        cmd.set_color("review_ligand_blue", (0.25, 0.56, 0.80))
        reference = None
        records = []
        for index, (filename, receptor, ligand) in enumerate(args.model, 1):
            source = Path(filename)
            obj = f"model_{index:02}"
            receptor, ligand = ("" if c == "<blank>" else c for c in (receptor, ligand))
            if any(c and not re.fullmatch(r"[A-Za-z0-9_]+", c) for c in (receptor, ligand)):
                raise ValueError("Use simple alphanumeric chain IDs or <blank>.")
            load_model(cmd, source, obj, scratch)
            if receptor == ligand or set(cmd.get_chains(obj)) != {receptor, ligand}:
                raise ValueError(f"{source.name} must have exactly the two specified chains.")
            rec_selection = chain_selection(obj, receptor)
            lig_selection = chain_selection(obj, ligand)
            if cmd.get_chains(rec_selection) != [receptor] or cmd.get_chains(lig_selection) != [ligand]:
                raise ValueError(f"Could not select the two chain roles unambiguously in {source.name}.")
            xyz = cmd.get_coords(obj, state=1)
            if xyz is None or not np.isfinite(xyz).all():
                raise ValueError(f"{source.name} lacks valid finite coordinates.")
            if not all(cmd.count_atoms(f"{selection} and polymer.protein and name CA") > 0
                       for selection in (rec_selection, lig_selection)):
                raise ValueError(f"{source.name} must contain two protein chains.")

            alignment = None
            if len(args.model) > 1 and not args.unaligned:
                if windows:
                    anchors = fixed_backbone(cmd, rec_selection, windows)
                    if reference is None:
                        reference = anchors
                    else:
                        count, rmsd = rigid_fit(cmd, obj, anchors, reference, np)
                        alignment = {"method": "fixed receptor backbone", "atom_count": count,
                                     "rmsd_A": rmsd}
                else:
                    ca = f"{rec_selection} and name CA"
                    check_ca(cmd, ca, np)
                    if reference is None:
                        reference = ca
                    else:
                        fit = cmd.align(ca, reference, cycles=0, mobile_state=1, target_state=1)
                        if fit[1] < 3 or not np.isfinite(fit[0]):
                            raise ValueError(f"{source.name} has too few matched receptor Cα atoms.")
                        alignment = {"method": "sequence-matched receptor Cα", "atom_count": fit[1],
                                     "rmsd_A": fit[0]}

            color = f"review_color_{index:02}"
            color_index = 0 if index == 1 else 1 + (index - 2) % (len(PALETTE) - 1)
            cmd.set_color(color, PALETTE[color_index])
            cmd.hide("everything", obj)
            cmd.show("cartoon", f"{obj} and polymer.protein")
            cmd.color(color, rec_selection)
            cmd.color("review_ligand_blue", lig_selection)
            cmd.set_title(obj, 1, source.name)
            checksum = hashlib.sha256(source.read_bytes()).hexdigest()
            records.append({"object": obj, "source": source.name, "source_sha256": checksum,
                            "receptor": receptor, "ligand": ligand, "alignment": alignment})
            result = f"{obj}: {source.name}, receptor {receptor or '<blank>'}, ligand {ligand or '<blank>'}"
            if alignment:
                result += f", {alignment['atom_count']} fitted atoms, RMSD {alignment['rmsd_A']:.4f} Å"
            print(result)

        cmd.orient("model_*")
        cmd.zoom("model_*", buffer=4)
        cmd.scene("Overlay", "store", message=["Toggle models with enable or disable model_02."])
        for record in records:
            obj = record["object"]
            cmd.disable("model_*")
            cmd.enable(obj)
            cmd.orient(obj)
            cmd.zoom(obj, buffer=4)
            cmd.scene(obj, "store", message=[record["source"]])
        cmd.scene("model_01" if args.unaligned else "Overlay", "recall", animate=0)
        instance.session.structure_review = {"models": records, "movable_windows": windows,
                                             "unaligned": args.unaligned, "reference": "model_01"}
        target = scratch / "review.pse"
        cmd.save(str(target))
    os.link(target, out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", nargs=3, action="append", required=True,
                        metavar=("FILE", "RECEPTOR", "LIGAND"))
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--movable", nargs="+", default=[], help="Receptor windows excluded from the rigid fit")
    options.add_argument("--unaligned", action="store_true", help="Leave input models in their original frames")
    parser.add_argument("--out", type=Path, required=True, help="New .pse output path")
    args = parser.parse_args()

    windows = []
    for window in args.movable:
        match = re.fullmatch(r"(-?\d+)(?:-(-?\d+))?", window)
        if not match:
            raise ValueError(f"Invalid receptor window: {window!r}")
        start, end = int(match[1]), int(match[2] or match[1])
        if start > end:
            raise ValueError(f"Invalid receptor window: {window!r}")
        windows.append((start, end))
    out = args.out.resolve()
    if args.out.suffix.lower() != ".pse" or args.out.is_symlink() or out.exists():
        raise ValueError("Choose an unused .pse output path.")

    import numpy as np
    import pymol2

    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".structure-review-", dir=out.parent) as temporary:
        build_session(args, windows, out, Path(temporary), pymol2, np)
    print(out)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, ImportError) as error:
        raise SystemExit(f"Structure review: {error}") from None
