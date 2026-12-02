"""Render prepared complexes and contacts in PyMOL's own Python environment."""
import json
from pathlib import Path
import sys

import numpy as np
import pymol2
from pymol import cgo
from pymol.vfont import plain


# Colors and line patterns are category-specific across every group.
STYLES = {
    "HBDonor": ([0.92, 0.43, 0.05], "Receptor donor: long dashes"),
    "HBAcceptor": ([0.75, 0.12, 0.20], "Receptor acceptor: long-short dashes"),
    "Cationic": ([0.10, 0.32, 0.85], "Receptor positive: thick solid"),
    "Anionic": ([0.10, 0.62, 0.65], "Receptor negative: double solid"),
    "Hydrophobic": ([0.57, 0.20, 0.70], "Hydrophobic: spaced dots"),
    "PiStacking": ([0.69, 0.49, 0.05], "Pi stacking: double dashes"),
    "CationPi": ([0.35, 0.16, 0.65], "Cation-pi: plus at receptor end"),
    "PiCation": ([0.04, 0.53, 0.43], "Pi-cation: plus at ligand end"),
    "VdWContact": ([0.36, 0.39, 0.42], "Van der Waals: fine short dashes"),
}


def cylinder(a, b, width, rgb):
    return [cgo.CYLINDER, *a, *b, width, *rgb, *rgb]


def graphic(a, b, kind):
    rgb = STYLES[kind][0]
    length = float(np.linalg.norm(b - a))
    if length < 0.001:
        raise ValueError(f"Coincident endpoints for {kind}.")
    direction = (b - a) / length
    if kind == "Cationic":
        return cylinder(a, b, 0.085, rgb)
    if kind == "Hydrophobic":
        data = []
        for distance in np.linspace(0.12, max(0.12, length - 0.12), max(2, int(length / 0.55))):
            data.extend([cgo.COLOR, *rgb, cgo.SPHERE, *(a + direction * distance), 0.085])
        return data

    side = np.cross(direction, [0, 0, 1])
    if np.linalg.norm(side) < 0.1:
        side = np.cross(direction, [0, 1, 0])
    side /= np.linalg.norm(side)
    if kind == "Anionic":
        offset = 0.12 * side
        return cylinder(a + offset, b + offset, 0.04, rgb) + cylinder(a - offset, b - offset, 0.04, rgb)
    if kind in {"CationPi", "PiCation"}:
        center = a if kind == "CationPi" else b
        along = 0.23 * direction
        across = 0.23 * side
        return (cylinder(a, b, 0.05, rgb)
                + cylinder(center - along, center + along, 0.07, rgb)
                + cylinder(center - across, center + across, 0.07, rgb))

    pattern, gap, radius = {
        "HBDonor": ([0.55], 0.28, 0.05),
        "HBAcceptor": ([0.55, 0.16], 0.22, 0.05),
        "PiStacking": ([0.35], 0.18, 0.04),
        "VdWContact": ([0.12], 0.17, 0.023),
    }[kind]
    offsets = (-0.12 * side, 0.12 * side) if kind == "PiStacking" else (np.zeros(3),)
    data = []
    position, segment = 0.0, 0
    while position < length:
        dash = pattern[segment % len(pattern)]
        start = a + direction * position
        end = a + direction * min(position + dash, length)
        for offset in offsets:
            data.extend(cylinder(start + offset, end + offset, radius, rgb))
        position += dash + gap
        segment += 1
    return data


def chain_selection(obj, chain):
    chain_id = chain or '""'
    return f"({obj} and chain {chain_id})"


def receptor_points(cmd, selection):
    points = cmd.get_coords(selection, state=1)
    if points is None or len(points) < 3 or np.linalg.matrix_rank(points - points.mean(axis=0)) < 2:
        raise ValueError("Each receptor needs at least three noncollinear Cα atoms for an overlay.")
    return points


def load_complex(cmd, directory, record, reference):
    group = record["group"]
    obj = f"{group}_structure"
    path = directory / f"{group}.pdb"
    cmd.load(str(path), obj)
    expected = np.array([
        [float(line[i:i+8]) for i in (30, 38, 46)]
        for line in path.read_text().splitlines() if line.startswith(("ATOM  ", "HETATM"))
    ])
    coords = cmd.get_coords(obj, state=1)
    if coords is None or coords.shape != expected.shape or not np.allclose(
        coords, expected, rtol=0, atol=0.001
    ):
        raise ValueError(f"PyMOL changed the prepared {group} atom order or coordinates.")

    receptor = chain_selection(obj, record["receptor"])
    ligand = chain_selection(obj, record["ligand"])
    alpha_carbons = f"{receptor} and name CA"
    if reference is not None:
        receptor_points(cmd, alpha_carbons)
        alignment = cmd.align(alpha_carbons, reference, cycles=0, mobile_state=1, target_state=1)
        if alignment[1] < 3 or not np.isfinite(alignment[0]):
            raise ValueError(f"{group} has too few matching receptor Cα atoms for an overlay.")
        record["alignment"] = {"receptor_ca_count": alignment[1], "rmsd_A": alignment[0]}
        print(f"{group}: receptor alignment Cα={alignment[1]}, RMSD={alignment[0]:.3f} Å", flush=True)
    aligned = cmd.get_coords(obj, state=1)
    cmd.hide("everything", obj)
    cmd.show("cartoon", obj)
    cmd.color("palegreen", receptor)
    cmd.color("lightblue", ligand)
    cmd.set("cartoon_transparency", 0.30, obj)
    if record["sites"]:
        selected = receptor + " and resi " + "+".join(record["sites"])
        cmd.show("sticks", selected + " and not hydro")
        cmd.color("wheat", selected + " and elem C")
        cmd.label(selected + " and name CA", 'chain + ":" + resn + resi')

    cmd.group(group, obj)
    cmd.set_title(obj, 1, record["source"])
    for kind, contacts in record["contacts"].items():
        data = []
        for a_indices, b_indices in contacts:
            before = np.linalg.norm(coords[a_indices].mean(axis=0) - coords[b_indices].mean(axis=0))
            a, b = aligned[a_indices].mean(axis=0), aligned[b_indices].mean(axis=0)
            if abs(float(np.linalg.norm(a - b)) - before) > 0.002:
                raise ValueError("PyMOL alignment changed a contact distance.")
            data.extend(graphic(a, b, kind))
        contact_name = f"{group}_{kind}"
        cmd.load_cgo(data, contact_name)
        cmd.group(group, contact_name)
    cmd.group(group, action="close")
    return alpha_carbons


def make_legend(cmd):
    labels, samples = [], []
    for index, (kind, (_, description)) in enumerate(STYLES.items()):
        y = -1.20 * index
        samples.extend(graphic(np.array([0.0, y, 0.0]), np.array([4.0, y, 0.0]), kind))
        cgo.cyl_text(labels, plain, [4.7, y - 0.22, 0.0], f"{kind}  {description}", 0.025,
                     color=[0.10, 0.12, 0.15], axes=[[0.56, 0, 0], [0, 0.56, 0], [0, 0, 0.56]])
    cmd.load_cgo(samples, "legend_patterns")
    cmd.load_cgo(labels, "legend_labels")
    cmd.group("Interaction_legend", "legend_patterns legend_labels")


def main(directory):
    payload = json.loads((directory / "session.json").read_text(encoding="utf-8"))
    records = payload["inputs"]
    instance = pymol2.PyMOL()
    instance.start()
    try:
        cmd = instance.cmd
        cmd.set("retain_order", 1)
        cmd.set("auto_zoom", 0)
        cmd.set("orthoscopic", 1)
        cmd.set("scene_buttons", 1)
        cmd.bg_color("white")
        cmd.viewport(1200, 850)
        reference = None
        for record in records:
            alpha_carbons = load_complex(cmd, directory, record, reference)
            if reference is None and len(records) > 1:
                receptor_points(cmd, alpha_carbons)
                reference = alpha_carbons

        make_legend(cmd)
        cmd.disable("legend_*")
        cmd.orient("*_structure")
        cmd.zoom("*_structure", buffer=3)
        cmd.scene("Overlay", "store", message=["Prepared ProLIF contacts", "Toggle models with enable or disable complex_02_*."])
        for record in records:
            group = record["group"]
            for other in records:
                if other["group"] == group:
                    cmd.enable(other["group"] + "_*")
                else:
                    cmd.disable(other["group"] + "_*")
            cmd.orient(f"{group}_structure")
            cmd.zoom(f"{group}_structure", buffer=3)
            cmd.scene(group, "store", message=[record["source"],
                      f'Receptor {record["receptor"] or "<blank>"} | ligand {record["ligand"] or "<blank>"}'])
        for record in records:
            cmd.disable(record["group"] + "_*")
        cmd.enable("legend_*")
        cmd.reset()
        cmd.zoom("Interaction_legend", buffer=2)
        cmd.scene("Style_legend", "store", message=["Illustrative interaction styles"])
        cmd.scene("Overlay", "recall", animate=0)
        instance.session.prolif_review = payload
        cmd.save(str(directory / "contacts.pse"))
    finally:
        instance.stop()


if __name__ == "__main__":
    main(Path(sys.argv[1]))
