"""Draw BindPred Kd distributions by residue identity and biochemical group."""

from collections import defaultdict
import csv
import re
from statistics import median

from sequence_report import GROUPS, varying_positions


FOLDER = "mutation_site_distributions"
GROUP_COLORS = {
    "Hydrophobic": "#40936D", "Polar": "#229CBB", "Basic": "#8253BB",
    "Acidic": "#CC4C4C", "Special": "#76808C",
}
INK = "#172D3E"


def read_mapping(path):
    by_job = defaultdict(dict)
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"job_id", "chain", "original_residue_number", "mpnn_chain_position",
                    "reference_identity", "mutable"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("Use ProteinMPNN's residue_mapping.csv for the scored input.")
        for row in reader:
            mapping = by_job[row["job_id"]]
            if row["mutable"].lower() != "true":
                continue
            position = int(row["mpnn_chain_position"])
            label = row["chain"] + row["original_residue_number"]
            native = row["reference_identity"]
            if position in mapping or not re.fullmatch(r"[A-Za-z0-9]-?\d+[A-Za-z]?", label) or native not in GROUPS:
                raise ValueError(f"Invalid or duplicate mutation site at sequence position {position}.")
            mapping[position] = (label, native)
    if not by_job:
        raise ValueError("The ProteinMPNN residue mapping is empty.")
    first = next(iter(by_job.values()))
    if any(mapping != first for mapping in by_job.values()):
        raise ValueError("ProteinMPNN mutation site mappings differ across backbones.")
    return first


def resolve_sites(rows, positions=None, mapping=None):
    candidates = [row["receptor_sequence"] for row in rows if row["role"] == "candidate"]
    natural = next((row["receptor_sequence"] for row in rows
                    if row["role"] == "control" and row["candidate_id"] == "natural_control"), "")
    lengths = {len(sequence) for sequence in candidates}
    matched_natural = natural if lengths == {len(natural)} else ""
    if mapping is not None:
        sites = read_mapping(mapping)
        source = "ProteinMPNN mutation mask"
    elif positions is not None:
        if len(set(positions)) != len(positions):
            raise ValueError("Give each mutation site once.")
        sites = {position: (f"Position {position}", None) for position in positions}
        source = "specified mutation sites"
    elif len(lengths) == 1:
        reference = [matched_natural] if matched_natural else []
        sites = {index + 1: (f"Position {index + 1}", None)
                 for index in varying_positions(candidates + reference)}
        source = "inferred variable positions"
    else:
        return [], "no shared sequence length"

    resolved = []
    for position, (label, native) in sorted(sites.items()):
        if not 1 <= position <= min(lengths):
            raise ValueError(f"Site {position} must be present in every candidate receptor sequence.")
        identity = native or (matched_natural[position - 1] if matched_natural else None)
        resolved.append((position, label, identity))
    return resolved, source


def grouped_points(axis, candidates, position, top, by_group, rng):
    groups = defaultdict(list)
    for row in candidates:
        letter = row["receptor_sequence"][position - 1]
        category = GROUPS[letter] if by_group else letter
        groups[category].append(row)
    ordered = sorted(groups, key=lambda key: (median(row["predicted_kd_nM"] for row in groups[key]), key))
    labels = []
    for index, category in enumerate(ordered):
        rows = groups[category]
        kd = [row["predicted_kd_nM"] for row in rows]
        x = index + rng.uniform(-.23, .23, len(rows))
        group = category if by_group else GROUPS[category]
        axis.scatter(x, kd, s=17, color=GROUP_COLORS[group], alpha=.38, linewidths=0, zorder=2)
        axis.hlines(median(kd), index - .29, index + .29, color=INK, lw=3, zorder=3)
        highlighted = [i for i, row in enumerate(rows) if row["candidate_id"] in top]
        axis.scatter(x[highlighted], [kd[i] for i in highlighted], s=29, facecolors="none",
                     edgecolors=INK, linewidths=.9, zorder=4)
        labels.append(f"{category}\nn={len(rows)}\ntop{len(top)}={len(highlighted)}")
    axis.set_xticks(range(len(ordered)), labels, fontsize=9)
    axis.set_xlim(-.65, len(ordered) - .35)
    axis.set_ylabel("Whole-sequence predicted Kd (nM)")
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", color="#E7EDF1")
    axis.set_axisbelow(True)


def write_site_plots(output, ranked, sites, source):
    if not sites:
        return
    import matplotlib.pyplot as plt
    import numpy as np

    directory = output / FOLDER
    directory.mkdir(exist_ok=False)
    candidates = [row for row in ranked if row["role"] == "candidate"]
    top = {row["candidate_id"] for row in candidates[:20]}
    natural = next((row for row in ranked if row["role"] == "control"
                    and row["candidate_id"] == "natural_control"), None)
    for position, label, native in sites:
        fig, axes = plt.subplots(1, 2, figsize=(17, 6.4), sharey=True,
                                 gridspec_kw={"width_ratios": [1.65, 1]}, facecolor="white")
        rng = np.random.default_rng(position)
        for axis, by_group, heading in zip(axes, (False, True), ("Amino-acid identity", "Biochemical group")):
            grouped_points(axis, candidates, position, top, by_group, rng)
            axis.set_title(heading, loc="left", weight="bold", fontsize=13, pad=12)
            if natural:
                kd = natural["predicted_kd_nM"]
                axis.axhline(kd, color="#B44343", linestyle="--", lw=1.4,
                             label=f"Natural control ({kd:.4g} nM)")
        axes[1].tick_params(axis="y", labelleft=True)
        if natural:
            axes[0].legend(frameon=False, loc="upper left", fontsize=9)
        fig.subplots_adjust(left=.067, right=.978, bottom=.24, top=.81, wspace=.22)
        fig.text(.067, .95, f"{label} | Candidate grouping and predicted binding",
                 fontsize=21, weight="bold", color=INK)
        subtitle = f"{len(candidates):,} candidates  •  Sequence position {position}  •  {source}"
        if native:
            subtitle += f"  •  Reference residue {native}"
        fig.text(.067, .906, subtitle, fontsize=10, color=INK)
        fig.text(.067, .068, f"Dots: candidates  •  Dark bars: medians  •  Outlines: top {len(top)} overall"
                 "  •  Groups ordered by median Kd", fontsize=10, color=INK)
        fig.text(.067, .035, "Lower Kd indicates stronger predicted binding. Group differences describe full sequences.",
                 fontsize=10, color=INK)
        filename = f"{label}_position_{position:04}.png" if label != f"Position {position}" else f"position_{position:04}.png"
        fig.savefig(directory / filename, dpi=190)
        plt.close(fig)
