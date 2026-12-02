"""Render the ranked receptor sequences and predicted Kd values in one PDF."""

import argparse
from collections import defaultdict
import csv
from itertools import zip_longest
import math
from pathlib import Path


REPORT_NAME = "ranked_receptor_sequences.pdf"
ROWS_PER_GROUP = 20
RESIDUES_PER_PAGE = 100
SITES_PER_TABLE = 12
AA_COLORS = dict(zip("ACDEFGHIKLMNPQRSTVWY", (
    "#9C7002", "#937436", "#B42C30", "#CC3F41", "#823288", "#687782", "#A05024",
    "#21684F", "#6547AB", "#2B805C", "#79662C", "#33758E", "#AA487D", "#596894",
    "#293F8A", "#176FB3", "#087B78", "#AB551A", "#514158", "#A12457",
)))
GROUPS = {
    **dict.fromkeys("AVILMFWY", "Hydrophobic"),
    **dict.fromkeys("STNQ", "Polar"),
    **dict.fromkeys("HKR", "Basic"),
    **dict.fromkeys("DE", "Acidic"),
    **dict.fromkeys("CGP", "Special"),
}
INK = "#24384C"
GRAY = "#DEE4EA"


def varying_positions(sequences):
    return {position for position, residues in enumerate(zip_longest(*sequences))
            if len(set(residues) - {None}) > 1}


def row_labels(axis, rows, start, right_column=True):
    transform = axis.get_yaxis_transform()
    for offset, row in enumerate(rows):
        role = " · control" if row["role"] != "candidate" else ""
        name = f"{start + offset + 1}   {row['candidate_id']}{role}"
        axis.text(-.018, offset, name, va="center", ha="right", transform=transform, color=INK,
                  fontsize=min(9, 250 / len(name)), parse_math=False)
        if right_column:
            kd = float(row["predicted_kd_nM"])
            axis.text(1.025, offset, f"{kd:.4g}", va="center", transform=transform, color=INK, fontsize=9)
    axis.set_ylim(len(rows) - .5, -.5)
    axis.set_axis_off()


def draw_sequences(axis, rows, start, first, stop, variable):
    points = defaultdict(list)
    for offset, row in enumerate(rows):
        for position, residue in enumerate(row["receptor_sequence"][first:stop], first):
            points[(residue, position in variable)].append((position, offset))
    for (residue, highlighted), coordinates in points.items():
        x, y = zip(*coordinates)
        axis.scatter(x, y, s=39, color=AA_COLORS[residue] if highlighted else GRAY, linewidths=0)
        axis.scatter(x, y, s=18, marker=f"${residue}$", color="white" if highlighted else INK, linewidths=0)
    ticks = {first, stop - 1, *range(first + 9, stop - 1, 10)}
    for position in sorted(ticks):
        axis.text(position, -.067, str(position + 1), ha="center", va="top",
                  transform=axis.get_xaxis_transform(), color=INK, fontsize=8)
    axis.set_xlim(first - .5, stop - .5)
    row_labels(axis, rows, start)
    axis.text(1.025, 1.04, "Predicted Kd (nM)", transform=axis.transAxes,
              color=INK, fontsize=9, weight="bold")


def draw_site_table(axis, rows, start, sites):
    for offset, row in enumerate(rows):
        if offset % 2 == 0:
            axis.axhspan(offset - .5, offset + .5, color="#F0F3F6", zorder=0)
        sequence = row["receptor_sequence"]
        for column, position in enumerate(sites):
            if position >= len(sequence):
                axis.text(column + .5, offset, "—", ha="center", va="center", color=INK, fontsize=8)
                continue
            residue = sequence[position]
            axis.text(column + .05, offset, residue, va="center", ha="left", fontsize=8, color="white",
                      bbox={"boxstyle": "round,pad=.17", "facecolor": AA_COLORS[residue], "edgecolor": "none"})
            axis.text(column + .22, offset, GROUPS[residue], va="center", color=INK,
                      fontsize=8 if len(sites) > 8 else 9)
    for column, position in enumerate(sites):
        axis.text(column + .5, 1.02, str(position + 1), transform=axis.get_xaxis_transform(),
                  ha="center", va="bottom", fontsize=9, color=INK, weight="bold")
    axis.set_xlim(0, len(sites))
    row_labels(axis, rows, start, right_column=False)


def save_group(pdf, rows, start, total, first, stop, variable, unequal_lengths):
    import matplotlib.pyplot as plt

    sites = sorted(position for position in variable if first <= position < stop)
    site_blocks = [sites[i:i + SITES_PER_TABLE] for i in range(0, len(sites), SITES_PER_TABLE)] or [[]]
    for part, block in enumerate(site_blocks):
        show_sequence = part == 0
        show_table = bool(block)
        both = show_sequence and show_table
        height = max(5.5, 3.1 + len(rows) * (.34 if both else .21))
        fig = plt.figure(figsize=(17, height), facecolor="white")
        fig.text(.049, .95, "BindPred-ranked receptor sequences", fontsize=22, color=INK, weight="bold")
        heading = (f"Entries {start + 1}–{start + len(rows)} of {total} by predicted Kd, lowest first"
                   f"   •   Sequence positions {first + 1}–{stop}")
        if not show_sequence:
            heading += f"   •   Variable-site table, part {part + 1} of {len(site_blocks)}"
        fig.text(.05, .908, heading, fontsize=11, color=INK)
        if show_sequence:
            bottom = .56 if both else .20
            scatter = fig.add_axes([.22, bottom, .67, .845 - bottom])
            draw_sequences(scatter, rows, start, first, stop, variable)
        if show_table:
            top = .43 if both else .79
            fig.text(.05, top + .047, "Residue identity and biochemical group at variable positions",
                     fontsize=13, color=INK, weight="bold")
            table = fig.add_axes([.22, .125, .67, top - .125])
            draw_site_table(table, rows, start, block)
        note = ("Gray dots mark positions with one observed identity. Colored dots encode amino-acid identity. "
                "Positions are 1-based sequence indices.")
        if unequal_lengths:
            note += " Sequence lengths vary, so shared indices may not correspond after an indel."
        fig.text(.05, .079, "Amino-acid color key", fontsize=9, weight="bold", color=INK, va="center")
        for index, (residue, color) in enumerate(AA_COLORS.items()):
            fig.text(.185 + .025 * index, .079, residue, fontsize=8, color="white", ha="center", va="center",
                     bbox={"boxstyle": "round,pad=.27", "facecolor": color, "edgecolor": "none"})
        fig.text(.05, .032, note, fontsize=9, color=INK)
        pdf.savefig(fig)
        plt.close(fig)


def write_sequence_report(path, ranked):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib.backends.backend_pdf import PdfPages

    if not ranked:
        raise ValueError("No BindPred sequences to plot.")
    ranked = sorted(ranked, key=lambda row: (float(row["predicted_kd_nM"]), row["candidate_id"]))
    for row in ranked:
        sequence = row["receptor_sequence"]
        kd = float(row["predicted_kd_nM"])
        if not sequence or set(sequence) - AA_COLORS.keys() or not math.isfinite(kd) or kd <= 0:
            raise ValueError(f"{row['candidate_id']}: invalid receptor sequence or predicted Kd.")
    sequences = [row["receptor_sequence"] for row in ranked]
    variable = varying_positions(sequences)
    lengths = {len(sequence) for sequence in sequences}
    with PdfPages(path, metadata={"Title": "BindPred-ranked receptor sequences"}) as pdf:
        for start in range(0, len(ranked), ROWS_PER_GROUP):
            rows = ranked[start:start + ROWS_PER_GROUP]
            longest = max(len(row["receptor_sequence"]) for row in rows)
            for first in range(0, longest, RESIDUES_PER_PAGE):
                save_group(pdf, rows, start, len(ranked), first, min(first + RESIDUES_PER_PAGE, longest),
                           variable, len(lengths) > 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranked_csv", type=Path)
    parser.add_argument("pdf", type=Path)
    args = parser.parse_args()
    try:
        with args.ranked_csv.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle)
            if not {"candidate_id", "receptor_sequence", "predicted_kd_nM", "role"}.issubset(reader.fieldnames or []):
                raise ValueError("Use the skill's full predictions_ranked.csv.")
            rows = list(reader)
        write_sequence_report(args.pdf, rows)
    except (OSError, ValueError) as error:
        parser.exit(1, f"BindPred sequence report: {error}\n")


if __name__ == "__main__":
    main()
