#!/usr/bin/env python3
"""Plot whole-interface ProLIF counts for every entry in a BindPred cohort."""

import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import MaxNLocator
import numpy as np

from run import TYPES

LABELS = ("HB donor", "HB acceptor", "Cationic", "Anionic", "Hydrophobic",
          "π stacking", "Cation–π", "π–cation", "vdW")
SEQUENCES = ("receptor_sequence", "ligand_sequence")


def join_results(ranking, summaries):
    with ranking.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"candidate_id", "predicted_kd_nM", "role", *SEQUENCES}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("Use the full BindPred predictions_ranked.csv with sequences and roles.")
        rows = list(reader)
    by_id = {row["candidate_id"]: row for row in rows}
    if len(by_id) != len(rows) or "" in by_id:
        raise ValueError("BindPred candidate IDs must be unique and nonempty.")
    for row in rows:
        kd = float(row["predicted_kd_nM"])
        if not math.isfinite(kd) or kd <= 0 or row["role"] not in {"candidate", "control"}:
            raise ValueError(f"{row['candidate_id']}: invalid BindPred Kd or role.")
        row["predicted_kd_nM"] = kd
        row["counts"] = None

    for path in summaries:
        payload = json.loads(path.read_text(encoding="utf-8"))
        if payload["scope"] != "whole_interface":
            raise ValueError(f"{path}: charts require whole-interface ProLIF results.")
        for item in payload["complexes"]:
            name = item["candidate_id"]
            if name not in by_id:
                raise ValueError(f"{path}: unrecognized or absent BindPred ID {name!r}.")
            row = by_id[name]
            if row["counts"] is not None:
                raise ValueError(f"{name}: supply exactly one selected model for the chart.")
            if any(not row[key] or row[key] != item[key] for key in SEQUENCES):
                raise ValueError(f"{name}: PDB chain sequences differ from the BindPred pair.")
            counts = item["counts"]
            if set(counts) != set(TYPES) or any(type(n) is not int or n < 0 for n in counts.values()):
                raise ValueError(f"{name}: invalid ProLIF residue-pair counts.")
            row["counts"] = counts
            row["model"] = item["source"]
            row["model_sha256"] = item["sha256"]
    candidates = sorted((r for r in rows if r["role"] == "candidate"),
                        key=lambda row: (row["predicted_kd_nM"], row["candidate_id"]))
    if not candidates:
        raise ValueError("The BindPred table has no candidates.")
    for index, row in enumerate(candidates, 1):
        row["candidate_order"] = index
    return candidates, [r for r in rows if r["role"] == "control"]


def measured(rows, kind):
    return [row["counts"][kind] for row in rows if row["counts"] is not None]


def heatmaps(output, candidates, controls):
    maximum = max(1, max((max(row["counts"].values())
                          for row in candidates + controls if row["counts"] is not None), default=0))
    colors = matplotlib.colormaps["YlGnBu"].with_extremes(bad="#DDE2E7")
    with PdfPages(output / "whole_interface_ranked_heatmap.pdf") as pdf:
        for start in range(0, len(candidates), 100):
            page = candidates[start:start + 100]
            columns = min(4, math.ceil(len(page) / 25))
            fig, axes = plt.subplots(1, columns, squeeze=False,
                                     figsize=(max(7, 5.6 * columns), max(6, 3.8 + .28 * (25 + len(controls)))))
            fig.subplots_adjust(left=.19 if columns == 1 else .12, right=.97, top=.81,
                                bottom=.21, wspace=.95)
            for offset, axis in enumerate(axes.flat):
                block = page[offset * 25:(offset + 1) * 25]
                rows = controls + block
                matrix = np.array([[row["counts"][kind] if row["counts"] is not None else np.nan
                                    for kind in TYPES] for row in rows])
                image = axis.imshow(matrix, cmap=colors, vmin=0, vmax=maximum, aspect="auto")
                labels = []
                for row in rows:
                    number = row.get("candidate_order", "Ctrl")
                    labels.append(f"{number}  {row['candidate_id']}  {row['predicted_kd_nM']:.3g}")
                axis.set_yticks(range(len(rows)), labels, fontsize=7.5, usetex=False, parse_math=False)
                axis.set_xticks(range(len(TYPES)), LABELS, rotation=60, ha="right", fontsize=8)
                if controls:
                    axis.axhline(len(controls) - .5, color="#BE682C", lw=1.2)
                axis.set_title(f"Candidate order {block[0]['candidate_order']}–{block[-1]['candidate_order']}",
                               fontsize=10, pad=9)
                for y, cells in enumerate(matrix):
                    for x, value in enumerate(cells):
                        axis.text(x, y, "—" if np.isnan(value) else f"{value:.0f}", ha="center", va="center",
                                  color="white" if value > maximum * .55 else "#172E40", fontsize=7.5)
            fig.suptitle("BindPred-ranked contacts | Whole interface", fontsize=20,
                         color="#18394A", weight="bold", y=.97)
            fig.text(.06, .895, f"Candidates {start + 1}–{start + len(page)} of {len(candidates)}"
                     "  •  Row labels show candidate order, ID, and predicted Kd (nM)", fontsize=10)
            bar = fig.add_axes([.36, .073, .30, .014])
            fig.colorbar(image, cax=bar, orientation="horizontal", label="Residue-pair count (shared scale)")
            fig.text(.06, .025, "Gray cells (—) indicate unavailable contact results. "
                     "Directional interactions refer to the receptor.", fontsize=9)
            pdf.savefig(fig)
            plt.close(fig)


def distributions(output, candidates, controls):
    top = candidates[:100]
    fig, axes = plt.subplots(3, 3, figsize=(15, 12))
    fig.subplots_adjust(left=.075, right=.97, top=.82, bottom=.10, hspace=.65, wspace=.32)
    for axis, kind, label in zip(axes.flat, TYPES, LABELS):
        all_values = measured(candidates, kind)
        top_values = measured(top, kind)
        control_values = measured(controls, kind)
        observed = sorted(set(all_values + control_values)) or [0]
        maximum = observed[-1]
        # Keep missing data outside the integer contact bins.
        missing_x = maximum + max(2, math.ceil(maximum * .08))
        all_counts, top_counts = Counter(all_values), Counter(top_values)
        all_percent = [100 * all_counts[n] / len(candidates) for n in observed]
        top_percent = [100 * top_counts[n] / len(top) for n in observed]
        all_percent.append(100 * (len(candidates) - len(all_values)) / len(candidates))
        top_percent.append(100 * (len(top) - len(top_values)) / len(top))
        axis.bar(observed + [missing_x], all_percent, width=1, color="#B2C3CE",
                 label=f"All {len(candidates)} candidates")
        edges = sorted({edge for n in observed for edge in (n - .5, n + .5)})
        heights = [100 * top_counts[left + .5] / len(top) for left in edges[:-1]]
        axis.stairs(heights, edges, color="#087784", linewidth=1.6, label=f"Top {len(top)} candidates")
        axis.bar([missing_x], [top_percent[-1]], width=1, fill=False, edgecolor="#087784", linewidth=1.6)
        controls_by_count = defaultdict(list)
        for index, row in enumerate(controls, 1):
            if row["counts"] is not None:
                controls_by_count[row["counts"][kind]].append(f"C{index}")
        for value, tags in controls_by_count.items():
            axis.axvline(value, color="#AF5C21", linestyle="--", lw=1.5, zorder=3)
            axis.text(value, .98, "/".join(tags), transform=axis.get_xaxis_transform(),
                      ha="center", va="top", color="#854518", fontsize=7,
                      bbox={"facecolor": "white", "edgecolor": "none", "pad": 1}, zorder=4)
        ticks = MaxNLocator(nbins=5, integer=True).tick_values(0, maximum)
        ticks = [int(n) for n in ticks if 0 <= n <= maximum]
        axis.set_xticks(ticks + [missing_x], [str(n) for n in ticks] + ["NA"])
        axis.set_xlim(-.55, missing_x + .65)
        axis.set_ylim(0, max(all_percent + top_percent) * 1.16)
        axis.spines[["top", "right"]].set_visible(False)
        axis.set(title=label, xlabel="Residue-pair count", ylabel="Candidates (%)")
        axis.grid(axis="y", alpha=.18)
        axis.set_axisbelow(True)
    fig.suptitle("ProLIF contact distributions | Whole interface", fontsize=20,
                 color="#18394A", weight="bold", y=.97)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(.068, .94), frameon=False, ncol=2)
    control_key = ", ".join(f"C{i} {r['candidate_id']}" + (" (NA)" if r["counts"] is None else "")
                            for i, r in enumerate(controls, 1))
    fig.text(.075, .865, f"Dashed references: {control_key}" if controls else
             "Candidate distributions shown without control references.", fontsize=9, wrap=True)
    fig.text(.075, .035, "Each group uses its full BindPred denominator. NA includes every entry without contact counts.",
             fontsize=10)
    for extension in ("pdf", "png"):
        fig.savefig(output / f"whole_interface_contact_distributions.{extension}", dpi=180)
    plt.close(fig)


def write_evidence(output, candidates, controls):
    rows = candidates + controls
    columns = ["candidate_id", "role", "candidate_order", "predicted_kd_nM", "status",
               "model", "model_sha256", *TYPES]
    with (output / "cohort_contacts.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            counts = row["counts"]
            writer.writerow({**row, "status": "measured" if counts is not None else "missing", **(counts or {})})

    groups = {"all_candidates": candidates, "top_candidates": candidates[:100]}
    report = {"groups": {}, "controls": {r["candidate_id"]: r["counts"] for r in controls}}
    for label, group in groups.items():
        stats = {}
        for kind in TYPES:
            values = measured(group, kind)
            stats[kind] = {
                "median_measured": float(np.median(values)) if values else None,
                "frequency_by_count": dict(sorted(Counter(values).items())),
                "above_measured_controls": {
                    row["candidate_id"]: sum(n > row["counts"][kind] for n in values)
                    for row in controls if row["counts"] is not None
                },
            }
        report["groups"][label] = {
            "size": len(group), "measured": sum(r["counts"] is not None for r in group),
            "missing_ids": [r["candidate_id"] for r in group if r["counts"] is None],
            "interactions": stats,
        }
    (output / "interpretation_evidence.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranking", type=Path)
    parser.add_argument("--contacts", type=Path, action="append", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        candidates, controls = join_results(args.ranking, args.contacts)
        args.out.mkdir(parents=True, exist_ok=False)
        heatmaps(args.out, candidates, controls)
        distributions(args.out, candidates, controls)
        write_evidence(args.out, candidates, controls)
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(1, f"ProLIF interpretation: {error}\n")


if __name__ == "__main__":
    main()
