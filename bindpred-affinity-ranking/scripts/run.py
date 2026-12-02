"""Score deduplicated protein sequence pairs with the general BindPred model."""

import argparse
import csv
from hashlib import sha256
from importlib.metadata import version
import json
import math
from pathlib import Path
import platform
import shutil
import tempfile
from urllib.request import urlopen

COLUMNS = ("candidate_id", "receptor_sequence", "ligand_sequence")
AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")
REVISION = "89a595d1c161a95783d904f5c5b3cce565e52848"
MODEL_URL = f"https://huggingface.co/hbp5181/BindPred/resolve/{REVISION}/ESM2_BindPred.cbm"
MODEL_SHA256 = "f56ac4a1d63149d6e870f89621c2a63c46070d8b9725502230a14167afaeb47f"
ESM_MODEL = "esm2_t33_650M_UR50D"
REFERENCE = Path(__file__).resolve().parents[1] / "references" / "1a22.json"


def read_pairs(path, role):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        names = reader.fieldnames or []
        if not set(COLUMNS).issubset(names) or len(set(names)) != len(names):
            raise ValueError(f"{path}: expected unique column names including {', '.join(COLUMNS)}")
        rows = []
        for line, row in enumerate(reader, 2):
            candidate_id = row["candidate_id"]
            if None in row or not candidate_id or candidate_id != candidate_id.strip():
                raise ValueError(f"{path}, row {line}: invalid row or candidate ID")
            for column in COLUMNS[1:]:
                sequence = row[column]
                if not sequence or len(sequence) > 1022 or set(sequence) - AMINO_ACIDS:
                    raise ValueError(f"{path}, row {line}: {column} needs 1–1022 uppercase canonical residues")
            rows.append({**{column: row[column] for column in COLUMNS}, "role": role})
    return rows


def load_inputs(candidates_path, controls_path):
    candidates = read_pairs(candidates_path, "candidate")
    if not candidates:
        raise ValueError("At least one candidate is required")
    pairs = {(row["receptor_sequence"], row["ligand_sequence"]) for row in candidates}
    if len(pairs) != len(candidates):
        raise ValueError("Candidate pairs must be deduplicated by ProteinMPNN")
    if any(row["candidate_id"] == "natural_control" for row in candidates):
        raise ValueError("Use natural_control only in the controls CSV")
    controls = read_pairs(controls_path, "control") if controls_path else []
    rows = candidates + controls
    if len({row["candidate_id"] for row in rows}) != len(rows):
        raise ValueError("Candidate and control IDs must be unique")
    return rows


def digest(path):
    checksum = sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def write_rows(path, rows, columns):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def checkpoint(cache):
    path = cache / "ESM2_BindPred.cbm"
    if not path.exists():
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            download = Path(tmp) / path.name
            with urlopen(MODEL_URL, timeout=60) as source, download.open("wb") as target:
                shutil.copyfileobj(source, target)
            if digest(download) != MODEL_SHA256:
                raise ValueError("Downloaded BindPred checkpoint checksum mismatch")
            download.replace(path)
    if digest(path) != MODEL_SHA256:
        raise ValueError(f"BindPred checkpoint checksum mismatch: {path}")
    return path


def validate_reference(output, extract, model, np):
    fixture = json.loads(REFERENCE.read_text(encoding="utf-8"))
    report = {"pdb_id": fixture["pdb_id"], "status": "failed", "comparisons": {}}
    try:
        fresh = []
        published = []
        for partner in ("ligand", "receptor"):
            actual = extract(fixture[f"{partner}_sequence"])
            expected = np.asarray(fixture[f"{partner}_embedding"], dtype=np.float64)
            np.save(output / f"reference_{partner}_embedding.npy", actual, allow_pickle=False)
            report["comparisons"][partner] = {
                "passed": bool(np.allclose(actual, expected, atol=1e-5, rtol=1e-4)),
                "max_absolute_error": float(np.max(np.abs(actual - expected))),
            }
            fresh.append(actual)
            published.append(expected)
        baseline = float(model.predict(np.concatenate(published)[None, :])[0])
        actual = float(model.predict(np.concatenate(fresh)[None, :])[0])
        report.update(published_prediction=baseline, extracted_prediction=actual)
        np.testing.assert_allclose(baseline, fixture["expected_log10_kd_M"], atol=1e-10, rtol=0)
        if not all(item["passed"] for item in report["comparisons"].values()):
            raise ValueError("Extracted embeddings differ from the published vectors")
        np.testing.assert_allclose(actual, baseline, atol=1e-6, rtol=0)
        report["status"] = "passed"
    except Exception as error:
        report["error"] = str(error)
        raise
    finally:
        write_json(output / "reference_validation.json", report)


def rank_rows(rows, predictions):
    values = [float(value) for value in predictions]
    if len(values) != len(rows) or not all(map(math.isfinite, values)):
        raise ValueError("Unexpected prediction count or nonfinite prediction")
    natural = next((value for row, value in zip(rows, values)
                    if row["candidate_id"] == "natural_control"), None)
    ordered = sorted(zip(values, rows), key=lambda item: (item[0], item[1]["candidate_id"]))
    ranked = []
    previous = None
    for index, (value, row) in enumerate(ordered, 1):
        if value != previous:
            rank = index
        kd = 10.0 ** (value + 9)
        if not math.isfinite(kd) or kd <= 0:
            raise ValueError("Predicted Kd must be finite and positive")
        ranked.append({**row, "predicted_log10_kd_M": value, "predicted_kd_nM": kd,
                       "delta_log10_kd_vs_natural": None if natural is None else value - natural,
                       "affinity_rank": rank})
        previous = value
    return ranked


def plot_affinity_overview(output, ranked):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    candidates = [row for row in ranked if row["role"] == "candidate"]
    controls_by_kd = {}
    for row in ranked:
        if row["role"] == "control":
            controls_by_kd.setdefault(row["predicted_kd_nM"], []).append(row["candidate_id"])

    fig, axis = plt.subplots(figsize=(11.5, 6.4), layout="constrained", facecolor="white")
    values = [row["predicted_kd_nM"] for row in candidates]
    axis.scatter(range(1, len(candidates) + 1), values, s=16, color="#2879B0",
                 linewidths=0, label=f"Candidate sequences (n = {len(candidates):,})", zorder=3)
    control_colors = ("#A65213", "#674389", "#237361", "#8B3546")
    control_dashes = ("--", (0, (6, 2, 1, 2)), (0, (2, 2)), (0, (6, 3)))
    for index, (kd, names) in enumerate(controls_by_kd.items()):
        label = " + ".join(name.replace("_", " ") for name in names)
        axis.axhline(kd, color=control_colors[index % len(control_colors)],
                    linestyle=control_dashes[index % len(control_dashes)], linewidth=1.8,
                    label=f"{label} ({kd:.3g} nM)", zorder=2)

    best = candidates[0]["candidate_id"]
    axis.scatter([1], [values[0]], color="#163C58", s=52, zorder=4)
    axis.annotate(f"{best}\n{values[0]:.3g} nM", xy=(1, values[0]),
                  xytext=(0.085, 0.19), textcoords="axes fraction", color="#163C58",
                  fontsize=10, arrowprops={"arrowstyle": "-", "color": "#163C58"}, zorder=5)
    axis.set_xlabel("Candidate order (strongest to weakest predicted affinity)")
    axis.set_ylabel("Predicted Kd (nM)")
    axis.margins(x=0.02, y=0.08)
    axis.set_ylim(bottom=max(0, axis.get_ylim()[0]))
    if len(candidates) <= 6:
        axis.set_xticks(range(1, len(candidates) + 1))
    else:
        axis.xaxis.set_major_locator(MaxNLocator(nbins=8, integer=True))
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", color="#E3E9EF")
    axis.set_axisbelow(True)
    axis.legend(loc="lower left", bbox_to_anchor=(0, 1.015), borderaxespad=0, frameon=False)
    fig.suptitle("BindPred-predicted binding affinity", color="#17324D", fontsize=20, weight="bold")
    for extension in ("png", "pdf"):
        fig.savefig(output / f"ranked_affinity_overview.{extension}", dpi=300)
    plt.close(fig)


def report_results(output, ranked, sites=(), site_source=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from sequence_report import REPORT_NAME, write_sequence_report
    from site_distributions import write_site_plots

    top = [row for row in ranked if row["role"] == "candidate"][:20]
    score_columns = ("affinity_rank", "candidate_id", "predicted_log10_kd_M",
                     "predicted_kd_nM", "delta_log10_kd_vs_natural")
    natural = next((row for row in ranked if row["candidate_id"] == "natural_control"), None)
    if natural is None:
        score_columns = score_columns[:-1]
    write_rows(output / "predictions_ranked.csv", ranked,
               (*COLUMNS, "role", *[key for key in score_columns if key != "candidate_id"]))
    write_rows(output / "top_candidates.csv", top, score_columns)
    plot_affinity_overview(output, ranked)
    write_sequence_report(output / REPORT_NAME, ranked)
    write_site_plots(output, ranked, sites, site_source)

    for start in range(0, len(ranked), 40):
        page = ranked[start:start + 40]
        fig, axis = plt.subplots(figsize=(10, max(3, len(page) * 0.28)))
        for index, row in enumerate(page):
            color = "#2A6F97" if row["role"] == "candidate" else "#D17A22"
            axis.barh(index, row["predicted_kd_nM"], color=color)
        axis.set_yticks(range(len(page)), [row["candidate_id"] for row in page])
        axis.invert_yaxis()
        axis.set_xscale("log")
        axis.set_xlabel("Predicted Kd (nM)")
        if natural:
            axis.axvline(natural["predicted_kd_nM"], color="black", linestyle="--", label="Natural control")
            axis.legend()
        fig.tight_layout()
        fig.savefig(output / f"affinity_bars_{start // 40 + 1:02d}.png", dpi=300)
        plt.close(fig)

    if natural:
        control_value = natural["predicted_log10_kd_M"]
        candidates = [row["predicted_log10_kd_M"] for row in ranked if row["role"] == "candidate"]
        bounds = [min(control_value, *candidates) - 0.25, max(control_value, *candidates) + 0.25]
        fig, axis = plt.subplots(figsize=(7, 6))
        axis.scatter([control_value] * len(candidates), candidates, alpha=0.6)
        axis.plot(bounds, bounds, "--", color="black", label="Equal to natural control")
        axis.set(xlim=bounds, ylim=bounds, xlabel="Natural control predicted log10(Kd / M)",
                 ylabel="Candidate predicted log10(Kd / M)")
        axis.legend()
        fig.tight_layout()
        fig.savefig(output / "candidate_vs_natural.png", dpi=300)
        plt.close(fig)

    headers = ["Rank", "Candidate", "log10(Kd / M)", "Kd (nM)", "Delta vs natural"]
    table = [[f"{row[key]:.4g}" if isinstance(row[key], float) else row[key]
              for key in score_columns] for row in top]
    fig, axis = plt.subplots(figsize=(12, max(2, len(top) * 0.35 + 1)))
    axis.axis("off")
    artist = axis.table(cellText=table, colLabels=headers[:len(score_columns)], loc="center")
    artist.auto_set_font_size(False)
    artist.set_fontsize(9)
    artist.scale(1, 1.5)
    fig.tight_layout()
    fig.savefig(output / "ranked_table.png", dpi=300)
    plt.close(fig)


def embed_cached(sequence, folder, extract, np):
    path = folder / f"{sha256(sequence.encode()).hexdigest()}.npy"
    if not path.exists():
        vector = extract(sequence)
        with tempfile.NamedTemporaryFile(dir=folder, delete=False) as temporary:
            temporary_path = Path(temporary.name)
        try:
            with temporary_path.open("wb") as handle:
                np.save(handle, vector, allow_pickle=False)
            temporary_path.replace(path)
        finally:
            temporary_path.unlink(missing_ok=True)
    vector = np.load(path, allow_pickle=False)
    if vector.dtype != np.float32 or vector.shape != (1280,) or not np.isfinite(vector).all():
        raise ValueError(f"Invalid cached embedding: {path}")
    return vector


def score(args, rows, sites, site_source):
    import esm
    import numpy as np
    import torch
    from catboost import CatBoostRegressor

    versions = {name: version(name) for name in ("torch", "fair-esm", "catboost", "numpy", "matplotlib")}
    if versions["fair-esm"] != "2.0.0" or versions["catboost"] != "1.2.8":
        raise ValueError("Install fair-esm==2.0.0 and catboost==1.2.8")
    if not torch.cuda.is_available():
        raise ValueError("CUDA is required for ESM-2. Select a T4 GPU runtime")
    torch.manual_seed(42)
    np.random.seed(42)
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    torch.backends.cudnn.benchmark = False

    cache, output = args.cache_dir.resolve(), args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    write_rows(output / "input.csv", rows, (*COLUMNS, "role"))
    cache.mkdir(parents=True, exist_ok=True)
    model = CatBoostRegressor(task_type="CPU")
    model.load_model(str(checkpoint(cache)), format="cbm")
    if len(model.feature_names_) != 2560:
        raise ValueError("BindPred checkpoint must expect 2560 features")
    torch.hub.set_dir(str(cache / "torch_hub"))
    network, alphabet = esm.pretrained.esm2_t33_650M_UR50D()
    network = network.eval().float().cuda()
    convert = alphabet.get_batch_converter()

    def extract(sequence):
        _, _, tokens = convert([("protein", sequence)])
        if tokens.shape != (1, len(sequence) + 2):
            raise ValueError("Unexpected ESM tokenization")
        with torch.inference_mode(), torch.autocast(device_type="cuda", enabled=False):
            representations = network(tokens.cuda(), repr_layers=[33], return_contacts=False)
            residues = representations["representations"][33][0, 1:len(sequence) + 1].cpu()
            vector = residues.mean(0).numpy().copy()
        if vector.shape != (1280,) or vector.dtype != np.float32 or not np.isfinite(vector).all():
            raise ValueError("Invalid ESM-2 embedding")
        return vector

    installed = cache / "torch_hub" / "checkpoints"
    hashes = {path.name: digest(path) for path in sorted(installed.glob(f"{ESM_MODEL}*.pt"))}
    if f"{ESM_MODEL}.pt" not in hashes:
        raise ValueError("ESM checkpoint file missing from the model cache")
    settings = {
        "python": platform.python_version(), "versions": versions,
        "gpu": torch.cuda.get_device_name(0), "cuda": torch.version.cuda,
        "esm_model": ESM_MODEL, "esm_sha256": hashes, "layer": 33,
        "seed": 42, "batch_size": 1, "pooling": "CPU mean of residue tokens excluding BOS/EOS",
        "precision": "float32, no autocast or TF32", "feature_order": ["ligand", "receptor"],
        "catboost_device": "CPU", "bindpred_revision": REVISION, "bindpred_sha256": MODEL_SHA256,
        "script_sha256": digest(Path(__file__)), "reference_sha256": digest(REFERENCE),
    }
    write_json(output / "run_settings.json", {
        **settings, "input_sha256": digest(output / "input.csv"),
        "mutation_sites": sites, "mutation_site_source": site_source,
    })
    validate_reference(output, extract, model, np)

    key = sha256(json.dumps(settings, sort_keys=True).encode()).hexdigest()
    embeddings = cache / "embeddings" / key
    embeddings.mkdir(parents=True, exist_ok=True)
    vectors = {}
    for row in rows:
        for column in ("ligand_sequence", "receptor_sequence"):
            sequence = row[column]
            if sequence not in vectors:
                vectors[sequence] = embed_cached(sequence, embeddings, extract, np)
    features = np.stack([np.concatenate((vectors[row["ligand_sequence"]],
                                         vectors[row["receptor_sequence"]])) for row in rows])
    np.save(output / "features.npy", features, allow_pickle=False)
    ranked = rank_rows(rows, model.predict(features))
    report_results(output, ranked, sites, site_source)
    counts = {"candidates": sum(row["role"] == "candidate" for row in rows),
              "controls": sum(row["role"] == "control" for row in rows)}
    write_json(output / "COMPLETED.json", counts)
    print(json.dumps(counts), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="ProteinMPNN bindpred_input.csv")
    parser.add_argument("output", type=Path, help="new results directory")
    parser.add_argument("--cache-dir", type=Path, required=True, help="persistent checkpoint and embedding cache")
    parser.add_argument("--controls", type=Path, help="separate CSV of matched controls")
    site_source = parser.add_mutually_exclusive_group()
    site_source.add_argument("--residue-mapping", type=Path, help="ProteinMPNN residue_mapping.csv")
    site_source.add_argument("--mutation-site", type=int, action="append",
                             help="1-based receptor sequence position, repeat for each site")
    args = parser.parse_args()
    try:
        rows = load_inputs(args.input, args.controls)
        from site_distributions import resolve_sites

        mapping = args.residue_mapping
        sibling = args.input.with_name("residue_mapping.csv")
        if mapping is None and args.mutation_site is None and args.input.name == "bindpred_input.csv" and sibling.is_file():
            mapping = sibling
        sites, source = resolve_sites(rows, args.mutation_site, mapping)
        score(args, rows, sites, source)
    except (OSError, ValueError, RuntimeError, ImportError, AssertionError) as error:
        parser.exit(1, f"BindPred: {error}\n")


if __name__ == "__main__":
    main()
