# BindPred scoring protocol

Use a CUDA-enabled PyTorch environment with Python 3.10–3.13. A Colab T4 is the reference GPU. Keep the working PyTorch/CUDA stack and install the inference dependencies.

```bash
python -m pip install fair-esm==2.0.0 catboost==1.2.8 matplotlib
python scripts/run.py bindpred_input.csv bindpred_results --cache-dir bindpred_cache
```

Run the command from the skill directory or use the full path to `scripts/run.py`. Use researcher-selected persistent paths for results and cache on hosted runtimes. Pass `--controls controls.csv` to score additional control rows. Both CSVs require `candidate_id,receptor_sequence,ligand_sequence`. Supply uppercase canonical sequences of 1–1022 residues and unique IDs across inputs. Candidate pairs must be unique. Identical pairs across candidate and control rows or between controls are allowed. Use `natural_control` as the ID in the controls CSV to enable deltas and comparison plots. Supply the actual matched constructs and ligand sequences for the intended comparison.

BindPred reads the matching ProteinMPNN `residue_mapping.csv` beside `bindpred_input.csv`, or accepts it through `--residue-mapping`. That file supplies the approved mutation sites, original PDB labels, and reference identities. For standalone inputs, use repeatable 1-based positions such as `--mutation-site 16 --mutation-site 18`. Without a mapping or positions, the skill labels shared-length variable positions as inferred, using a same-length natural control when available. It skips the figures if there are no identified sites. A specified site must be present in every candidate.

### Show the overview on completion

In Colab or Jupyter, run this cell in place of the scoring command above. Set the paths for the current run and append `--controls` with its CSV path if using controls.

```python
from pathlib import Path
import subprocess
import sys

from IPython.display import Image, display

runner = Path("scripts/run.py")
input_csv = Path("bindpred_input.csv")
results = Path("bindpred_results")
cache = Path("bindpred_cache")

command = [sys.executable, str(runner), str(input_csv), str(results), "--cache-dir", str(cache)]
subprocess.run(command, check=True)
display(Image(filename=str(results / "ranked_affinity_overview.png")))
```

## Inference settings

- Use the general `ESM2_BindPred.cbm` at revision `89a595d1c161a95783d904f5c5b3cce565e52848`, with SHA-256 verification and CatBoost 1.2.8 inference on CPU.
- Use fair-esm 2.0.0 and `esm2_t33_650M_UR50D` on CUDA in eval mode, seed 42, float32, with autocast, TF32, and cuDNN benchmarking disabled. Process one sequence per forward pass.
- Move layer-33 residue representations to CPU and take the mean over residue tokens, excluding BOS and EOS. Preserve full sequence length. Concatenate the 1,280 ligand features first and the 1,280 receptor features second.
- Verify fresh embeddings for the published 1A22 row against [the reference vectors](1a22.json) with absolute tolerance `1e-5` and relative tolerance `1e-4`. Check the CatBoost prediction from the published vectors against the recorded fixture within `1e-10`, then check the prediction from the fresh vectors within `1e-6` of the published-vector prediction. The fixture prediction is a regression value computed from the checkpoint and published vectors.
- Convert the predicted log10(Kd/M) to nM as `10 ** (value + 9)`. Rank by ascending unrounded prediction with shared minimum ranks for exact ties and alphabetical ID display order within ties. Controls participate in the full ranking. The top table lists up to 20 candidates and keeps their full-table ranks. When supplied, `natural_control` gives the delta as predicted log10(Kd/M) minus its own prediction.

## Saved files

- `ranked_affinity_overview.png` and `ranked_affinity_overview.pdf` show one dot per candidate, ordered by increasing predicted Kd on a linear nM scale. The first candidate is labeled with its ID and value, using the table's alphabetical order to resolve exact ties. Supplied controls appear as dashed horizontal lines and share a labeled line when their plotted values are identical.
- `ranked_receptor_sequences.pdf` shows all scored receptors, including supplied controls, sorted by increasing unrounded predicted Kd with an alphabetical ID order for ties. Each sequence row shows its Kd in nM at the right. Groups contain up to 20 entries, and long sequences continue in windows of up to 100 residue positions. Gray dots indicate positions with a single observed amino acid across the input. Variable positions are colored by residue identity and have a biochemical-group table. Position labels are 1-based sequence indices. Shared indices may lose biological correspondence for inputs with insertions or deletions.
- `mutation_site_distributions/` contains one PNG per identified site. Each figure plots every scored candidate by amino-acid identity on the left and biochemical group on the right. Dark bars mark medians and outlined dots mark the top 20 candidates overall, or the entire cohort for fewer than 20. Category labels show total and top-subset counts. A supplied natural control appears as a dashed reference. Grouped Kd values describe complete receptor–ligand pairs and cannot isolate a site's contribution.
- `predictions_ranked.csv`, `top_candidates.csv`, `ranked_table.png`, and paginated `affinity_bars_*.png` with 40 rows per page on a log nM axis.
- `candidate_vs_natural.png` when a natural control is supplied. The x coordinate is the same control prediction for every candidate.
- `input.csv`, `features.npy` (rows in saved input order), `run_settings.json`, and `reference_validation.json`. A successful run writes `COMPLETED.json`. Choose a new output directory on retry and reuse the cache to retain completed embeddings. The cache key includes checkpoint hashes and extraction settings, software, and hardware.

The original cohort included matched controls and construct-specific sequences. This skill accepts the deduplicated ProteinMPNN CSV as-is and takes matched controls as separate, optional inputs. Compare predicted affinities within the intended cohort and use measured affinities for experimental claims.

To recreate the sequence PDF from an existing ranked CSV, run `python scripts/sequence_report.py predictions_ranked.csv ranked_receptor_sequences.pdf`.

[BindPred paper](https://doi.org/10.1093/bioinformatics/btag309) · [Pinned model and published reference data](https://huggingface.co/hbp5181/BindPred/tree/89a595d1c161a95783d904f5c5b3cce565e52848) · [ESM extraction reference](https://github.com/facebookresearch/esm/blob/main/scripts/extract.py)
