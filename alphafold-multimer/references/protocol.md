# Sequence-to-complex prediction

Use a working self-hosted Linux/NVIDIA Docker installation of official AlphaFold2 with the Multimer v3 parameters and sequence/template databases. The local runner has no submission quota. Throughput depends on GPU, CPU, storage, database search and scheduler resources. Record the AlphaFold revision, image ID, model and database versions, exact launcher arguments, and any logged seed information with the run.

## Prepare sequence inputs

Create a CSV of the desired pairs, one row per target. The full BindPred CSV contains the sequences and can be subset by candidate ID. Keep any matched controls selected by the researcher, even when a control has the same sequence pair as another entry. Keep the controls and candidates under the same prediction settings.

```bash
python /path/to/skill/scripts/run.py prepare selected_pairs.csv af_multimer_run
```

This writes `inputs.csv` and one FASTA per pair under `fastas/`. Each FASTA contains ligand first and receptor second. The summary verifies chain A is the ligand and chain B is the receptor.

## Run AlphaFold

Use the upstream launcher from the AlphaFold checkout. Set `RUN_DIR` and `AF_DATA_DIR` to absolute paths, and set `MAX_TEMPLATE_DATE` to the chosen ISO date. Use the same template date across the cohort and a benchmark-appropriate cutoff for historical comparisons.

```bash
for fasta in "$RUN_DIR"/fastas/*.fasta; do
  python docker/run_docker.py \
    --fasta_paths="$fasta" \
    --output_dir="$RUN_DIR/models" \
    --data_dir="$AF_DATA_DIR" \
    --max_template_date="$MAX_TEMPLATE_DATE" \
    --model_preset=multimer \
    --db_preset=full_dbs \
    --num_multimer_predictions_per_model=5 \
    --models_to_relax=best || break
done
```

The defaults here use five samples for each of the five parameter sets, for 25 models per pair. Change the samples per parameter set only with an explicit budget and use the same value for confidence collection. These are upstream defaults, with no claim of exact historical run parity. When recovering from interruption, run the command for unfinished targets in a separate output location or after preserving their partial folders. Keep complete target directories intact.

## Collect and review

With NumPy available, run the helper against the trusted results produced by your own local AlphaFold execution. Native `result_*.pkl` files use Python pickle. Load only outputs you generated in the trusted run directory.

```bash
python /path/to/skill/scripts/run.py summarize af_multimer_run
```

- `models/<candidate_id>/ranked_0.pdb` is the upstream highest-confidence prediction. Keep all `ranked_*.pdb`, `ranking_debug.json`, and `result_*.pkl` files. The runner can also emit mmCIF.
- `confidence.csv` records model names and PDB paths, upstream confidence order, ipTM, pTM, mean pLDDT for each chain, and mean PAE in both directions across chains. If sampling was changed, supply the same `--predictions-per-model` value to the helper.
- `incomplete_targets.csv` records any targets that could not be verified. Resolve or report those entries before calling a cohort complete.
- Inspect individual pLDDT values at the interface and the two off-diagonal PAE blocks in the native output. Whole-chain and cross-chain means can hide local features. Inspect ipTM for the interface and pTM for the overall fold. AlphaFold ranks Multimer models by `0.8 × ipTM + 0.2 × pTM`. Compare alternative poses as needed and leave the final selection to researcher review.

[Official AlphaFold installation and outputs](https://github.com/google-deepmind/alphafold) · [Official Multimer confidence implementation](https://github.com/google-deepmind/alphafold/blob/main/alphafold/model/model.py)
