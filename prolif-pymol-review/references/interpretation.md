# Optional BindPred cohort interpretation

Run this stage after the PyMOL session has been generated and the researcher chooses **Yes**. Use BindPred's complete `predictions_ranked.csv`, including its control rows, and the ProLIF session's companion contact summaries. The ranked table defines coverage. Carry forward exactly one researcher-selected PDB per ID from the verified model mapping. Use whole-interface ProLIF output, with no site filter. If there are multiple completed sessions, pass each companion separately.

When a companion summary lacks IDs, use the verified upstream model mapping and the companion's group, source name, and SHA-256 to fill `candidate_id` on a working copy. Preserve the original records and counts. Never infer which ID belongs to identical sequence pairs. The plotter verifies both chain sequences against BindPred and rejects duplicate model assignments, unknown IDs, and mismatched sequences.

When only part of the BindPred cohort has structures or whole-interface counts, show the missing entries in both diagrams. Tell the researcher which IDs still need modeling or ProLIF and how many rows are covered. Update the analysis with their verified results when available.

```sh
python -m pip install matplotlib numpy
python scripts/interpret.py predictions_ranked.csv --contacts contacts.contacts.json --out cohort_interpretation
```

## Deliverables

1. **`whole_interface_ranked_heatmap.pdf`** shows all candidates from lowest to highest unrounded predicted Kd. Exact ties are ordered by ID. Up to four panels of 25 candidates per page keep rows legible. Controls repeat above the candidates with a common color scale throughout. Gray cells with dashes indicate unavailable results.
2. **`whole_interface_contact_distributions.pdf` and `.png`** show the distribution of whole-interface residue-pair counts for each of the nine interaction categories. The full candidate cohort is filled, the highest-ranked 100 candidates form an outlined subset (all candidates when fewer than 100), and controls appear as dashed references where measured. Each cohort uses its full BindPred denominator and has an `NA` bin for unavailable contact data. Identical control counts share a reference line.
3. **`interpretation.md`** is written by the agent. Read both diagrams, `cohort_contacts.csv` and `interpretation_evidence.json` before writing it. Give the coverage denominators and unavailable IDs, the strongest supported patterns in the ranked heatmap, and quantitative differences between the full cohort, its top subset, and measured controls. Use measured denominators for comparisons conditional on available models and say when missingness can affect the comparison. If a confidence record is available for the exact selected models, address relevant flags and keep those rows visible. Explain important exceptions and report when the data do not support an interpretation.

One recorded count is one receptor–ligand residue pair assigned that interaction category. A pair can appear in multiple categories. Higher contact counts alone do not demonstrate greater affinity, and BindPred's rank is a prediction. These charts summarize counts by category. Claims about which specific contacts were gained or lost require the underlying residue-pair identities and verified mappings.
