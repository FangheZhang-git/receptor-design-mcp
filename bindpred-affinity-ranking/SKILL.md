---
name: bindpred-affinity-ranking
description: Rank deduplicated ProteinMPNN receptor–ligand sequence pairs by predicted affinity using the general BindPred checkpoint. Use with ProteinMPNN's bindpred_input.csv and optional matched controls.
---

# BindPred affinity ranking

1. Use ProteinMPNN's `bindpred_input.csv` directly. Keep `unique_sequences_with_links.json` beside the ProteinMPNN results to trace ranked IDs back to their proposals and backbones. Accept an optional separate CSV of researcher-supplied control sequence pairs.
2. Before running, state the candidate and control counts, ligand-first feature order, layer-33 residue mean, predicted Kd units, and ascending ranking. Use the T4 GPU setup and commands in [the protocol](references/protocol.md).
3. Run [the scorer](scripts/run.py). In Colab or Jupyter, use the protocol's run-and-display cell so the main chart appears under the cell when scoring succeeds. The scorer checks a public reference pair against the authors’ embeddings and the saved checkpoint prediction before scoring the cohort. If the reference check fails, inspect the diagnostic and keep the scoring settings and tolerances intact.
4. After a successful run, show `ranked_affinity_overview.png` inline as the first item in the completion response. Use a direct link to the PNG first if inline display is unavailable. Follow it with links to the overview PDF and `ranked_receptor_sequences.pdf`, then the supporting results, including `predictions_ranked.csv` and `top_candidates.csv`. The sequence PDF shows every scored receptor from strongest to weakest predicted affinity with Kd on the right. The overview shows the full candidate cohort in one chart, with supplied controls as horizontal references. Report controls separately when discussing the top candidates. Interpret lower predicted Kd as stronger predicted affinity and use the ranking for computational prioritization.
5. For complex prediction, hand the selected rows from `predictions_ranked.csv`, including their sequences and any selected controls, to [AlphaFold-Multimer](../alphafold-multimer/SKILL.md).

Include `mutation_site_distributions/` in the completion results. Use the matching ProteinMPNN residue mapping when available and report which sites were plotted. Each site gets one two-panel PNG. For standalone inputs, follow the protocol for explicit or inferred positions.
