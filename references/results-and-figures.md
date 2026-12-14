# Results and figure contract

Figures are downstream artifacts, never a separate opportunity to reinterpret
the data. Every plotted value must resolve to a recorded file and hash.

## Result layout

```text
run/
  provenance/
    run_lock.json
    evidence_assessment.json
    api_audit/
  stages/
    00_reference/
    01_scissors/
    02_scissor/
    03_integration/
    04_deconvolution/
    05_validation/
  figures/
    specs/
    source_manifest.json
    figure_manifest.json
    latex_includes.tex
    render_review.json
```

Each stage metadata file records:

- `analysis_id`, stage, status, start/end timestamps;
- manifest, config, script, input, and output hashes;
- installed package versions and source commit;
- requested and implementation-level seeds;
- row/barcode counts and identity checks;
- warnings, failures, and evidence tier.

## Core tables

| Table | Required content |
|---|---|
| `cohort_audit.tsv` | cohort role, samples, donors, overlaps, exclusions |
| `silhouette_cells.tsv` | cell_id, broad_cluster, silhouette |
| `silhouette_clusters.tsv` | cluster, n_cells, mean/median silhouette |
| `scissors_grid_audit.tsv` | candidate cluster, k, resolution, score, cutoff eligibility, unconstrained/eligible best, tie rank |
| `fine_states.csv` | cell_id, broad_cluster, cell_type, scissors_state, donor_id |
| `scissors_embeddings.tsv` | cell_id, embedding_1/2, broad/fine state, donor |
| `stability_summary.csv` | run, seed/grid, ARI, NMI, state Jaccard summaries |
| `state_jaccard.csv` | per-run/per-state Jaccard including missing-state failures |
| `state_stability.csv` | per-state median/IQR, run fraction, and stability decision |
| `donor_marker_pseudobulk.tsv` | donor-level state-vs-other marker summaries |
| `state_marker_annotation.tsv` | explicit candidate/donor-supported marker rule |
| `discovery_lodo/fold_summary.tsv` | held-out donor, training/held-out counts, rerun states, coverage, and signature recovery |
| `discovery_lodo/signature_recovery.tsv` | baseline-state to fold-state gene Jaccard with global matching |
| `discovery_lodo/heldout_state_assignments.tsv` | signed score, top1/top2 margin, and abstention status |
| `scissor_cell_labels.csv` | cell_id, coefficient, Scissor label |
| `scissor_alpha_trace.tsv` | alpha, selected fraction, selected count, gate result |
| `reliability_test.json` | statistic, k, n, p, folds, source seed, pass/fail |
| `state_scissor_counts.tsv` | state × label counts and within-state proportions |
| `donor_state_summary.tsv` | donor × state × label counts/fractions |
| `donor_stats.tsv` | effect, CI, p, FDR, donor n, method |
| `lodo_predictions.tsv` | deconvolution donor, mixture, expected state, truth, prediction, and prediction status |
| `lodo_metrics.tsv` | per-state correlation, RMSE, MAE, bias, n, and prediction coverage |
| `lodo_state_coverage.tsv` | complete donor × expected-state prediction/coverage grid |
| `validation_association.tsv` | state, effect, CI, p, FDR, analysis unit, n/events |

## Figure plan

Use `assets/figure_plan.example.json` as a starting point. Main figures should
answer one claim each:

1. study design, cohort separation, frozen decisions, and evidence tiers;
2. SCISSORS silhouette distributions, selected cluster mean, grid/stability;
3. fine-state embedding with Scissor+/− overlay and donor representation;
4. state × Scissor composition and donor-level selected fractions;
5. LODO true-vs-predicted state fractions and per-state error;
6. external validation forest plot.

The runner also writes `provenance/evidence_levels.tsv` with E1–E5 flags for
each candidate state. E1 is candidate discovery, E2 is internal stability plus
donor support, E3 is independent single-cell replication, E4 is independent bulk
deconvolution/validation, and E5 is orthogonal spatial/protein/functional
evidence. This table is an audit/reporting aid; it does not automatically
confirm a new cell type.

Supplementary figures hold all tested parameter grids, alpha traces, robustness
reruns, full donor counts, method comparisons, and sensitivity analyses.

## Plotting rules

- Use vector PDF and/or SVG; PNG is only a review fallback.
- One script per figure and one shared style module.
- Read values from the files listed above; no hard-coded biological outcomes.
- Report the analysis unit and `n` in each panel or caption.
- Separate internal fit, internal robustness, independent single-cell,
  external bulk, and orthogonal evidence visually.
- Use colorblind-safe palettes and redundant shape/line-style encoding.
- Do not use titles inside the figure; captions belong in LaTeX.
- Keep labels readable at final column width.
- Preserve excluded/flagged observations visibly or remove them consistently
  from both plots and summaries.
- A figure that overclaims is wrong even if it renders cleanly.

## Figure manifest

For each figure record:

```json
{
  "id": "fig2_scissors",
  "path_pdf": "...",
  "path_svg": "...",
  "caption": "...",
  "sources": [
    {"path": "...", "sha256": "..."}
  ],
  "analysis_unit": "cell or donor",
  "n": {},
  "script": "scripts/make_paper_figures.R",
  "script_sha256": "...",
  "render_review": "passed | needs_review",
  "claim_ids": ["C1"]
}
```

Generate `latex_includes.tex` from the same manifest. Rendering must be followed
by inspection of the rendered output for clipping, overlap, unreadable text, and
caption–data mismatch. The include file uses basenames relative to the figure
directory rather than embedding machine-specific absolute paths.

`make_paper_tables.py` generates source-traced TSV and LaTeX tables for the
cohort, SCISSORS grid, Scissor alpha trace, donor tests, LODO, and external
validation. Tables must not be manually transcribed from console output.
