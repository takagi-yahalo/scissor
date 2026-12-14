# Reporting checklist

## Common

- Research question and workflow path (SCISSORS only, Scissor only, combined, optional deconvolution).
- Whether the primary Scissor analysis uses the source object or the post-SCISSORS object.
- Organism, tissue/compartment, assay and platform.
- Sample/donor manifest, cohort roles, overlap report, exclusions.
- Input hashes, gene-ID mapping, software versions, Git commit hashes, `sessionInfo()`, seeds.

## SCISSORS

- Broad clustering parameters and biological rationale for reclustering targets.
- Per-cell and per-cluster silhouette distributions.
- Reclustering grids and selected combination/score. If upstream does not
  return a full candidate grid, write `unavailable` and state that it was not
  reconstructed.
- Cutoff eligibility, unconstrained versus eligible best, tie status, and basis
  for the selected tied parameter combination.
- Subcluster sizes and per-donor distributions.
- Conventional markers and SCISSORS-specific markers.
- Donor pseudobulk marker support and the prespecified signature rule/tier.
- Stability across nearby settings/seeds.
- Per-run ARI/NMI, per-state/run Jaccard with missing-state failure handling,
  and donor representation for each state.

## Scissor

- Bulk and single-cell dimensions, common-gene count, correlation diagnostics.
- Phenotype coding and model family.
- Alpha sequence, every attempted alpha with reported selected fraction,
  selected alpha, lambda, `cutoff` value/meaning, final selected-cell fraction,
  and whether the cutoff was reached.
- Exact selected cell IDs and coefficients as returned by package.
- Reliability-test statistic, `k`, `n`, empirical p, `1/n` resolution, folds,
  source-level seeds, and the fact that folds are sample-level unless a reviewed
  grouped adapter was used.
- Sample-to-donor mapping and repeated-donor block/custom-CV status.
- Whether the run is confirmatory or explicitly exploratory sample-level CV.
- Bulk expression scale, normalization method, platform, tissue/compartment,
  and Seurat compatibility adapter parameters.
- Exact barcode/network/expression/coefficient alignment report.
- Which output fields are native and which are wrapper-derived.
- `evaluate.cell()` outputs if used, including formatted percentage columns,
  global correlation-test FDR behavior, bootstrap settings, NA/empty-bootstrap
  handling, and timeout/retry status.
- Whether the Seurat-object or matrix route was used. For the matrix route,
  state explicitly that the audited source lacks an explicit `NormalizeData()`
  call and is not assumed equivalent to the object route.
- State clearly that Scissor outputs associations, not causality.

## Integration

- Barcode matching audit.
- State × Scissor label counts/proportions.
- Cell-level enrichment as descriptive only unless donor-aware analysis supports inference.
- Donor-level summaries and multiple-testing correction.
- Donor-level test method, number of donors per group/state, and FDR.

## Deconvolution

- Reference cell type/state labels and feature-selection rule.
- Held-out-donor simulated-mixture performance.
- LODO state-level Pearson/Spearman, RMSE, MAE, bias, and truth range.
- Expected-state prediction coverage, missing-state count, and donor/state
  completeness denominators.
- Separate Discovery-LODO and Deconvolution-LODO results; never pool them.
- Discovery LODO is conditional unless a full per-fold preprocessing rebuild is
  documented.
- Method, input type, platform compatibility and settings.
- Relative versus absolute output definition.
- Method-specific quality/uncertainty metadata.
- No claim of directly observed cell counts.

## Validation and claims

- Freeze date/version for the signature and analysis plan.
- Independent donor/sample overlap report.
- Validation outcomes not used for discovery/tuning.
- Effect sizes, confidence intervals, p-values and multiple-testing correction.
- Separate discovery, internal robustness, independent replication and mechanistic hypotheses.
- Record the automated evidence labels and claim ceiling.

## Reproducibility package

- `provenance/run_lock.json` with input and skill-file hashes.
- `provenance/output_hashes.json` for stage outputs used in claims and figures.
- `provenance/evidence_levels.tsv` and `.json` with E1–E5 flags per state.
- `stage_configs/` with exact adapter paths and hashes.
- R logs and `sessionInfo()`.
- Manifest hash recorded in every stage metadata file.
- Explicit list of skipped donors/states and gate failures.
- Figure manifest with source hashes, analysis unit, `n`, caption, generation
  script hash, rendered files, and visual-review status.
- Table manifest with source hashes and reproducible TSV/LaTeX generation.
