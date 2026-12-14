# Executable workflow

## Scope

This bundle supports four primary branches:

- `SCISSORS-only`: refine heterogeneous or poorly resolved broad clusters.
- `Scissor-only`: associate cells with a sample-level bulk phenotype.
- `combined_parallel`: run SCISSORS and Scissor independently on prespecified reference cells, then join by exact barcode.
- `combined_conditional`: run Scissor on the SCISSORS-derived object as a clearly labelled secondary analysis.

Deconvolution, leave-one-donor-out simulation, and external validation are optional stages selected in the manifest.

## Runtime prerequisites

Use Python 3.10 or newer for the orchestration layer. Use a pinned R environment containing:

- `jsonlite`, `Seurat`, `SeuratObject`, `survival`, `Matrix`, `preprocessCore`, `cluster`;
- `SCISSORS` from `jr-leary7/SCISSORS`;
- `Scissor` from `sunduanchen/Scissor`;
- `BayesPrism` from `Danko-Lab/BayesPrism/BayesPrism`.

Run:

```powershell
python scripts/pipeline_guard.py doctor --manifest analysis_manifest.json
```

The skill does not install or upgrade packages. Record installed package versions and source commits.

## Manifest

Generate a template:

```powershell
python scripts/pipeline_guard.py init --output analysis_manifest.json --analysis-id my-study
```

Required role-specific fields include:

- `inputs.single_cell_rds`: Seurat object with assay, normalized layer, PCA, graph, and metadata.
- `tables.scissor_bulk` and `tables.scissor_phenotype`: Scissor model-fitting cohort.
- `tables.external_bulk` and `tables.external_phenotype`: separate external-validation cohort when enabled.
- `cells`: assay, expression layer, broad cluster, cell type, donor, condition, PCA reduction, graph, and reference scope.
- `workflow`: branch switches and `scissor_reference_mode`.
- `scissors`: clustering grid and stability seeds/settings.
- `scissor`: phenotype-search settings.
- `integration`: donor-level analysis rules.
- `deconvolution`: output mode, reference, BayesPrism settings, and optional LODO simulation.
- `validation`: model transform, covariates, analysis unit, and FDR.

All relative paths resolve against the manifest directory.
The formal JSON Schema is `assets/analysis_manifest.schema.json`; the Python
guard adds cross-file checks that a JSON Schema cannot perform.

## Guard lifecycle

```powershell
python scripts/pipeline_guard.py validate --manifest analysis_manifest.json
python scripts/pipeline_guard.py prepare --manifest analysis_manifest.json
python scripts/pipeline_guard.py run --manifest analysis_manifest.json
python scripts/pipeline_guard.py figures --manifest analysis_manifest.json
python scripts/pipeline_guard.py grouped-cv --manifest analysis_manifest.json
python scripts/pipeline_guard.py stage-check --manifest analysis_manifest.json --stage all
```

`validate` checks:

- required inputs for the selected branch;
- matrix orientation and duplicate sample/gene IDs;
- exact bulk/phenotype sample alignment declarations;
- training/external sample and donor overlap;
- single-cell discovery donor or cell-ID restrictions;
- outcome encoding;
- valid workflow combinations;
- Scissor network-alignment policy;
- relative/absolute/compositional output compatibility;
- LODO prerequisites.
- exact source-lock commits for every enabled public implementation;
- result/figure configuration and output provenance requirements.

`prepare` writes:

- `provenance/run_lock.json`, including input and skill-file SHA-256 hashes;
- `stage_configs/*.json`, containing absolute paths, parameters, and adapter hashes.

`run` refuses to overwrite a partial stage. Use a new `output_dir` after inspecting a failed stage.

## Stage 0: immutable single-cell reference

`prepare_reference.R` applies the declared donor or cell-ID restriction before
any downstream clustering or phenotype-guided analysis. For Seurat v5 inputs it
creates a Seurat-v3-compatible object, records whether normalization, PCA, and
neighbors were rebuilt, and writes:

```text
stages/00_reference/
  reference_object.rds
  stage_metadata.json
```

Both the primary SCISSORS and `source_object` Scissor paths use this same
discovery object. This prevents a declared analysis split from existing only in
documentation while an unfiltered input object still reaches a model.

## Stage 1: SCISSORS

The R adapter:

1. restricts the Seurat object to declared discovery donors or cell IDs;
2. validates PCA and graph dimensions and reorders named graph nodes by barcode;
3. computes cosine-distance silhouette summaries;
4. chooses either prespecified candidates or an outcome-blind silhouette threshold;
5. searches the configured k/resolution grid;
6. integrates subclusters and records conventional and specific markers;
7. repeats analyses with additional seeds and prespecified coarse/fine parameter variants;
8. reports per-run ARI/NMI and per-state/run Jaccard, counting missing states as failures;
9. reports state representation by donor;
10. distinguishes cutoff-eligible grid candidates from the unconstrained maximum;
11. fails if the prespecified stability thresholds are not met.

Outputs:

```text
stages/01_scissors/
  scissors_object.rds
  silhouette_scores.csv
  silhouette_cells.tsv
  silhouette_barcode_audit.tsv
  scissors_grid_audit.tsv
  scissors_official_selected_trace.tsv
  fine_states.csv
  markers.csv
  marker_donor_support.tsv
  donor_marker_pseudobulk.tsv
  state_marker_annotation.tsv
  state_donor_summary.tsv
  scissors_embeddings.tsv
  stability_summary.csv
  state_jaccard.csv
  state_jaccard_pairs.csv
  state_stability.csv
  recluster_messages.txt
  stage_metadata.json
```

Silhouette and ARI are clustering diagnostics, not biological validation.

## Stage 1b: discovery LODO

When `workflow.run_discovery_lodo=true`, `run_discovery_lodo.R` repeats
SCISSORS reclustering, marker selection, and signature construction after
excluding each held-out donor. It then scores held-out cells with the resulting
marker signature using signed up/down effects, minimum marker support, score
thresholds, and top1-top2 abstention. It is a **conditional** public-API audit:
inherited embedding/broad labels are reused, so it is not full-pipeline
independent discovery and not official SCISSORS validation. Outputs are under
`stages/01b_discovery_lodo/`.

## Stage 2: Scissor

The R adapter supports `gaussian`, `binomial`, and `cox` families.

Before fitting, it verifies:

- RNA assay and normalized `data` layer;
- unique cell barcodes and genes;
- graph dimensions equal the cell count;
- graph nodes and expression columns use the same barcode set;
- the graph is reordered into expression-column order;
- bulk and phenotype rows are aligned by explicit sample ID;
- binary coding and survival coding are valid.
- repeated donor status and the official sample-level CV unit are recorded.

After fitting, it verifies:

- `para`, `Coefs`, `Scissor_pos`, and `Scissor_neg` exist;
- coefficient count equals cell count;
- returned selected barcodes belong to the expression namespace;
- `Scissor+`, `Scissor-`, and derived `background` labels are unambiguous.

The adapter labels wrapper-derived fields:

- `background`;
- selected percentage;
- cutoff success;
- final Scissor labels.

`cutoff` is a selected-cell proportion criterion. It is not significance.

Outputs:

```text
stages/02_scissor/
  scissor_cell_labels.csv
  scissor_coefficients.csv
  scissor_sample_donor_map.tsv
  scissor_donor_cv_audit.json
  scissor_alpha_trace.tsv
  barcode_alignment.json
  reliability_test.json
  evaluate_cell_raw.csv                 # if requested
  evaluate_cell_numeric.csv             # if requested
  Scissor_inputs.RData
  stage_metadata.json
```

## Stage 3: exact-barcode integration and donor analysis

The integration adapter joins SCISSORS fine states to Scissor labels only by
`cell_id`. It reports missing and extra barcodes and fails when exact coverage is
required.

It produces:

- state x Scissor-label counts and within-state proportions;
- donor x state cell counts;
- donor x state positive/negative selected fractions;
- donor-level tests when a valid single-cell condition is available;
- BH correction across state/selection-class tests.
- effect sizes and bootstrap/adaptive confidence intervals where estimable.

Cell-level Fisher or chi-square tests must remain descriptive. Donor is the
inferential unit.

Outputs:

```text
stages/03_integration/
  barcode_audit.json
  state_scissor_counts.tsv
  donor_state_summary.tsv
  donor_stats.tsv
  stage_metadata.json
```

## Stage 4: deconvolution and LODO simulation

### BayesPrism

BayesPrism runs on raw counts in the v5.2 `count.matrix` route and outputs
posterior fractions:

`reference_scale` and `mixture_scale` must be declared as `raw_counts`. Log,
RMA/normalized-microarray, unknown, and unimplemented linear/GEP scales are
blocked without automatic inverse transformation.

- `fractions_state_first.tsv`: fine-state initial posterior;
- `fractions_type_first.tsv`: coarse cell-type initial posterior;
- `fractions_type_final.tsv`: final cell-type posterior;
- `cv_*.tsv`: posterior coefficient-of-variation summaries.

The final update does not return updated cell-state fractions in the current
official API. Do not label final cell-type output as fine-state output.

### CIBERSORTx

CIBERSORTx runs outside this skill. Import relative or absolute outputs without
rescaling:

```powershell
python scripts/import_fractions.py `
  --input raw_cibersortx.csv `
  --output data/cibersortx/fractions_state_first.tsv `
  --cohort external_validation `
  --mode relative
```

Use `--mode absolute` for absolute-mode values. Absolute values are not
compositional fractions and are not forced to sum to one. Preserve correlation,
RMSE, P value, and other returned quality columns in `quality_metrics.tsv`.

### Deconvolution leave-one-donor-out simulation

When `workflow.run_deconvolution_lodo=true` (or legacy
`run_lodo_benchmark=true`), `run_lodo_simulation.R`:

1. holds out each donor;
2. builds the reference from other donors only;
3. generates state-proportion mixtures from held-out donor cells;
4. runs BayesPrism without updating the reference;
5. compares predicted state fractions with known simulation fractions;
6. reports per-state Pearson/Spearman correlation, RMSE, MAE, and bias;
7. fails when prespecified median Pearson/RMSE thresholds are not met.

Deconvolution LODO tests donor-generalizable identifiability under frozen state
labels. It is neither discovery LODO nor external biological validation.

Outputs:

```text
stages/04_deconvolution/
  scissor_training/
  external_validation/
stages/04b_deconvolution_lodo/
  lodo_predictions.tsv
  lodo_metrics.tsv
  lodo_summary.json
  stage_metadata.json
```

## Stage 5: external validation

The validation adapter:

- accepts only a frozen external value table;
- aggregates repeated samples to donor when `analysis_unit = "donor"`;
- rejects non-constant donor outcomes or covariates;
- uses `none`/`clr`/`logit` only for relative/compositional values;
- uses `none`/`log` for absolute scores;
- fits Gaussian, binomial, or Cox models;
- reports effect sizes, confidence intervals, p values, and BH FDR.

External validation requires a separate cohort. A training-cohort association is
not promoted by repeating deconvolution.

## Evidence labels

- `internal_fit`: discovery or training fit.
- `internal_robustness`: SCISSORS stability, Scissor reliability, or LODO simulation.
- `independent_single_cell`: distinct single-cell replication cohort. Not currently automated.
- `external_bulk`: successful external validation stage.
- `orthogonal`: spatial, protein, imaging, or functional evidence. Not currently automated.

The runner writes `provenance/evidence_assessment.json` and
`run_summary.md`. It also hashes completed stage outputs and writes
`provenance/output_hashes.json`. Use these claim ceilings explicitly in the paper.

## Stage 6: figures

`pipeline_guard.py figures` checks that all enabled analysis stages passed, reads
the figure plan, invokes `make_paper_figures.R`, and runs
`verify_figure_outputs.py`. It writes vector PDF/SVG files, `figure_manifest.json`,
`latex_includes.tex`, `render_review.json`, and source-traced TSV/LaTeX tables.

The command returns success after metadata and source-hash verification. A
human/visual reviewer must inspect the rendered files and then rerun the verifier
with `--render-review passed --reviewer <name>` before manuscript use.

## Interface validation status

The adapters were written against:

- SCISSORS `79001b24001bba4fb9f45a8795707805468ebb5a`;
- Scissor `311560a1f160f665917e7da0fcf289914ee99773`;
- BayesPrism `19052052a6f30833b27e2148294459b0ba2f923e`.

The Python orchestration and synthetic stage contracts have automated tests. A
real R package installation and end-to-end biological dataset are still required
in the deployment environment before production use.
