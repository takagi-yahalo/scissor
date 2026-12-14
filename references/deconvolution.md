# Optional deconvolution notes

Deconvolution is a conditional downstream step. It is appropriate only when a candidate state has a stable, discriminative reference signature and the reference/mixture platforms are compatible.

## What deconvolution can and cannot do

- It estimates reference-dependent mixture composition or cell-state abundance from bulk/spatial expression.
- It does not discover a cell state absent from the reference. Unrepresented populations may be assigned to the closest available reference state or contribute to model mismatch.
- Estimated fractions are not direct cell counts and should not be interpreted as absolute tissue cell numbers without supporting calibration.

## Reference construction

- Select features on discovery data only.
- Use SCISSORS-specific markers together with donor-aware pseudobulk and cross-donor consistency; do not rely on one contrast or a single donor.
- Test separability with simulated mixtures. Use leave-one-donor-out reference construction where feasible.
- If closely related states cannot be distinguished in held-out simulations, merge them or report continuous state scores instead of forcing separate fractions.
- Avoid a flat model containing a parent cell class and all its child states as independent components. Use a flat partition where the parent is replaced by its children, or an explicit hierarchical/two-stage model.

## BayesPrism

Official repository: https://github.com/Danko-Lab/BayesPrism

Audited revision: `19052052a6f30833b27e2148294459b0ba2f923e`
(`DESCRIPTION` version 2.2.3). Re-inspect the installed `new.prism()`,
`run.prism()`, `get.fraction()`, and returned object before production use.

BayesPrism uses a single-cell reference to estimate cell-type composition and cell-type-specific expression in bulk RNA-seq (and supports spatial transcriptomics workflows). Follow the current tutorial and use suitable count/GEP input types. Do not assume a normalized microarray matrix is a valid BayesPrism input.

For state-level and cell-type-level fractions, provide aligned `cell.type.labels` and `cell.state.labels` when constructing the Prism object, then extract the appropriate level using the current API (for example, the documented `get.fraction(..., state.or.type = "state"/"type")` workflow). Save both levels when relevant.

Exact orientation is mandatory:

- reference: cells × genes, raw count scale;
- mixture: samples × genes, nonnegative count scale;
- one cell-state label per reference row;
- one parent cell-type label per reference state.

Do not rely on a declared `genes_by_samples` input until it has been transposed
and verified against `new.prism()`'s validation. A square matrix can otherwise
hide an orientation bug.

Declare `reference_scale` and `mixture_scale` explicitly. The v5.2
`count.matrix` adapter accepts only raw counts; log-expression,
RMA/normalized-microarray, unknown, and linear/GEP inputs are blocked until a
separate audited GEP implementation exists. The adapter never
auto-inverse-transforms a matrix to make it fit.

BayesPrism reports posterior-based fraction uncertainty, including coefficient-of-variation information in current versions. Preserve the posterior summaries/CV rather than reducing the result to point estimates only.

The final reference update returns cell-type fractions only. Calling
`get.fraction(which.theta = "final", state.or.type = "state")` produces a warning
and returns type information. Never label that output as final fine-state
fractions.

## CIBERSORTx

CIBERSORTx is an external workflow/service. Follow its current documentation, terms, input formatting, signature-matrix construction, and cross-platform batch-correction guidance. Do not claim that a local R adapter executes CIBERSORTx unless an actual supported interface exists and has been tested.

When importing CIBERSORTx outputs:

- Standardize sample IDs, state names, orientation, and column names only; do not blindly rescale/renormalize numeric values.
- Require an explicit layout map for the specific CIBERSORTx export. Do not
  guess whether the file is sample-wide, cell-type-long, relative, absolute, or
  multi-row.
- Preserve whether the run used relative or absolute mode, batch-correction mode, quantile-normalization setting, permutation count, and all returned sample-level quality fields (e.g. P value, correlation, RMSE when present).
- Relative fractions are composition-like and should approximately sum to one across the modeled components, subject to the output definition and rounding.
- Absolute-mode scores are not the same as relative fractions and should not be forced to sum to one.
- The CIBERSORTx sample-level deconvolution P value is a fit/significance diagnostic, not the phenotype-association p-value in the downstream validation model.

## Discovery and validation cohorts

- Deconvolution in the Scissor phenotype-training cohort is in-sample/descriptive because that cohort helped select phenotype-associated cells. Do not use it as independent validation.
- Freeze the signature before applying it to an external bulk cohort.
- Run phenotype association only after the fraction table is frozen, using the external cohort's outcomes and prespecified models.
- Report method-specific uncertainty/quality information; do not describe CIBERSORTx RMSE/P value and BayesPrism posterior CV as interchangeable uncertainty measures.

## Executable LODO contract

When `workflow.run_deconvolution_lodo = true` (the legacy
`run_lodo_benchmark` name is an alias), the BayesPrism adapter in
`scripts/run_lodo_simulation.R` performs the following fixed simulation:

1. Each donor is held out in turn.
2. The reference profile is built from all other donors only.
3. Several mixtures are generated from the held-out donor according to
   `Dirichlet(dirichlet_alpha)` state proportions.
4. The realized sampled-cell proportions, not the requested Dirichlet weights,
   are retained as the ground truth.
5. BayesPrism is fitted without the final reference-update step and returns
   initial state fractions.
6. Every expected held-out state is retained in `lodo_state_coverage.tsv`;
   missing predictions count against coverage rather than disappearing from
   the denominator.
7. Per-state Pearson and Spearman correlation, RMSE, MAE, bias, and observed
   truth range are written to `lodo_metrics.tsv`, with prediction coverage and
   missing-state counts.

The run fails if the median state Pearson correlation is below
`min_median_pearson` or median RMSE exceeds `max_median_rmse`. These thresholds
are sensitivity gates that must be specified before the analysis. They do not
prove external validity.

The bundled LODO simulator requires `reference_scale=raw_counts` and checks that
the count layer is nonnegative and integer-like. It does not synthesize count
mixtures from log, RMA/normalized-microarray, or unreviewed linear values.

Also require a prespecified minimum fraction of eligible donors and states to be
successfully evaluated. A median computed after silently dropping most difficult
donors is not evidence of general identifiability.

This simulation uses cells from held-out donors but the same expression
platform. It tests donor generalization and reference identifiability. It does
not test cross-platform transfer. CIBERSORTx LODO runs are external and must be
imported with explicit provenance.

`run_discovery_lodo` is a separate **conditional** custom stage. For each
held-out donor it reuses the inherited preprocessing and broad labels, then
reruns SCISSORS reclustering, marker selection, and signature construction;
held-out cells receive signed marker scores with abstention. That output is not
an official SCISSORS validation result and is not full-pipeline independent
discovery. It must not be merged with the deconvolution LODO metric or treated
as external validation.

## Output-scale contract

The adapters preserve these names and semantics:

- `fractions_state_first.tsv`: state-level relative/posterior fractions;
- `fractions_type_final.tsv`: BayesPrism final coarse cell-type fractions;
- `absolute_scores_state_first.tsv`: non-compositional absolute-mode values.

The external importer writes `quality_metrics.tsv` when CIBERSORTx returns
Correlation, RMSE, P value, or similar columns. It does not divide scores by
their sum, row-normalize them, or convert absolute scores into fractions.
Validation models record `value_semantics` and reject CLR/logit transforms for
absolute scores.
