# Scissor method and official-package contract

## Identity

Scissor integrates bulk expression, sample-level phenotype, and single-cell
expression. It quantifies sample-to-cell correlations and fits a
network-regularized sparse regression; the signs of nonzero cell coefficients
define Scissor+ and Scissor− cells. These are phenotype-associated cells, not
causal cells and not clusters discovered de novo.

Sources:

- repository: <https://github.com/sunduanchen/Scissor>
- paper: <https://doi.org/10.1038/s41587-021-01091-3>
- audited revision: `311560a1f160f665917e7da0fcf289914ee99773`

Exact signatures, source seeds, matrix-route limitations, tag behavior, and
empirical-p formulas are in
[official-source-contracts.md](official-source-contracts.md).

## Model

For bulk sample `i` and cell `j`, Scissor computes a Pearson correlation across
common genes after one joint quantile normalization of the concatenated bulk and
cell expression columns. The resulting matrix `X` has bulk samples in rows and
cells in columns.

The objective is:

```text
min_beta { -l(beta)/n
           + lambda * [ alpha * ||beta||_1
                        + (1 - alpha)/2 * beta' L beta ] }
```

`alpha` balances sparsity and network smoothing; `lambda` controls overall
penalty strength. `X`, `Y`, `network`, `Expression_bulk`, and `Expression_cell`
must be retained from `Save_file`.

## Reference modes

- `source_object`: primary mode. Use the same immutable discovery reference
  before SCISSORS reclustering.
- `scissors_object`: conditional mode. Scissor uses post-state-selection cells;
  label any phenotype association as conditional and do not treat it as
  independent confirmation.

## Input gates

### Bulk and phenotype

- Bulk orientation is genes × samples.
- Gene and sample IDs are unique.
- Every bulk column has exactly one phenotype row, matched by sample ID.
- No extra or missing phenotype IDs are silently dropped.
- Binary coding, positive class, continuous direction, or survival time/status
  is explicit.
- Declare `bulk_expression_scale`, normalization method, platform, and tissue or
  compartment in the manifest before fitting. Raw bulk counts are blocked by
  default; joint quantile normalization does not repair scale/platform mismatch.

### Single-cell

The supported production route is a tested legacy-compatible Seurat object:

- assay `RNA`;
- normalized `data` slot/layer;
- graph `RNA_snn`;
- unique barcodes and genes;
- expression, graph nodes, `colnames(X)`, coefficient position, and selected-cell
  IDs all in one exact namespace.

The audited matrix route does not call `NormalizeData()` before variable-feature
selection and scaling. It is not automatically equivalent to a normalized object.
Prefer the object route after compatibility inspection.

## Family and tag

- `gaussian`: finite numeric outcome. For the audited source quirk, use
  `tag = names(table(Y))`; do not binarize `Y`.
- `binomial`: numeric 0/1 or a two-level factor. `tag` must have two labels in
  `table(Y)` order; document which class is coded 1.
- `cox`: matrix with columns `time` and `status`; `1` is an event and `0` is
  right censoring. Align rows to bulk columns.

## Alpha trace and cutoff

The official default alpha sequence begins at `0.005` and increases to `0.9`.
For each alpha, lambda is selected by internal cross-validation and a second fit
is made at `lambda.min`. The loop stops at the first alpha whose selected-cell
fraction is strictly below `cutoff`. The selected fraction can therefore be
lower than the cutoff. If the criterion is never reached, the wrapper marks
`cutoff_reached = false` and fails the stage gate.

Record for every attempted alpha:

```text
alpha, lambda_min, positive cells, negative cells, selected fraction,
cutoff_reached, iteration/page context, internal seed, status
```

If the console parser cannot recover a finite alpha, positive/negative count,
and selected fraction for every expected alpha row, set
`alpha_trace_status=incomplete` or `unparsed_no_alpha_output`. Never describe
such a trace as complete.

## Donor-level CV boundary

Official lambda tuning inside `Scissor()` and official `reliability.test()` use
bulk-sample rows as folds. They do not expose a donor-grouped CV argument. For
repeated donors, v5.2 writes `scissor_sample_donor_map.tsv` and
`scissor_donor_cv_audit.json`, and blocks before calling the official model
unless:

1. an explicit representative-sample file leaves one sample per donor; or
2. `allow_exploratory_sample_cv=true` or a custom grouped-CV policy explicitly
   requests an isolated exploratory run.

`scissor_grouped_cv_audit.R` is a supplemental custom analysis. Its outputs must
not be mixed into the official Scissor result without an explicit sensitivity
label. Exploratory sample-level output must carry `evidence_status` indicating
that it is not donor-independent.

## Output identity

The upstream return fields are `para`, `Coefs`, `Scissor_pos`, and `Scissor_neg`.
`Coefs` is usually unnamed. A wrapper may attach barcode names only after:

1. `length(Coefs) == ncol(X)`;
2. `colnames(X)` are unique and exactly equal, in order, to the cell columns in
   `RNA@data`;
3. positive coefficient positions equal `Scissor_pos`;
4. negative coefficient positions equal `Scissor_neg`;
5. selected IDs are a subset of `colnames(X)`;
6. positive and negative sets are disjoint and finite.

Label `background`, selected fraction, cutoff status, and final labels as
wrapper-derived.

## Reliability and cell evaluation

`reliability.test()` is internal sample-level cross-validation with phenotype
permutation. Its helpers use fixed seeds and sample-index folds, not donor-grouped
folds. If multiple samples per donor exist, do not call it donor-independent
generalization.

The empirical p-value is `k/n` without add-one correction. Save both `k` and `n`
or label a derived `k = round(p*n)`. `p = 0` means no more favorable permutation
was observed, not literal probability zero.

`evaluate.cell()` is optional supplementary evidence. Preserve its 11 columns,
its formatted percentage strings, its global correlation-test FDR, and any NA or
empty-bootstrap warnings. v5.2 also writes a numeric derivative table; the
percentage-string columns are converted only in that derivative. The bootstrap
holds the selected alpha/lambda fixed and does not quantify parameter-selection
uncertainty. It does not replace reliability or external validation.
