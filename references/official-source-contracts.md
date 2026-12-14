# Official source contracts

Read this file before an executable run. The machine-readable lock is
`assets/source_lock.json`.

## Audited revisions

| Component | Revision | Version metadata | License |
|---|---|---|---|
| `jr-leary7/SCISSORS` | `79001b24001bba4fb9f45a8795707805468ebb5a` | 1.2.0 | MIT |
| `sunduanchen/Scissor` | `311560a1f160f665917e7da0fcf289914ee99773` | 2.0.0 in `DESCRIPTION` | package metadata `GPL (>= 2)`; repository `LICENSE` is GPL-3.0 |
| `Danko-Lab/BayesPrism` | `19052052a6f30833b27e2148294459b0ba2f923e` | 2.2.3 | `GPL-2 | GPL-3` |

CIBERSORTx is an external service and cannot be source-pinned like a local R
package. Lock its signature, raw input/output, mode, normalization,
batch-correction, permutation, and submission provenance.

Version metadata alone is insufficient. Save installed `packageVersion()`,
actual `formals()`, Git metadata when available, dependency versions, and
`sessionInfo()`.

## SCISSORS

### Executed public functions

Inspect at minimum:

```r
SCISSORS::PrepareData
SCISSORS::ComputeSilhouetteScores
SCISSORS::ReclusterCells
SCISSORS::IntegrateSubclusters
SCISSORS::FindSpecificMarkers
```

The audited workflow uses cosine-distance silhouettes on PCA coordinates. It
subsets selected broad clusters, re-normalizes and re-selects variable genes
within that subset, re-embeds, enumerates `k.vals × resolution.vals`, chooses the
combination with the largest **mean of cluster-level silhouette coefficients**,
and integrates resulting subclusters back into the original object.

### Source-level cautions

- `ComputeSilhouetteScores(avg = FALSE)` returns only `Cluster` and `Score`; it
  does not return barcodes. Its row order corresponds to the PCA embedding and
  object cell order. Attach barcodes only after an exact identity check.
- `ReclusterCells()` returns a Seurat object or list of Seurat objects. It does
  not return a table of every candidate score. Its console message exposes only
  the selected `k`, resolution, and score. A full grid table is wrapper-derived
  if reconstructed; otherwise mark candidate scores unavailable.
- Candidate score is `mean()` over cluster-average silhouette values, not the
  cell-weighted global mean and not the median cell silhouette.
- A parameter set is accepted only when its maximum score is strictly greater
  than `cutoff.score`; the source compares `max(sil_scores) > cutoff.score`.
- Ties are resolved by selecting the middle element of the equally best names
  in grid order. Record `tie_count`, grid order, tie members,
  `order_sensitive`, `best_unconstrained`, `best_eligible`,
  `eligible_by_cutoff`, selected parameter, cutoff, and below-cutoff status; do
  not call a tie evidence of uniqueness.
- The audited `is.integrated = TRUE` source path creates `temp_obj` for the
  requested cluster but calls `SplitObject()` on `seurat.object` and integrates
  the full object. Treat this path as suspect/blocked unless the installed source
  is re-audited after an upstream fix.
- v5.2 records a full grid through an explicitly named `official_rerun` adapter:
  it calls the public `ReclusterCells()` once per candidate combination with the
  pinned implementation, computes the same mean of cluster-level silhouettes,
  and preserves k-fastest grid order. The tables are wrapper-derived, not
  upstream `sil_scores` fields.
- `IntegrateSubclusters()` changes `seurat_clusters` and preserves the parent in
  `seurat_clusters_original`. Validate one row per barcode and that every input
  barcode survives.
- `FindSpecificMarkers()` removes genes highly expressed in other clusters. It
  may remove shared lineage markers; retain conventional `FindAllMarkers()`
  results and donor-level marker consistency separately.

## Scissor

### `Scissor::Scissor()`

Audited signature:

```r
Scissor(
  bulk_dataset,
  sc_dataset,
  phenotype,
  tag = NULL,
  alpha = NULL,
  cutoff = 0.2,
  family = c("gaussian", "binomial", "cox"),
  Save_file = "Scissor_inputs.RData",
  Load_file = NULL
)
```

Always pass one scalar `family`: `gaussian`, `binomial`, or `cox`.

When `Load_file` is null, the source:

1. intersects `rownames(bulk_dataset)` and `rownames(sc_dataset)`;
2. reads `RNA@data` and `RNA_snn` for a Seurat object, or builds an internal
   graph for a matrix;
3. binarizes all nonzero graph edges and removes the diagonal;
4. column-binds bulk and cell blocks for common genes;
5. calls `preprocessCore::normalize.quantiles()` once on that concatenated
   matrix;
6. splits the matrix and computes `cor(Expression_bulk, Expression_cell)`;
7. saves `X`, `Y`, `network`, `Expression_bulk`, and `Expression_cell`.

Do not pre-normalize either input with quantile normalization and then let the
package normalize the concatenation again. Record the common-gene list/count and
the five-number summary of `X`.

The matrix route calls `CreateSeuratObject()`, `FindVariableFeatures()`,
`ScaleData()`, `RunPCA()`, and `FindNeighbors(dims = 1:10)`, but the audited code
contains no explicit `NormalizeData()` before those calls. Do not assume the
matrix route is equivalent to a normalized Seurat object.

The object route uses legacy access:

```r
sc_dataset@assays$RNA@data
sc_dataset@graphs$RNA_snn
```

Require exact equality, including order, among:

1. `colnames(seu)`;
2. normalized expression columns;
3. graph row names;
4. graph column names;
5. `colnames(X)` in the saved input archive;
6. positions in `Coefs`.

A Seurat v5 `data` layer does not prove that the legacy slot is usable. Do not
hand-edit slots or silently replace the official call.

### Phenotype and tag

- Binary: numeric 0/1 is preferred. `tag` has two strings ordered as `table(Y)`
  levels: 0 then 1 for numeric coding.
- Gaussian: pass a finite numeric vector. The source runs `table(Y)` and requires
  `length(tag) == length(table(Y))`. `tag = names(table(Y))` satisfies this
  source quirk without discretizing `Y`; confirm it by smoke test.
- Cox: pass a two-column matrix `time`, `status`; `1 = event`, `0 = right
  censored`. Align by sample ID and report events/censoring.

### Alpha, lambda, and cutoff

- Default alpha sequence: `0.005, 0.01, 0.05, 0.1, 0.2, ..., 0.9`.
- For each alpha, `APML1` searches `nlambda = 100` with
  `nfolds = min(10, nrow(X))`, then refits at `lambda.min`.
- `set.seed(123)` executes inside each alpha iteration, so a wrapper's global
  seed does not replace that source-level seed.
- Selected fraction is `(n_positive + n_negative) / n_cells`.
- The loop stops at the first alpha for which fraction is strictly `< cutoff`.
  The final reported fraction can therefore be below the requested cutoff.
- If no alpha reaches the criterion, the last alpha is returned. The wrapper must
  mark cutoff success false and fail the stage gate rather than relabeling it.

### Returned fields

Audited source returns:

- `para`: selected alpha, lambda, and family;
- `Coefs`: numeric vector in cell-column order, usually without names;
- `Scissor_pos`: cell IDs with positive coefficients;
- `Scissor_neg`: cell IDs with negative coefficients.

`background`, selected percentage, cutoff success, and labels are wrapper-derived.
Before attaching barcodes to `Coefs`, prove length, `colnames(X)` identity, finite
values, disjoint selected sets, and exact sign consistency:

```text
Coefs[i] > 0  <=>  colnames(X)[i] in Scissor_pos
Coefs[i] < 0  <=>  colnames(X)[i] in Scissor_neg
```

### `reliability.test()`

Audited signature:

```r
reliability.test(
  X, Y, network, alpha,
  family = c("gaussian", "binomial", "cox"),
  cell_num, n = 100, nfold = 10
)
```

The source uses fixed internal seeds in `test_lm`, `test_logit`, and `test_cox`.
Its folds index bulk samples, not donors. When multiple samples share a donor,
the built-in test does not provide donor-grouped cross-validation; treat it as
descriptive internal evidence unless an audited grouped-CV wrapper is added.
The same limitation applies to the lambda-tuning CV inside `Scissor()`.
v5.2 therefore records a sample-to-donor map absolutely before describing
reliability or selecting lambda as donor-independent.

Empirical one-sided probability:

```text
gaussian: k = sum(background_MSE < observed_MSE); p = k / n
binomial: k = sum(background_AUC > observed_AUC); p = k / n
cox:      k = sum(background_Cindex > observed_Cindex); p = k / n
```

There is no add-one correction. With `n = 100`, report `0/100`, and state the
nominal resolution `1/n = 0.01`; never call `p = 0` a literal probability of
zero.

### `evaluate.cell()`

Audited signature:

```r
evaluate.cell(
  Load_file,
  Scissor_result,
  FDR_cutoff = 0.05,
  bootstrap_n = 100
)
```

Returned columns:

1. `Mean correlation`
2. `Correlation > 0`
3. `Correlation < 0`
4. `Significant Correlation`
5. `Coefficient`
6. `Beta 0%`
7. `Beta 25%`
8. `Beta 50%`
9. `Beta 75%`
10. `Beta 100%`
11. `Probability of zero`

Columns 2-4 are produced with `scales::percent()` and are formatted strings.
The correlation-test FDR is applied over all cell × bulk-sample p-values, not
separately within each cell. Bootstrap seeds are `set.seed(i)` inside the loop.
The retry loop for a failed APML1 fit has no explicit retry cap; run under an
external timeout and fail closed.

v5.2 preserves the upstream object/CSV and creates a numeric derivative only for
downstream analysis. The FDR correction scope is global across all selected-cell
× bulk-sample correlation tests. The bootstrap resamples the fixed selected
alpha/lambda model; it does not include parameter-selection uncertainty.

### `Seurat_preprocessing()`

Audited defaults include:

```r
min.cells = 400
min.features = 0
normalization.method = "LogNormalize"
scale.factor = 10000
selection.method = "vst"
resolution = 0.6
dims_Neighbors = 1:10
dims_TSNE = 1:10
dims_UMAP = 1:10
```

`min.cells = 400` removes genes detected in fewer than 400 cells. It is not a
cell filter. Never accept the default blindly for rare-cell work.

## BayesPrism

Audited public calls:

```r
BayesPrism::new.prism(
  reference,
  mixture,
  input.type = "count.matrix",
  cell.type.labels,
  cell.state.labels,
  key = NULL,
  outlier.cut = 0.01,
  outlier.fraction = 0.1
)

BayesPrism::run.prism(...)
BayesPrism::get.fraction(bp, which.theta, state.or.type)
```

Required orientation:

- reference: cells × genes, raw counts;
- mixture: samples × genes, nonnegative count scale;
- `cell.type.labels` and `cell.state.labels`: one value per reference row;
- one state may belong to only one parent type.

`get.fraction(which.theta = "final", state.or.type = "state")` warns that final
state output is unavailable and returns cell-type information. Do not label that
table as final fine-state fractions.

Before fitting, record and hash the frozen state definition, gene universe,
feature-selection rule, signature, treatment of mitochondrial/ribosomal/sex
genes, minimum cells per state, outlier settings, Gibbs controls, and reference
donor scope.
