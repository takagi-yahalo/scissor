# SCISSORS method and executable contract

## Identity

SCISSORS is a Seurat-oriented, phenotype-blind workflow for exploring
heterogeneity inside broad single-cell clusters. It uses cosine-distance
silhouette scores and a semi-supervised reclustering search to prioritize
candidate fine states. It is not the Scissor bulk-phenotype method.

Sources:

- repository: <https://github.com/jr-leary7/SCISSORS>
- paper: <https://doi.org/10.1093/bioinformatics/btad449>
- audited revision: `79001b24001bba4fb9f45a8795707805468ebb5a`

## Analysis flow

1. Freeze the discovery donors/cells without using validation outcomes.
2. Inspect the broad partition independently of the bulk phenotype.
3. Compute per-cell and per-cluster cosine silhouettes on the PCA representation.
4. Choose candidate broad clusters using a prespecified rule plus biological
   annotation review.
5. Re-select variable genes within candidates, re-embed, and search the declared
   `k.vals × resolution.vals` grid.
6. Preserve the package-selected result and, when separately produced, a labelled
   wrapper-derived candidate-score audit.
7. Integrate fine labels back into the same barcode namespace.
8. Retain conventional markers, SCISSORS-specific markers, state size, donor
   representation, and stability under declared perturbations.

## Parameter semantics

`ReclusterCells()` computes cluster-average silhouette coefficients and then
uses their unweighted mean as the candidate score. It accepts the maximum only
when that maximum is strictly above `cutoff.score`. This score is an internal
clustering diagnostic, not a biological significance test.

The source does not return the full candidate-score table. A captured grid must
therefore be labelled one of:

- `official_rerun`: each candidate is rerun through public package functions;
- `wrapper_derived`: the documented public clustering and silhouette operations
  are reproduced and checked against the official selected message;
- `unavailable`: only the selected combination is known.

Never fill missing grid values with the selected score.

v5.2 uses `official_rerun` by default. Each scope is run through the public
`ReclusterCells()` function with a single parameter combination and
`cutoff.score=-1`; the resulting object is scored with
`ComputeSilhouetteScores(avg=TRUE)`. The recorded score is the same unweighted
mean of cluster-level silhouettes used by the upstream implementation. The
output includes grid order, cluster count, score, tie count, and the selected
middle tie.
It also records the configured cutoff, the tied parameter members, whether the
selection is order-sensitive, and whether the best score was below the cutoff.

Equal maxima are resolved from the middle of the tied candidate names in grid
order. Record all ties, the unconstrained best, the best eligible above the
strict cutoff, and whether the audit matches the official selected trace. A tied
or below-cutoff result is a sensitivity warning, not evidence that the selected
partition is uniquely correct.

## Stability and interpretation

Stability is summarized per run and per baseline state. Missing comparison
states are retained as Jaccard-zero failures; a single lucky run cannot satisfy
the overall gate. The runner writes `state_stability.csv` with median/IQR,
minimum, matched-run count, and the fraction of prespecified runs passing the
state threshold. State matching uses a global maximum-weight assignment rather
than a greedy sorted-pair rule.

Prespecify additional seeds and nearby grids. Report pairwise ARI/NMI and the
best one-to-one Jaccard overlap for each baseline state. Also report state size,
donor support, marker coherence, and whether a state disappears after donor
leave-out or adjacent parameter changes.

A low silhouette, a high resolution, or a parameter maximum does not by itself
establish a new or rare biological cell type. Use terms such as “candidate fine
state” until independent single-cell and/or orthogonal evidence supports an
annotation.

## Mandatory barcode checks

- Seurat cell IDs are unique.
- PCA/embedding row order exactly matches cell IDs before barcode attachment.
- `ComputeSilhouetteScores(avg = FALSE)` rows are mapped only after PCA rownames,
  Seurat cell order, and the expected shifted cluster labels pass an exact
  one-to-one audit.
- Reclustered objects contain only cells from the declared reference.
- Integrated output contains every input cell exactly once.
- `fine_states`, embeddings, markers, and donor summaries use the same `cell_id`
  namespace.

## Upstream integration branch

The audited `ReclusterCells(..., is.integrated = TRUE)` implementation subsets
the requested cluster into `temp_obj` but later splits and integrates the full
`seurat.object`. The adapter blocks this path by default. Use it only after an
upstream fix or a reviewed, validated adapter that proves the full object is not
leaking unrequested cells into the result.
