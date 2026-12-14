# Official implementation versus v5.2 adapter

The source commits in `assets/source_lock.json` are the authority. This table
separates public upstream behavior from adapter-added audit behavior.

| Method / function | Pinned official behavior | v5.2 adapter or gate | Status |
|---|---|---|---|
| `SCISSORS::ComputeSilhouetteScores()` | Cosine silhouettes on PCA; `avg=FALSE` returns Cluster/Score without barcode | Checks PCA rownames, Seurat order, and shifted cluster labels; writes barcode audit | R runtime pending |
| `SCISSORS::ReclusterCells()` | Searches declared grid; returns final object/list, not full `sil_scores` | `official_rerun` reruns each candidate and records score/cluster count/cutoff eligibility/best-unconstrained/best-eligible/order/tie/order sensitivity/below-cutoff status; selected console trace retained | R runtime pending |
| `SCISSORS::ReclusterCells(is.integrated=TRUE)` | Audited source splits the full object after subsetting the target | Blocked by default; patched mode requires a separately labelled diff | blocked upstream path |
| `SCISSORS::IntegrateSubclusters()` | Transfers fine labels into Seurat metadata | Checks barcode namespace and full object coverage before downstream use | R runtime pending |
| `SCISSORS::FindSpecificMarkers()` | Cell-level specific-marker filtering | Keeps cell-level candidates and records donor-level pseudobulk support plus a configurable state-marker rule | R runtime pending; support is descriptive |
| `Scissor::Scissor()` | Joint quantile normalization, Pearson X, SNN network, alpha search and scalar family | Uses official call; verifies X/network/expression/barcode/coefficient identity; blocks repeated-donor default runs before fitting; records alpha trace status and bulk-scale/platform metadata | R runtime pending |
| `Scissor::reliability.test()` | Sample-level CV plus phenotype permutations; `k/n` | Records tri-state performed/status/passed; separates model-fit/cutoff/reliability/runtime statuses | R runtime pending |
| `Scissor::evaluate.cell()` | Global correlation-test FDR; formatted percent columns; fixed-fit bootstrap | Preserves raw output and derives numeric table; records fixed-parameter scope | R runtime pending |
| BayesPrism `new.prism()` / `run.prism()` | Reference cells × genes; mixture samples × genes; count/GEP-compatible scale | Current v5.2 `count.matrix` route accepts raw counts only; correct transpose; blocks log/RMA/unknown/linear/GEP | R runtime pending |
| BayesPrism `get.fraction()` | `which.theta` and `state.or.type`; final state is not available | Keeps first-state state/type and final type separate | R runtime pending |
| CIBERSORTx | External service with method-specific output layout and scale | Explicit import, quality fields, relative/absolute preservation; no local runner claim | external service |
| Deconvolution LODO | Held-out donor reference, frozen labels, mixture proportion comparison | Uses multinomial `state_counts`; preserves expected state universe and missing-prediction coverage | R runtime pending |
| Discovery LODO | Adapter-defined repeated discovery/refit audit | Conditional custom stage; re-runs SCISSORS, markers, signature per fold, with signed scoring, abstention, and global recovery matching | R runtime pending, non-official |

## Claim labels

- Official path: behavior directly executed through pinned public package
  functions.
- Wrapper-derived: deterministic audit output computed around the public path.
- Custom method: a separately named implementation, including donor-grouped CV
  and held-out marker assignment.
- Pending: no executable R result exists in this authoring environment.

The presence of a file or a passing Python test does not promote a pending R
stage to a validated result.
