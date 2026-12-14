---
name: scissors-scissor-analysis
description: Plan, audit, or execute a leakage-safe study combining SCISSORS fine-state discovery, official Scissor bulk-phenotype cell selection, donor-aware integration, BayesPrism or imported CIBERSORTx deconvolution, leave-one-donor-out identifiability checks, external validation, and reproducible paper figures. Use SCISSORS and Scissor as distinct methods; do not infer causality or independent validation from internal diagnostics.
metadata:
  version: "5.2.0"
  status: "source-audited-runtime-pending"
---

# SCISSORS + Scissor integrated analysis

Use this skill for a study that links single-cell states to bulk phenotypes and
needs a defensible progression from discovery to figures:

1. audit data and freeze claims;
2. create an outcome-blind discovery reference;
3. discover candidate fine states with SCISSORS;
4. select phenotype-associated cells with the official Scissor R package;
5. reconcile both outputs by exact barcode and test donor-level summaries;
6. build and benchmark a frozen state signature;
7. validate in an independent cohort when one exists;
8. generate result tables and publication figures from recorded files.

This sequence is an analyst-designed integration. It is not one jointly
published SCISSORS-Scissor algorithm.

## Start with the claim gate

Before choosing parameters, write at most two primary claims and their minimum
convincing evidence. A useful default is:

- **C1, internal discovery:** a stable fine state is selected in association
  with the bulk phenotype.
- **C2, reproducibility:** the frozen state signature is quantifiable and
  associated with the phenotype in a distinct cohort.

State the anti-claims that must be ruled out, especially cell pseudoreplication,
donor/batch-driven states, post-hoc thresholds, and deconvolution that merely
renormalizes model mismatch. Do not let validation outcomes influence SCISSORS
clusters, Scissor alpha/cutoff, markers, signature genes, or transforms.

Use `assets/experiment_plan.template.md` and
`assets/experiment_tracker.template.tsv` to freeze the claim → evidence → run
order before implementation. Update the tracker only from recorded stage status.

## Required preflight

Never start a production run from a manifest alone.

```powershell
python scripts/pipeline_guard.py doctor --manifest analysis_manifest.json
python scripts/pipeline_guard.py validate --manifest analysis_manifest.json
python scripts/pipeline_guard.py prepare --manifest analysis_manifest.json
Rscript scripts/inspect_public_apis.R provenance/api_audit
Rscript scripts/scissor_smoke_test.R --families=binomial
```

Run the Scissor Gaussian and Cox smoke paths too when those outcomes are used.
For a serialized Seurat object:

```powershell
Rscript scripts/inspect_seurat_for_scissor.R path/to/object.rds provenance/seurat_object_audit.txt
```

The source lock and implementation contract are in
[references/official-source-contracts.md](references/official-source-contracts.md)
and `assets/source_lock.json`. API inspection is mandatory because package
compatibility, not the publication alone, determines whether code is usable.

## Execute the justified branch

Choose only branches supported by the design:

- `scissors_only`: heterogeneous broad clusters need outcome-blind refinement.
- `scissor_only`: an adequate bulk phenotype and single-cell reference exist.
- `combined_parallel`: preferred combined design; run SCISSORS and Scissor on
  prespecified reference cells, then join by exact barcode.
- `combined_conditional`: secondary design; Scissor runs on a SCISSORS-derived
  object and is explicitly labelled post-state-selection.
- Add deconvolution only after a stable, discriminative signature exists.
- Add external validation only with a frozen signature and non-overlapping
  samples/donors.

Then run:

```powershell
python scripts/pipeline_guard.py run --manifest analysis_manifest.json
python scripts/pipeline_guard.py figures --manifest analysis_manifest.json
```

`run` is resumable only at complete-stage boundaries. It refuses to overwrite a
partial stage. Use a new `output_dir` after reviewing a failed run.

For repeated bulk donors, use a representative sample mapping or run the
separate custom audit:

```powershell
python scripts/pipeline_guard.py grouped-cv --manifest analysis_manifest.json
```

The grouped-CV command is a labelled sensitivity audit, never official Scissor
lambda tuning or reliability CV.

## Non-negotiable scientific rules

- Use public, pinned implementations. Never silently replace an upstream
  function with a mathematically similar home-written method.
- Record repository, installed version, commit where available, function
  signatures, dependency versions, seeds, input hashes, config hashes, and
  output hashes.
- Scissor phenotype and bulk columns must align by explicit sample ID. Expression
  columns, graph nodes, coefficients, and returned cell IDs must form one exact
  barcode namespace. Equal lengths are insufficient.
- `cutoff` is the selected-cell proportion at which the alpha search stops. It
  is not a p-value, FDR, effect size, or biological prevalence threshold.
- `reliability.test()` and stability/permutation analyses are internal evidence.
  They are not independent validation.
- Official Scissor lambda tuning and reliability CV use sample-level folds.
  Repeated donors block the default model call before fitting; only a
  representative sample or explicitly isolated exploratory/custom grouped-CV
  run may proceed, and it is not donor-independent.
- Cells are not biological replicates. Cell-level tests are descriptive;
  inferential claims use donors, samples, pseudobulk, mixed models, or
  compositional models.
- Relative fractions, posterior fractions, and absolute-mode scores are distinct
  quantities. Never force absolute scores to sum to one.
- Deconvolution cannot discover a state absent from, or indistinguishable in,
  the reference.
- Only figures generated from recorded result files are reportable. Never
  hard-code biological numbers into plotting scripts.

## Upstream source hazards that must remain visible

- SCISSORS `ReclusterCells()` does not return the complete candidate-score grid;
  v5.2's `official_rerun` audit reruns every declared candidate through the
  public official function and records the cluster-level mean silhouette,
  cluster count, cutoff eligibility, unconstrained versus eligible best, grid
  order, tie count, order sensitivity, and middle-tie selection. If this cannot
  run, report the grid as unavailable rather than inventing scores.
- Equal best SCISSORS parameter combinations are resolved by an order-dependent
  middle tie-break. Record ties and run the prespecified sensitivity analysis.
- `SCISSORS::ComputeSilhouetteScores(avg = FALSE)` omits barcode columns. Attach
  barcodes only after proving embedding/object order.
- The audited `ReclusterCells(..., is.integrated = TRUE)` branch subsets a
  candidate cluster but then integrates `SplitObject()` over the full object.
  Treat this branch as upstream-suspect and block it unless a tested adapter or
  fixed upstream version has been reviewed.
- The audited Scissor matrix route calls `CreateSeuratObject()` and proceeds to
  variable-feature and scaling steps without an explicit `NormalizeData()` call.
  Prefer a tested legacy-compatible Seurat object; do not assume matrix and
  object routes are equivalent.
- The audited Scissor source requires scalar `family`; omitting it leaves the
  formal default vector and can create length-error conditionals.
- Scissor's official internal seeds can override requested global seeds.
  Record requested and implementation-level randomness separately.
- The v5.2 BayesPrism `count.matrix` adapter accepts only raw count reference and
  mixture matrices. Linear/GEP, log-expression, RMA/normalized-microarray, and
  unknown scales are blocked; no automatic inverse transform is attempted.

## Stage contracts

### `00_reference`

Apply the declared donor/cell restriction before any outcome-guided step. Create
one immutable discovery object used by both primary SCISSORS and `source_object`
Scissor paths. Record exclusions, barcode counts, and donor composition.

### `01_scissors`

Retain broad-cluster and per-cell silhouette scores, candidate rationale,
per-cluster cluster-level silhouette means, configured parameter grid, captured
selected parameter/score, ties, integrated fine states, conventional and
SCISSORS-specific markers, multi-seed/nearby-grid stability, cell embeddings,
and donor composition. Per-cell silhouette IDs are attached only after PCA
rownames, Seurat order, and cluster labels pass one-to-one audit. A low silhouette
is a screening signal, not proof of a new biological type.
Keep official cell-level markers distinct from donor-level pseudobulk marker
summaries. Write the resolved signature rule to metadata and label the output as
a state-marker annotation unless feature filtering or donor-support filtering
was explicitly enabled.

If `run_discovery_lodo=true`, the separate `01b_discovery_lodo` stage is a
**conditional** custom audit: inherited preprocessing and broad labels are
reused, while SCISSORS reclustering, marker selection, signature construction,
signed held-out scoring, and abstention are repeated per fold. It is not
full-pipeline independent discovery unless a separately audited implementation
rebuilds normalization, HVG, PCA, graph, and broad clusters from each training
fold.

### `02_scissor`

Before fitting, verify RNA data compatibility, unique genes/barcodes, graph node
identity and order, common genes, input scale, phenotype coding, `family`, `tag`,
and survival coding. After fitting, verify returned fields, coefficient count,
finite values, sign-to-selected-cell consistency, and selected barcode membership.
Record requested/selected alpha, lambda, cutoff, selected fraction, alpha-trace
parse status, reliability statistic, empirical count/denominator, folds, and full
reliability output. Keep model fit, cutoff, reliability, and runtime-validation
status separate. Record the sample-to-donor map, repeated-donor status, bulk
expression scale/platform, and compatibility preprocessing.
`reliability_test.json` uses `performed`, `status`, and `passed`: an unrun test is
`not_run`, never `passed`.

### `03_integration`

Join SCISSORS and Scissor outputs only by exact `cell_id`. Report state × label
counts, donor × state counts, donor-level selected fractions, effect sizes and
confidence intervals where estimable, and BH-adjusted tests. Use donor-aware
compositional methods for confirmatory claims; cell-level tests are descriptive.

### `04_deconvolution`

Freeze and hash labels, state definitions, feature rule, signature, transforms,
and method settings. BayesPrism requires raw-count reference cells (cells ×
genes) and bulk mixtures (samples × genes) in `count.matrix` mode.
Log-expression, RMA/normalized-microarray, unknown, and unimplemented
linear/GEP scales are blocked, with no automatic back-transform.
CIBERSORTx is external; import its outputs with an explicit layout mapping and
preserve fit-quality fields and relative/absolute mode.

Keep `discovery_lodo` and `deconvolution_lodo` separate. Discovery LODO tests
whether state discovery and signature construction recur across held-out donors;
deconvolution LODO tests proportion estimation under frozen state labels. Neither
is external biological validation.

### `05_validation`

Use distinct samples/donors whose outcomes were not used in discovery or tuning.
Fit a prespecified Gaussian, binomial, or Cox model on the correct analysis unit.
Report effect size, confidence interval, raw p-value, multiple-testing correction,
events/effective sample size, and evidence tier.

### Results and figures

Every stage writes machine-readable tables, metadata, logs, and hashes. Figure
scripts read those tables; they do not contain embedded biological values. See
[references/results-and-figures.md](references/results-and-figures.md) and
`assets/figure_plan.example.json`. Generate vector PDF/SVG plus a figure manifest,
captions, LaTeX includes, source-traced tables, and a render-verification record.
`provenance/evidence_levels.tsv` assigns E1–E5 per candidate state; E1/E2 are never
automatic confirmation of a new cell type.

## Evidence labels for manuscript wording

- E1: algorithm candidate discovery.
- E2: internal parameter stability and donor support.
- E3: independent single-cell replication.
- E4: independent bulk deconvolution/validation.
- E5: orthogonal spatial, protein, or functional validation.

The evidence-level table is a reporting device, not an automatic “new cell type”
classifier. E1/E2 alone must remain candidate evidence.

- `internal_fit`: discovery/training association.
- `internal_robustness`: alpha/seed/grid stability, reliability permutation, or
  LODO simulation.
- `independent_single_cell`: recurrence in distinct single-cell donors.
- `external_bulk`: frozen signature applied to a separate bulk cohort.
- `orthogonal`: spatial, protein, imaging, or functional support; independence
  depends on donor/sample reuse.

Use “associated” until perturbation, mediation, or a design satisfying causal
assumptions supports stronger language.

## Stop conditions

Stop the affected path and report `BLOCKED` when:

- input hashes, sample/donor mappings, phenotype coding, or barcode identity are
  unresolved;
- installed API/source differs materially from the source lock;
- the required R smoke test has not run or failed;
- a SCISSORS candidate object, marker table, or embedding cannot be traced to
  the same barcode namespace;
- Scissor coefficient/sign/selected-cell identity is inconsistent;
- donor-level inference is requested without donor identifiers or adequate
  replication;
- a signature is not frozen before external scoring;
- deconvolution states fail the prespecified LODO identifiability gate;
- figure values cannot be connected to source files and hashes.
- repeated donor samples are treated as independent CV units without a
  representative-sample or documented custom grouped-CV analysis.
- repeated donors are present and the run is not explicitly marked exploratory
  or representative-sample-based;
- `full_pipeline` Discovery LODO is requested but the adapter cannot rebuild the
  complete preprocessing graph inside each fold;
- BayesPrism is requested with non-raw-count or unimplemented linear/GEP input;
- a Scissor bulk matrix has an undeclared scale/platform, or reliability output
  is interpreted as passed when `performed=false`.

Do not relax thresholds, silently recode phenotypes, merge inconvenient donors,
change model families, or remove samples to force completion.

## References

- [references/workflow.md](references/workflow.md): executable stages and
  output layout.
- [references/official-source-contracts.md](references/official-source-contracts.md):
  pinned implementations, signatures, and upstream hazards.
- [references/official-vs-adapter.md](references/official-vs-adapter.md):
  line-by-line separation of upstream behavior, wrappers, custom methods, and
  pending runtime tests.
- [references/scissors-method.md](references/scissors-method.md): fine-state
  discovery and stability.
- [references/scissors-integrated-patch.md](references/scissors-integrated-patch.md):
  why the audited integrated branch is blocked and what a patched adapter needs.
- [references/scissor-method.md](references/scissor-method.md): official
  bulk-phenotype integration contract.
- [references/deconvolution.md](references/deconvolution.md): signature,
  relative/absolute semantics, and LODO.
- [references/validation-and-leakage.md](references/validation-and-leakage.md):
  cohort independence and evidence grading.
- [references/paper-claim-matrix.md](references/paper-claim-matrix.md): allowed
  claim wording.
- [references/results-and-figures.md](references/results-and-figures.md):
  result contracts and figure workflow.
- [references/reporting-checklist.md](references/reporting-checklist.md):
  manuscript reporting.
