# Experiment plan: SCISSORS + Scissor

**Problem:** Which candidate fine-grained cell state is associated with the
prespecified bulk phenotype, and is that state reproducible/quantifiable in an
independent cohort?

**Method thesis:** Outcome-blind fine-state discovery followed by official
bulk-phenotype-guided cell selection and donor-aware validation can identify a
reproducible state without treating cell-level fits as patient-level evidence.

**Date:** YYYY-MM-DD

## Claim map

| Claim | Why it matters | Minimum convincing evidence | Linked blocks |
|---|---|---|---|
| C1: Stable candidate state is phenotype-associated in discovery data | Tests the discovery mechanism | SCISSORS stability + official Scissor reliability + donor-level summary | B1-B3 |
| C2: Frozen signature is quantifiable and associated in a distinct cohort | Tests transportability/reproducibility | frozen signature hash + LODO and/or external validation + effect/FDR | B4-B5 |

## Anti-claims

- The result is explained only by donor/batch composition.
- The state is an artifact of a post-hoc silhouette cutoff.
- Cell-level enrichment is mistaken for donor-level evidence.
- Deconvolution is treated as direct counting.
- Validation outcomes influenced clustering, Scissor tuning, or signature choice.

## Blocks

### B1: Data and cohort audit

- Claim tested: the analysis units are identifiable and disjoint.
- Inputs: single-cell object, manifests, bulk expression, phenotype.
- Outputs: `cohort_audit.tsv`, run lock, source/API audit.
- Success: exact IDs, no unresolved leakage, source commits match.
- Failure interpretation: stop; do not tune around an ID failure.

### B2: SCISSORS discovery

- Claim tested: heterogeneous broad clusters contain stable candidate fine states.
- Inputs: outcome-blind discovery reference.
- Grid: prespecified `k × resolution × seed` values.
- Metrics: silhouette distribution, selected score, ARI/NMI, Jaccard, donor support.
- Outputs: `silhouette_cells.tsv`, `silhouette_scores.csv`,
  `scissors_grid_audit.tsv`, `fine_states.csv`, `scissors_embeddings.tsv`.
- Success: state stability gate passes; no single-donor-only state.
- Failure interpretation: report candidate states as unstable/unsupported.

### B3: Official Scissor association

- Claim tested: the fine-state cells are associated with the bulk phenotype.
- Inputs: exact barcode-aligned expression and SNN graph; aligned bulk phenotype.
- Models: Gaussian, binomial, or Cox, prespecified.
- Metrics: alpha/lambda trace, selected fraction, cutoff status, reliability
  `k/n`, coefficient/sign identity.
- Outputs: `scissor_cell_labels.csv`, `scissor_coefficients.csv`,
  `scissor_alpha_trace.tsv`, `reliability_test.json`.
- Success: official API/source checks and coefficient identity pass.
- Failure interpretation: association is unsupported or require revised design.

### B4: Barcode and donor-level integration

- Claim tested: selected cells concentrate in a state across biological donors.
- Inputs: SCISSORS labels and Scissor labels.
- Metrics: state × label counts, donor × state fractions, effect, CI, BH-FDR.
- Outputs: `state_scissor_counts.tsv`, `donor_state_summary.tsv`,
  `donor_stats.tsv`.
- Success: donor-aware effect is estimable with adequate donors.
- Failure interpretation: report descriptive composition only.

### B5: Signature, deconvolution, and external validation

- Claim tested: the frozen state signature is identifiable and transportable.
- Inputs: frozen state/signature, count reference, bulk/spatial mixture,
  independent outcome cohort.
- Methods: BayesPrism or imported CIBERSORTx; LODO simulation.
- Metrics: per-state Pearson/Spearman, RMSE, MAE, bias, coverage, external
  effect/CI/FDR.
- Outputs: fraction tables, LODO metrics, validation association.
- Success: prespecified LODO and independence gates pass.
- Failure interpretation: retain internal evidence only; do not call it external
  validation.

## Run order

| Milestone | Goal | Decision gate | Priority |
|---|---|---|---|
| M0 | manifest, IDs, source/API, smoke tests | all required checks pass | MUST |
| M1 | create immutable discovery reference | exact barcode/donor scope | MUST |
| M2 | SCISSORS candidate states | stability and donor-support gates | MUST |
| M3 | official Scissor association | coefficient identity and reliability gates | MUST |
| M4 | integration and donor inference | estimable donor-level analysis | MUST if C1 |
| M5 | LODO and external validation | signature frozen and cohort disjoint | MUST for C2 |
| M6 | vector figures and tables | source hash + render review | MUST |

## Stop/go rules

- Stop if source lock/API smoke fails.
- Stop if any barcode namespace cannot be proven exact.
- Stop if the signature is changed after validation outcomes are observed.
- Continue only with a new output directory after a partial or failed stage.
