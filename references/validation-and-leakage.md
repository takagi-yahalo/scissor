# Cohort separation, leakage, and validation

## Distinguish four data roles

1. Single-cell reference/discovery cohort (SCISSORS and cell signatures).
2. Bulk phenotype-training cohort (Scissor inputs).
3. External single-cell replication cohort (optional).
4. External bulk validation cohort (frozen-signature deconvolution and phenotype association).

Record sample and donor IDs for every role. Namespace IDs by dataset. Patient-level separation is preferred for external validation.

## What counts as leakage?

Leakage occurs when information from the nominal validation outcomes influences feature selection, model tuning, state definition, signature construction, or analytic choices. Examples include tuning SCISSORS grids after inspecting validation disease labels, selecting markers based on validation differential expression, or choosing the signature after seeing which version best associates with validation outcomes.

SCISSORS itself is outcome-blind when run without phenotype labels. However, its parameter choices and cluster selection must remain outcome-blind if the resulting labels are later evaluated against validation outcomes.

A single-cell reference and Scissor bulk-training cohort need not contain paired samples. If donors overlap, disclose this; the overlap is not automatically algorithmic leakage, but it weakens independence and must not be presented as external replication.

External validation donors should be distinct from donors used for discovery/feature selection when claiming independent replication. If overlap exists, downgrade the claim and use a sensitivity analysis excluding overlapping donors if possible.

## Internal reliability versus independent validation

- Scissor `reliability.test()` is an internal cross-validation/permutation test of the phenotype-to-cell association model.
- Scissor `evaluate.cell()` is a supplementary cell-level correlation/bootstrap assessment.
- Stability across alpha values, seeds, or resampling is internal robustness evidence.
- Conditional Discovery LODO reuses the discovery representation; it does not
  establish full-pipeline donor-independent discovery.
- The audited `reliability.test()` folds bulk-sample rows, not donors. When
  multiple samples share a donor, its built-in CV is not donor-grouped.
- Independent single-cell replication requires distinct donors/cohorts.
- External bulk validation requires a frozen signature applied to distinct samples/donors whose outcomes were not used in model selection.
- Spatial/protein/functional validation is orthogonal evidence, not automatically independent if it reuses the same donors or samples.

Do not use the phrase “independent validation” unless the donor/sample relationship has been checked and documented.

## Evidence ladder used by the runner

| Label | Meaning | Minimum evidence |
|---|---|---|
| `internal_fit` | Model fit in the discovery/training cohort | Successful Scissor or state x label analysis |
| `internal_robustness` | Parameter stability or internal reliability | SCISSORS multi-seed stability, Scissor reliability test, or LODO simulation |
| `independent_single_cell` | Recurrence in distinct scRNA/snRNA donors | A separately analyzed replication atlas with disjoint donors |
| `external_bulk` | Frozen signature applied to a distinct bulk cohort | Successful external deconvolution plus outcome model |
| `orthogonal` | Spatial/protein/function evidence | Independent assay; donor independence must be stated |

The automated bundle currently produces `internal_fit`, selected
`internal_robustness`, and conditional `external_bulk` labels. It does not claim
to automate independent scRNA replication or orthogonal validation.

## Donor-level integration

The exact-barcode integration stage treats donor as the inferential unit.
It reports donor x state counts and Scissor-selected fractions. When a valid
single-cell donor condition exists, it performs state-wise donor-level tests and
applies BH correction across the state/selection-class family. Each estimable
test retains its effect, confidence interval, p-value, FDR, and donor count.
Cell-level enrichment is retained only for description.

If condition metadata are absent, the donor table remains descriptive and the
stage metadata records that no donor-level test was completed. Do not promote
cell-level counts to donor-level significance.

The built-in donor tests are unadjusted screening analyses and are recorded as
such. For a confirmatory paper claim with confounding, repeated measures, or
compositional constraints, specify a separate donor-aware model rather than
presenting the screening p values as fully adjusted estimates.
