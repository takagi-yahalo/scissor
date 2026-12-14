# Paper claim matrix

Use this matrix before drafting Results or Discussion. A claim may use the
stronger wording only when every evidence condition in that row is satisfied.

| Intended claim | Required evidence | Safe wording |
|---|---|---|
| SCISSORS identified candidate fine states | Prespecified candidate logic, silhouette table, fine-state table, markers | "SCISSORS prioritized candidate subclusters..." |
| Fine states are stable | Multi-seed ARI/NMI and state Jaccard pass prespecified thresholds | "Candidate states were stable across the prespecified reruns..." |
| A state differs by donor condition | Donor x state summary and donor-unit test with FDR | "The donor-level selected fraction differed..." |
| Cells are associated with the bulk phenotype | Scissor family/coding, alpha/lambda, selected cells, reliability test | "Scissor selected cells associated with..." |
| A cell-level enrichment is statistically donor-independent | Do not make this claim from cell-level Fisher tests | "Cell-level enrichment was descriptive..." |
| A state signature is deconvolutionally identifiable | LODO BayesPrism thresholds passed | "Held-out-donor simulations supported state-level separability..." |
| State abundance is validated in an external cohort | Distinct bulk cohort, frozen signature, external fraction model, FDR | "In an independent bulk cohort..." |
| The state is independently replicated in single-cell donors | Separate donor-disjoint scRNA/snRNA analysis | "Candidate markers recurred in an independent single-cell cohort..." |
| The state is causal | Perturbation, mediation, or a design meeting causal assumptions | Use "associated" unless causal evidence exists |

## Evidence-level reporting

Use the runner's per-state E1–E5 table. The levels are not a total score and must
not be converted into an automatic “new cell type confirmed” label:

- E1: algorithm candidate discovery;
- E2: internal parameter stability and donor support;
- E3: independent single-cell replication;
- E4: independent bulk deconvolution/validation;
- E5: orthogonal spatial, protein, or functional evidence.

Discovery LODO is a conditional custom internal audit that reuses inherited
preprocessing and broad labels. Deconvolution LODO is a frozen-label
proportion-identifiability audit with explicit missing-state coverage penalties.
Neither supplies E3/E4/E5 without the corresponding independent data.

## Prohibited substitutions

- Do not call permutation reliability or multi-seed stability "external
  validation."
- Do not call training-cohort deconvolution "independent confirmation."
- Do not treat a CIBERSORTx fit P value as a phenotype-association p value.
- Do not report absolute-mode values as cell fractions.
- Do not infer significance from cell counts pooled across donors.
- Do not call a silhouette threshold evidence that a novel biological cell type
  exists.
- Do not convert "no independent cohort was available" into a reproducibility
  conclusion.

## Suggested Results structure

1. Data audit, reference scope, donor/sample separation.
2. SCISSORS candidate discovery and stability.
3. Scissor phenotype coding, selection, and internal reliability.
4. Barcode reconciliation and donor-level state association.
5. Signature construction and leave-one-donor-out identifiability.
6. External bulk validation, if available.
7. Orthogonal evidence and residual uncertainty.

## Minimum numerical reporting

- Number of donors/samples before and after exclusions.
- Number of cells entering each stage.
- SCISSORS grid, seeds, ARI/NMI, Jaccard, and state sizes.
- Scissor family, positive class, alpha sequence, selected alpha/lambda,
  selected percentage, reliability p value/resolution.
- Donor tests: unit definition, group counts, effect, CI where applicable, raw
  p, and FDR.
- LODO: donors held out, mixtures per donor, truth range, per-state correlation,
  RMSE, MAE, and bias.
- External model: transform, covariates, effect size, CI, p value, FDR, and
  evidence label.
