# SCISSORS + Scissor integrated analysis Skill

An independent Codex Skill for leakage-aware integration of SCISSORS fine-state
discovery, official Scissor bulk-phenotype cell selection, exact-barcode
integration, donor-aware statistics, optional deconvolution, leave-one-donor-out
audits, external validation, and paper-ready result/figure generation.

This repository is an analyst-designed integration. It is not an official
SCISSORS, Scissor, or BayesPrism project, and the sequence is not a single
jointly published algorithm.

## Status

- Skill structure and Python orchestration: tested.
- JSON Schema and pipeline guard: tested.
- SCISSORS, Scissor, and BayesPrism R runtime: **PENDING** in the authoring
  environment.
- Real-data end-to-end analysis, rendered figures, and CIBERSORTx execution:
  **PENDING**.

Do not describe the R paths as production-validated until the included smoke
tests pass in a pinned R environment.

## Install

Clone directly into the Codex skills directory:

```powershell
git clone https://github.com/takagi-yahalo/scissor.git `
  "$HOME\.codex\skills\scissors-scissor-analysis"
```

Or copy this repository into a project skill directory:

```powershell
Copy-Item -Recurse . <project>\.agents\skills\scissors-scissor-analysis
```

## Workflow

The Skill supports these justified branches:

- `scissors_only`: outcome-blind fine-state discovery;
- `scissor_only`: bulk-phenotype-guided cell selection;
- `combined_parallel`: SCISSORS and Scissor on a shared prespecified reference,
  followed by exact-barcode integration;
- `combined_conditional`: Scissor on a SCISSORS-derived object, explicitly
  labelled post-state-selection analysis;
- optional deconvolution, LODO identifiability checks, external validation, and
  source-traced figures.

The official Scissor CV unit is a bulk sample, not a donor. Repeated donors block
the default path before model fitting unless a representative-sample policy or a
separately labelled exploratory/custom grouped-CV analysis is explicitly used.

## Preflight and tests

```powershell
$env:PYTHONUTF8 = "1"
python -m unittest discover -s tests -v
python scripts/pipeline_guard.py self-test
python scripts/smoke_test.py
```

Run the pinned API audit and R smoke tests before a production analysis:

```powershell
Rscript scripts/inspect_public_apis.R provenance/api_audit
Rscript scripts/scissor_smoke_test.R --families=binomial
Rscript scripts/scissors_smoke_test.R
Rscript scripts/bayesprism_adapter_smoke_test.R
Rscript tests/test_global_matching.R
```

Run Gaussian and Cox Scissor smoke paths when those outcomes are used.

## Scientific boundaries

- `cutoff` is a selected-cell proportion criterion, not a significance threshold.
- `reliability.test()` and stability analyses are internal evidence, not
  independent validation.
- Cells are not biological replicates; inferential claims use donor-aware
  summaries or models.
- Relative fractions, posterior fractions, absolute scores, and cell-level
  correlations are distinct quantities.
- Deconvolution cannot discover a cell state absent from or indistinguishable
  in the reference.
- Discovery LODO is conditional unless preprocessing, graph, and broad labels
  are rebuilt inside every fold.
- E1/E2 evidence does not automatically confirm a new cell type.

## Source and licensing

Upstream source code is not vendored. Pinned repositories and commits are
recorded in [`assets/source_lock.json`](assets/source_lock.json), with licensing
and attribution in [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).

This repository is distributed under GPL-3.0-or-later. If you redistribute
adapters together with the upstream Scissor or BayesPrism packages, review the
upstream license terms and preserve their notices.

## Citation

If you use this workflow, cite the original SCISSORS, Scissor, and BayesPrism
papers listed in [`CITATION.cff`](CITATION.cff), in addition to this repository
when appropriate.

## Disclaimer

This is research software. It is not a medical device, clinical diagnostic
system, or substitute for expert statistical and biological review.
