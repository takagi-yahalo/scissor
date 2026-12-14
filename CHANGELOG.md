# Changelog

## [5.2.0] - 2026-12-14

### Added

- Source-audited SCISSORS, Scissor, and BayesPrism integration contracts.
- Exact barcode, coefficient, network, and cell-identity checks.
- Donor-aware integration and evidence-level reporting.
- Complete SCISSORS grid, stability, marker, and Discovery LODO audits.
- BayesPrism adapter smoke test and deconvolution LODO coverage checks.
- Python regression tests, JSON Schema validation, and pipeline self-tests.
- Source-traced result, table, and vector figure workflows.

### Changed

- SCISSORS stability is evaluated per run and per baseline state.
- Discovery LODO is explicitly conditional and uses signed marker abstention.
- BayesPrism count-matrix mode accepts raw counts only.
- Repeated-donor Scissor analysis blocks before the official model call unless
  an explicit representative-sample or exploratory policy is selected.
- Optional deconvolution, LODO, and external validation are disabled by default
  in the example manifest.

### Pending

- R package/API smoke tests in a pinned R environment.
- Real-data end-to-end execution.
- Figure visual review.
- CIBERSORTx external execution.
