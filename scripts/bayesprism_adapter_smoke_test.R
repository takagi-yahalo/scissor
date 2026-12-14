#!/usr/bin/env Rscript
# Execute the production BayesPrism adapter on a small synthetic fixture.
# This is intentionally separate from bayesprism_smoke_test.R, which tests the
# upstream package directly and does not exercise the adapter contract.
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args_all[grepl("^--file=", args_all)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[[1]])) else getwd()
requireNamespace("Seurat", quietly = TRUE) ||
  stop("Seurat is required for the BayesPrism adapter smoke test")
requireNamespace("jsonlite", quietly = TRUE) ||
  stop("jsonlite is required for the BayesPrism adapter smoke test")

set.seed(20261112)
n_genes <- 140L
n_per_state <- 6L
cell_ids <- paste0("cell_", seq_len(n_per_state * 2L))
state <- rep(c("state_a", "state_b"), each = n_per_state)
cell_type <- c(rep("type_a", n_per_state), rep("type_b", n_per_state))
counts <- matrix(
  stats::rpois(n_genes * length(cell_ids), lambda = 2),
  nrow = n_genes,
  dimnames = list(paste0("gene_", seq_len(n_genes)), cell_ids)
)
counts[seq_len(12), state == "state_a"] <-
  counts[seq_len(12), state == "state_a"] + 20L
counts[13:24, state == "state_b"] <-
  counts[13:24, state == "state_b"] + 20L
seu <- Seurat::CreateSeuratObject(
  counts = methods::as(Matrix::Matrix(counts, sparse = TRUE), "dgCMatrix")
)
seu$cell_type <- cell_type
seu$cell_state <- state

work <- tempfile("bayesprism_adapter_")
dir.create(work, recursive = TRUE, showWarnings = FALSE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)
reference_path <- file.path(work, "reference.rds")
mixture_path <- file.path(work, "mixture.csv")
signature_path <- file.path(work, "signature.tsv")
output_dir <- file.path(work, "output")
config_path <- file.path(work, "config.json")
saveRDS(seu, reference_path)

mixture <- data.frame(
  gene_id = rownames(counts),
  S1 = as.integer(rowSums(counts[, 1:6]) / 3),
  S2 = as.integer(rowSums(counts[, 7:12]) / 3),
  check.names = FALSE
)
utils::write.csv(mixture, mixture_path, row.names = FALSE)
signature <- data.frame(
  state = rep(c("state_a", "state_b"), each = 12L),
  gene = c(paste0("gene_", 1:12), paste0("gene_", 13:24)),
  direction = rep("up", 24L),
  effect = 1,
  p_adj = 0.01,
  source = "synthetic_adapter_fixture",
  stringsAsFactors = FALSE
)
utils::write.table(
  signature,
  signature_path,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
config <- list(
  analysis_id = "bayesprism-adapter-smoke",
  manifest_sha256 = "synthetic",
  script_sha256 = "synthetic",
  cohort = "scissor_training",
  single_cell_rds = reference_path,
  mixture_path = mixture_path,
  output_dir = output_dir,
  bulk_orientation = "genes_by_samples",
  delimiter = "csv",
  assay = "RNA",
  cell_type_column = "cell_type",
  cell_state_column = "cell_state",
  species = "hs",
  min_cells_per_state = 1,
  underrepresented_state_action = "fail",
  output_mode = "posterior_fraction",
  signature_frozen = TRUE,
  signature_definition_path = signature_path,
  signature_matrix_path = NULL,
  reference_scale = "raw_counts",
  mixture_scale = "raw_counts",
  allow_linear_input = FALSE,
  cleanup_genes = FALSE,
  gene_groups_to_remove = character(),
  malignant_key = NULL,
  outlier_cut = 0.01,
  outlier_fraction = 0.1,
  gibbs_seed = 123,
  chain_length = 30,
  burn_in = 10,
  thinning = 1,
  n_cores = 1
)
jsonlite::write_json(config, config_path, auto_unbox = TRUE, pretty = TRUE)

rscript <- Sys.which("Rscript")
if (!nzchar(rscript)) {
  rscript <- file.path(
    R.home("bin"),
    if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
  )
}
adapter <- file.path(script_dir, "run_bayesprism.R")
result <- system2(
  rscript,
  c(adapter, "--config", config_path),
  stdout = TRUE,
  stderr = TRUE
)
status <- attr(result, "status")
if (!is.null(status) && status != 0L) {
  cat(result, sep = "\n")
  stop("BayesPrism adapter returned a non-zero status")
}
required <- c(
  "bayesprism_model.rds",
  "fractions_state_first.tsv",
  "deconvolution_metadata.json"
)
missing <- required[!file.exists(file.path(output_dir, required))]
if (length(missing)) {
  stop("BayesPrism adapter missing outputs: ", paste(missing, collapse = ", "))
}
cat("BAYESPRISM_ADAPTER_SMOKE_TEST PASS\n")
