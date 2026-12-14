#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args_all[grepl("^--file=", args_all)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[[1]])) else getwd()
source(file.path(script_dir, "r_utils.R"))

config <- read_config()
required <- c(
  "cohort", "single_cell_rds", "mixture_path", "output_dir",
  "bulk_orientation", "assay", "cell_type_column", "cell_state_column",
  "species", "min_cells_per_state", "output_mode", "signature_frozen",
  "signature_definition_path", "reference_scale", "mixture_scale",
  "allow_linear_input"
)
missing <- required[vapply(required, function(x) is.null(config[[x]]), logical(1))]
if (length(missing)) fail("BayesPrism config is missing: ", paste(missing, collapse = ", "))
if (!config$cohort %in% c("scissor_training", "external_validation")) {
  fail("cohort must be scissor_training or external_validation")
}
if (!identical(config$output_mode, "posterior_fraction")) {
  fail("BayesPrism output_mode must be posterior_fraction")
}
if (!isTRUE(config$signature_frozen)) {
  fail("BayesPrism signature_frozen must be true")
}
allowed_scales <- c(
  "raw_counts", "linear_nonnegative", "log_expression",
  "normalized_microarray", "unknown"
)
reference_scale <- as.character(config$reference_scale)
mixture_scale <- as.character(config$mixture_scale)
if (!reference_scale %in% allowed_scales || !mixture_scale %in% allowed_scales) {
  fail("unsupported reference_scale or mixture_scale")
}
if (reference_scale %in% c("log_expression", "normalized_microarray", "unknown") ||
    mixture_scale %in% c("log_expression", "normalized_microarray", "unknown")) {
  fail(
    "v5.2 BayesPrism requires raw counts in count.matrix mode; ",
    "log/RMA-normalized/unknown and linear/GEP inputs are blocked"
  )
}
if (!identical(reference_scale, "raw_counts")) {
  fail(
    "v5.2 BayesPrism adapter supports only raw_counts reference input; ",
    "linear_nonnegative/GEP reference mode is not implemented"
  )
}
if (!identical(mixture_scale, "raw_counts")) {
  fail(
    "v5.2 BayesPrism adapter requires raw_counts mixture input in count.matrix mode; ",
    "linear/GEP mixture support is not implemented"
  )
}
signature_definition_path <- normalizePath(
  config$signature_definition_path,
  mustWork = TRUE
)
if (!is.null(config$signature_matrix_path) &&
    length(config$signature_matrix_path) &&
    !is.na(config$signature_matrix_path) &&
    nzchar(as.character(config$signature_matrix_path))) {
  fail(
    "signature_matrix_path is recorded but this adapter has no audited ",
    "implementation that consumes it; do not claim it was used"
  )
}

require_packages(c("Seurat", "SeuratObject", "BayesPrism", "Matrix"))
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(BayesPrism)
  library(Matrix)
})

out_dir <- normalizePath(config$output_dir, mustWork = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
existing <- list.files(out_dir, all.files = FALSE, no.. = TRUE)
if (length(existing)) fail("BayesPrism output directory is not empty: ", out_dir)

started <- clock_seconds()
seu <- readRDS(normalizePath(config$single_cell_rds, mustWork = TRUE))
if (!inherits(seu, "Seurat")) fail("single_cell_rds must contain a Seurat object")
if (!config$cell_type_column %in% colnames(seu@meta.data)) {
  fail("cell type column not found: ", config$cell_type_column)
}
if (!config$cell_state_column %in% colnames(seu@meta.data)) {
  fail("cell state column not found: ", config$cell_state_column)
}

cell_type <- as.character(seu@meta.data[[config$cell_type_column]])
cell_state <- as.character(seu@meta.data[[config$cell_state_column]])
if (any(is.na(cell_type) | cell_type == "")) fail("blank cell type label")
if (any(is.na(cell_state) | cell_state == "")) fail("blank cell state label")
if (anyDuplicated(colnames(seu))) fail("single-cell object has duplicate cell IDs")

signature_definition <- read_delim(
  signature_definition_path,
  config$delimiter %||% "auto"
)
if (!all(c("state", "gene") %in% colnames(signature_definition))) {
  fail("signature definition requires state and gene columns")
}
if (any(is.na(signature_definition$state) | signature_definition$state == "") ||
    any(is.na(signature_definition$gene) | signature_definition$gene == "")) {
  fail("signature definition contains blank state/gene IDs")
}
unknown_signature_states <- setdiff(
  unique(as.character(signature_definition$state)),
  unique(cell_state)
)
if (length(unknown_signature_states)) {
  fail(
    "signature contains states absent from cell_state_column: ",
    paste(unknown_signature_states, collapse = ", ")
  )
}
if (anyDuplicated(signature_definition[, c("state", "gene"), drop = FALSE])) {
  fail("signature definition contains duplicated state-gene pairs")
}

state_type <- unique(data.frame(state = cell_state, type = cell_type))
if (anyDuplicated(state_type$state)) {
  fail("a cell state is assigned to multiple cell types")
}

min_cells <- as.integer(config$min_cells_per_state)
state_counts <- table(cell_state)
short_states <- names(state_counts)[state_counts < min_cells]
if (length(short_states)) {
  action <- tolower(as.character(config$underrepresented_state_action %||% "fail"))
  if (identical(action, "collapse_to_parent")) {
    for (state in short_states) {
      parent <- state_type$type[state_type$state == state][[1]]
      cell_state[cell_state == state] <- paste0(parent, "__rare_collapsed")
    }
    state_type <- unique(data.frame(state = cell_state, type = cell_type))
    state_counts <- table(cell_state)
    still_short <- names(state_counts)[state_counts < min_cells]
    if (length(still_short)) {
      fail(
        "states remain below min_cells_per_state after collapse: ",
        paste(still_short, collapse = ", ")
      )
    }
  } else {
    fail(
      "cell states below min_cells_per_state=", min_cells, ": ",
      paste0(short_states, " (", as.integer(state_counts[short_states]), ")", collapse = ", ")
    )
  }
}
unknown_after_collapse <- setdiff(
  unique(as.character(signature_definition$state)),
  unique(cell_state)
)
if (length(unknown_after_collapse)) {
  fail(
    "signature states are unavailable after underrepresented-state handling: ",
    paste(unknown_after_collapse, collapse = ", ")
  )
}

counts <- tryCatch(
  GetAssayData(seu, assay = config$assay, layer = "counts"),
  error = function(e) GetAssayData(seu, assay = config$assay, slot = "counts")
)
if (is.null(rownames(counts)) || anyDuplicated(rownames(counts))) {
  fail("single-cell counts require unique gene IDs")
}
if (!inherits(counts, "dgCMatrix")) counts <- as(counts, "dgCMatrix")
if (is.null(colnames(counts)) || !identical(colnames(counts), colnames(seu))) {
  fail("single-cell counts columns do not exactly match Seurat cell order")
}
reference_values <- if (inherits(counts, "sparseMatrix")) counts@x else as.vector(counts)
if (any(!is.finite(reference_values)) || any(reference_values < 0)) {
  fail("BayesPrism reference counts contain negative or non-finite values")
}
if (identical(reference_scale, "raw_counts") &&
    any(abs(reference_values - round(reference_values)) > 1e-8)) {
  fail(
    "reference_scale=raw_counts but the reference matrix is not integer-like; ",
    "do not auto-back-transform or silently reinterpret normalized values"
  )
}
reference <- Matrix::t(counts)

mixture_table <- read_delimited(
  normalizePath(config$mixture_path, mustWork = TRUE),
  config$delimiter %||% "auto"
)
if (identical(config$bulk_orientation, "genes_by_samples")) {
  genes <- trimws(as.character(mixture_table[[1]]))
  if (anyDuplicated(genes)) fail("bulk mixture contains duplicate gene IDs")
  genes_by_samples <- as.matrix(mixture_table[, -1, drop = FALSE])
  storage.mode(genes_by_samples) <- "numeric"
  rownames(genes_by_samples) <- genes
  colnames(genes_by_samples) <- trimws(colnames(mixture_table)[-1])
  mixture <- Matrix::t(genes_by_samples)
  mixture <- as.matrix(mixture)
} else if (identical(config$bulk_orientation, "samples_by_genes")) {
  mixture <- as.matrix(mixture_table[, -1, drop = FALSE])
  storage.mode(mixture) <- "numeric"
  rownames(mixture) <- trimws(as.character(mixture_table[[1]]))
  colnames(mixture) <- trimws(colnames(mixture_table)[-1])
  if (anyDuplicated(colnames(mixture))) {
    fail("bulk mixture contains duplicate gene IDs")
  }
} else {
  fail("unsupported bulk_orientation: ", config$bulk_orientation)
}
if (any(!is.finite(mixture)) || any(mixture < 0)) {
  fail("bulk mixture must contain finite, nonnegative counts")
}
if (identical(mixture_scale, "raw_counts") &&
    any(abs(mixture - round(mixture)) > 1e-8)) {
  fail(
    "mixture_scale=raw_counts but the bulk mixture is not integer-like; ",
    "log/RMA/normalized values must not be passed to BayesPrism as counts"
  )
}
if (anyDuplicated(rownames(mixture))) fail("duplicate mixture sample IDs")

species <- as.character(config$species)
cleanup <- isTRUE(config$cleanup_genes)
removed_groups <- as_character_vector(config$gene_groups_to_remove)
if (cleanup) {
  reference <- BayesPrism::cleanup.genes(
    input = reference,
    input.type = "count.matrix",
    species = species,
    gene.group = removed_groups,
    exp.cells = 1
  )
  mixture <- BayesPrism::cleanup.genes(
    input = mixture,
    input.type = "GEP",
    species = species,
    gene.group = removed_groups,
    exp.cells = 1
  )
}

shared_genes <- intersect(colnames(reference), colnames(mixture))
if (length(shared_genes) < 100L) {
  fail("fewer than 100 shared genes remain after cleanup and alignment")
}
signature_genes <- unique(as.character(signature_definition$gene))
shared_signature_genes <- intersect(signature_genes, shared_genes)
if (length(shared_signature_genes) < 10L) {
  fail(
    "fewer than 10 signature genes are present in both reference and mixture; ",
    "check gene ID mapping or signature definition"
  )
}
if (length(shared_signature_genes) < 0.8 * length(signature_genes)) {
  warning(
    "less than 80% of signature genes map to the reference/mixture gene universe"
  )
}
reference <- reference[, shared_genes, drop = FALSE]
mixture <- mixture[, shared_genes, drop = FALSE]

malignant_key <- config$malignant_key
if (is.null(malignant_key) || length(malignant_key) == 0L ||
    is.na(malignant_key) || identical(as.character(malignant_key), "")) {
  malignant_key <- NULL
} else {
  malignant_key <- as.character(malignant_key)
  if (!malignant_key %in% cell_type) {
    fail("malignant_key is not present in cell_type_column")
  }
}

prism <- BayesPrism::new.prism(
  reference = reference,
  mixture = mixture,
  input.type = "count.matrix",
  cell.type.labels = cell_type,
  cell.state.labels = cell_state,
  key = malignant_key,
  outlier.cut = as.numeric(config$outlier_cut %||% 0.01),
  outlier.fraction = as.numeric(config$outlier_fraction %||% 0.1)
)

gibbs_control <- list(
  chain.length = as.integer(config$chain_length %||% 1000L),
  burn.in = as.integer(config$burn_in %||% 500L),
  thinning = as.integer(config$thinning %||% 2L),
  seed = as.integer(config$gibbs_seed %||% 123L)
)
opt_control <- list(n.cores = max(1L, as.integer(config$n_cores %||% 1L)))

fit <- BayesPrism::run.prism(
  prism = prism,
  n.cores = max(1L, as.integer(config$n_cores %||% 1L)),
  update.gibbs = TRUE,
  gibbs.control = gibbs_control,
  opt.control = opt_control
)
save_rds_atomic(fit, file.path(out_dir, "bayesprism_model.rds"))

write_theta <- function(theta, path) {
  data <- data.frame(
    sample_id = rownames(theta),
    theta,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  write_tsv_noquote(data, path)
}

theta_state_first <- BayesPrism::get.fraction(
  bp = fit, which.theta = "first", state.or.type = "state"
)
theta_type_first <- BayesPrism::get.fraction(
  bp = fit, which.theta = "first", state.or.type = "type"
)
theta_type_final <- BayesPrism::get.fraction(
  bp = fit, which.theta = "final", state.or.type = "type"
)
write_theta(theta_state_first, file.path(out_dir, "fractions_state_first.tsv"))
write_theta(theta_type_first, file.path(out_dir, "fractions_type_first.tsv"))
write_theta(theta_type_final, file.path(out_dir, "fractions_type_final.tsv"))

write_theta(
  fit@posterior.initial.cellState@theta.cv,
  file.path(out_dir, "cv_state_first.tsv")
)
write_theta(
  fit@posterior.initial.cellType@theta.cv,
  file.path(out_dir, "cv_type_first.tsv")
)
if (!is.null(fit@posterior.theta_f)) {
  write_theta(
    fit@posterior.theta_f@theta.cv,
    file.path(out_dir, "cv_type_final.tsv")
  )
}

write_stage_metadata(
  file.path(out_dir, "deconvolution_metadata.json"),
  list(
    status = "complete",
    stage = "BayesPrism",
    cohort = config$cohort,
    output_mode = config$output_mode,
    value_semantics = "posterior fractions; not absolute cell counts",
    analysis_id = config$analysis_id,
    manifest_sha256 = config$manifest_sha256,
    script_sha256 = config$script_sha256,
    config_path = attr(config, "config_path"),
    elapsed_seconds = clock_seconds() - started,
    reference_cells = ncol(seu),
    mixture_samples = nrow(mixture),
    reference_scale = reference_scale,
    mixture_scale = mixture_scale,
    input_type = "count.matrix",
    reference_input_mode = "raw_count_cells_by_genes",
    mixture_input_mode = "raw_count_samples_by_genes",
    feature_filter_applied = FALSE,
    signature_matrix_used = FALSE,
    signature_definition_role = "state_marker_annotation",
    linear_input_supported = FALSE,
    gep_input_supported = FALSE,
    allow_linear_input = isTRUE(config$allow_linear_input),
    input_scale_note = "No automatic inverse/log transform is performed.",
    shared_genes = length(shared_genes),
    signature_gene_count = length(signature_genes),
    signature_genes_present = length(shared_signature_genes),
    signature_definition_path = signature_definition_path,
    signature_definition_rows = nrow(signature_definition),
    signature_definition_states = as.list(table(signature_definition$state)),
    signature_matrix_path = config$signature_matrix_path,
    signature_use = "state labels frozen from signature definition; full count reference used by BayesPrism unless a separate audited feature-filter mode is implemented",
    cell_state_counts = as.list(table(cell_state)),
    cell_type_counts = as.list(table(cell_type)),
    collapsed_underrepresented_states = short_states,
    malignant_key = malignant_key,
    clean_genes = cleanup,
    removed_gene_groups = removed_groups,
    gibbs_control = gibbs_control,
    opt_control = opt_control,
    fraction_contracts = list(
      fractions_state_first.tsv = "initial Gibbs posterior, fine cell states",
      fractions_type_first.tsv = "initial Gibbs posterior, cell types",
      fractions_type_final.tsv = "final Gibbs posterior, cell types"
    ),
    package_versions = package_versions(c("R", "Seurat", "BayesPrism")),
    warnings = character()
  )
)
