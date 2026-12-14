#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args_all[grepl("^--file=", args_all)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[[1]])) else getwd()
source(file.path(script_dir, "r_utils.R"))

config <- read_config()
required <- c(
  "single_cell_rds", "output_dir", "assay", "expression_layer",
  "reference_scope"
)
missing <- required[vapply(required, function(x) is.null(config[[x]]), logical(1))]
if (length(missing)) fail("reference config is missing: ", paste(missing, collapse = ", "))
require_packages(c("Seurat", "SeuratObject", "Matrix"))
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
})

out_dir <- normalizePath(config$output_dir, mustWork = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (length(list.files(out_dir, all.files = FALSE, no.. = TRUE))) {
  fail("reference output directory is not empty: ", out_dir)
}
started <- clock_seconds()
seu <- readRDS(normalizePath(config$single_cell_rds, mustWork = TRUE))
if (!inherits(seu, "Seurat")) fail("single_cell_rds must contain a Seurat object")
if (!config$assay %in% names(seu@assays)) fail("configured assay is absent")
if (anyDuplicated(colnames(seu))) fail("duplicate single-cell barcodes")
before <- ncol(seu)
scope <- as.character(config$reference_scope)
filter_method <- "none"

if (identical(scope, "discovery_only")) {
  cell_id_path <- config$discovery_cell_ids_path
  donor_ids <- as_character_vector(config$discovery_donor_ids)
  if (!is.null(cell_id_path) && length(cell_id_path) && !is.na(cell_id_path)) {
    ids <- read_delimited(normalizePath(cell_id_path, mustWork = TRUE), "auto")
    id_columns <- c("cell_id", "cell", "barcode")
    matches <- which(tolower(colnames(ids)) %in% id_columns)
    id_column <- if (length(matches)) colnames(ids)[matches[[1]]] else colnames(ids)[[1]]
    keep_ids <- unique(trimws(as.character(ids[[id_column]])))
    missing_ids <- setdiff(keep_ids, colnames(seu))
    if (length(missing_ids)) {
      fail("discovery cell-ID file contains cells absent from Seurat: ",
           paste(head(missing_ids, 10), collapse = ", "))
    }
    seu <- subset(seu, cells = keep_ids)
    filter_method <- "explicit_discovery_cell_ids"
  } else if (length(donor_ids)) {
    donor_column <- as.character(config$donor_id_column)
    if (!donor_column %in% colnames(seu@meta.data)) {
      fail("single-cell donor column not found: ", donor_column)
    }
    observed_donors <- unique(as.character(seu@meta.data[[donor_column]]))
    missing_donors <- setdiff(donor_ids, observed_donors)
    if (length(missing_donors)) {
      fail("declared discovery donors are absent from Seurat: ",
           paste(missing_donors, collapse = ", "))
    }
    keep_cells <- colnames(seu)[
      as.character(seu@meta.data[[donor_column]]) %in% donor_ids
    ]
    seu <- subset(seu, cells = keep_cells)
    filter_method <- paste0("discovery_donors:", paste(donor_ids, collapse = ","))
  } else {
    fail("discovery_only scope requires donor IDs or an explicit cell-ID file")
  }
} else if (identical(scope, "external_outcome_blind")) {
  rationale <- trimws(as.character(config$scope_rationale %||% ""))
  if (!nzchar(rationale)) fail("external_outcome_blind requires a rationale")
  filter_method <- "external_outcome_blind"
} else {
  fail("unsupported reference scope: ", scope)
}

if (ncol(seu) < 3L) fail("fewer than three reference cells remain")
compat <- coerce_seurat_v3_compatible(
  seu,
  assay = config$assay,
  n_hvg = as.integer(config$n_hvg %||% 3000L),
  preprocessing = config$compatibility %||% list()
)
seu <- compat$object
if (!config$expression_layer %in% c("data", "counts")) {
  fail("expression_layer must be data or counts")
}
save_rds_atomic(seu, file.path(out_dir, "reference_object.rds"))

donor_counts <- NULL
if (!is.null(config$donor_id_column) &&
    length(config$donor_id_column) &&
    config$donor_id_column %in% colnames(seu@meta.data)) {
  donor_counts <- as.list(table(seu@meta.data[[config$donor_id_column]]))
}
write_stage_metadata(
  file.path(out_dir, "stage_metadata.json"),
  list(
    status = "complete",
    stage = "reference_preparation",
    analysis_id = config$analysis_id,
    manifest_sha256 = config$manifest_sha256,
    script_sha256 = config$script_sha256,
    config_path = attr(config, "config_path"),
    elapsed_seconds = clock_seconds() - started,
    reference_scope = scope,
    filter_method = filter_method,
    cells_before = before,
    cells_after = ncol(seu),
    donor_counts = donor_counts,
    seurat_v3_compatibility_rebuild = compat$rebuilt,
    compatibility_adapter = compat$adapter,
    compatibility_preprocessing = compat$preprocessing,
    package_versions = package_versions(c("R", "Seurat")),
    session = list(R.version.string = R.version.string, platform = R.version$platform)
  )
)
