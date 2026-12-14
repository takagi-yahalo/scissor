#!/usr/bin/env Rscript
# Inspect whether a serialized Seurat object satisfies the legacy object contract
# used by the audited official Scissor source. This script does not mutate the object.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript scripts/inspect_seurat_for_scissor.R <object.rds> [output.txt]")
rds_path <- normalizePath(args[[1]], mustWork = TRUE)
out_path <- if (length(args) >= 2) args[[2]] else "scissor_seurat_object_audit.txt"
obj <- readRDS(rds_path)

lines <- c(paste0("Object: ", rds_path), paste0("Class: ", paste(class(obj), collapse = ", ")))
issues <- character()
if (!inherits(obj, "Seurat")) stop("Input is not a Seurat object.")

assays <- tryCatch(names(obj@assays), error = function(e) character())
lines <- c(lines, paste0("Assays: ", paste(assays, collapse = ", ")))
if (!"RNA" %in% assays) issues <- c(issues, "Missing assay named RNA.")

if ("RNA" %in% assays) {
  assay <- obj[["RNA"]]
  assay_class <- paste(class(assay), collapse = ",")
  slots <- tryCatch(methods::slotNames(assay), error = function(e) character())
  lines <- c(lines, paste0("RNA assay class: ", assay_class), paste0("RNA assay slots: ", paste(slots, collapse = ", ")))
  if ("data" %in% slots) {
    expr <- tryCatch(methods::slot(assay, "data"), error = function(e) NULL)
    if (is.null(expr)) {
      issues <- c(issues, "Legacy RNA@data slot exists but could not be read.")
    } else {
      lines <- c(lines, paste0("RNA@data dimensions: ", paste(dim(expr), collapse = " x ")))
      if (is.null(colnames(expr)) || anyDuplicated(colnames(expr))) issues <- c(issues, "RNA@data cell column names are missing or duplicated.")
      if (is.null(rownames(expr)) || anyDuplicated(rownames(expr))) issues <- c(issues, "RNA@data gene row names are missing or duplicated.")
      if (!is.null(colnames(expr)) && !identical(colnames(expr), colnames(obj))) issues <- c(issues, "RNA@data cell-column order does not exactly match Seurat object cell order.")
      expr_values <- if (inherits(expr, "sparseMatrix")) expr@x else as.vector(expr)
      if (any(!is.finite(expr_values))) issues <- c(issues, "RNA@data contains non-finite values.")
    }
  } else {
    layers <- tryCatch(SeuratObject::Layers(assay), error = function(e) character())
    lines <- c(lines, paste0("Assay5 layers (if available): ", paste(layers, collapse = ", ")))
    if ("data" %in% layers) {
      issues <- c(issues, "A data layer exists, but audited Scissor source directly accesses legacy RNA@data slot; layer existence alone is not compatible proof.")
    } else {
      issues <- c(issues, "No legacy RNA@data slot and no data layer detected.")
    }
  }
}

graph_names <- tryCatch(names(obj@graphs), error = function(e) character())
lines <- c(lines, paste0("Graphs: ", paste(graph_names, collapse = ", ")))
if (!"RNA_snn" %in% graph_names) {
  issues <- c(issues, "Missing graph named RNA_snn (required by audited official Scissor object route).")
} else {
  graph <- obj@graphs[["RNA_snn"]]
  graph_rn <- rownames(graph)
  graph_cn <- colnames(graph)
  lines <- c(lines, paste0("RNA_snn dimensions: ", paste(dim(graph), collapse = " x ")))
  if (is.null(graph_rn) || is.null(graph_cn)) issues <- c(issues, "RNA_snn graph row/column names are missing.")
  if (!is.null(graph_rn) && !is.null(graph_cn) && !identical(graph_rn, graph_cn)) issues <- c(issues, "RNA_snn row and column names/order differ.")
  if ("RNA" %in% assays && "data" %in% tryCatch(methods::slotNames(obj[["RNA"]]), error = function(e) character())) {
    expr <- methods::slot(obj[["RNA"]], "data")
    if (!is.null(colnames(expr)) && !identical(colnames(expr), graph_rn)) issues <- c(issues, "RNA@data cell-column order does not exactly match RNA_snn node order.")
  }
  if (nrow(graph) != ncol(obj) || ncol(graph) != ncol(obj)) issues <- c(issues, "RNA_snn graph dimensions differ from number of cells in Seurat object.")
  if (!is.null(graph_rn) && !identical(graph_rn, colnames(obj))) issues <- c(issues, "RNA_snn node order does not exactly match Seurat object cell order.")
}

lines <- c(lines, "", if (length(issues)) "STATUS: FAIL" else "STATUS: PASS", if (length(issues)) paste0("- ", issues) else "All checked legacy object requirements passed.")
writeLines(lines, out_path, useBytes = TRUE)
cat(paste(lines, collapse = "\n"), "\n")
if (length(issues)) quit(status = 1)
