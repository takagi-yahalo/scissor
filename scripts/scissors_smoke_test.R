#!/usr/bin/env Rscript
# Synthetic software-path test for the audited SCISSORS public workflow.
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1L) args[[1]] else paste0(
  "scissors_smoke_", format(Sys.time(), "%Y%m%d_%H%M%S")
)
if (file.exists(out_dir) && length(list.files(out_dir, all.files = FALSE, no.. = TRUE))) {
  stop("refusing to overwrite non-empty SCISSORS smoke output: ", out_dir)
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

required <- c("SCISSORS", "Seurat", "SeuratObject", "Matrix")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))

set.seed(20261111)
n_gene <- 240L
n_cell <- 120L
genes <- paste0("G", seq_len(n_gene))
cells <- paste0("cell_", sprintf("%03d", seq_len(n_cell)))
broad <- rep(0:2, each = 40L)
base <- matrix(stats::rpois(n_gene * n_cell, lambda = 4), nrow = n_gene)
for (g in 1:40) base[g, broad == 1L] <- base[g, broad == 1L] + 20
for (g in 41:80) base[g, broad == 2L] <- base[g, broad == 2L] + 20
for (g in 81:120) base[g, broad == 0L] <- base[g, broad == 0L] + 10
rownames(base) <- genes
colnames(base) <- cells
counts <- methods::as(Matrix::Matrix(base, sparse = TRUE), "dgCMatrix")

seu <- Seurat::CreateSeuratObject(counts = counts, project = "SCISSORS_smoke", min.cells = 0, min.features = 0)
seu$broad_truth <- factor(broad)
seu <- SCISSORS::PrepareData(
  seurat.object = seu,
  use.sct = FALSE,
  n.HVG = 120,
  use.parallel = FALSE,
  n.cores = 1,
  n.PC = 10,
  which.dim.reduc = c("umap"),
  initial.resolution = 0.5,
  nn.metric = "cosine",
  k.val = 10,
  random.seed = 312
)
if (!"pca" %in% names(seu@reductions) || !"RNA_snn" %in% names(seu@graphs)) {
  stop("PrepareData did not create required PCA/RNA_snn structures")
}

sil_cells <- SCISSORS::ComputeSilhouetteScores(seu, avg = FALSE)
sil_clusters <- SCISSORS::ComputeSilhouetteScores(seu, avg = TRUE)
if (!all(c("Cluster", "Score") %in% colnames(sil_cells))) {
  stop("per-cell silhouette output changed")
}
if (nrow(sil_cells) != ncol(seu) || any(!is.finite(sil_cells$Score))) {
  stop("per-cell silhouette rows/scores invalid")
}

candidate <- as.integer(names(which(sil_clusters < 0.25)))
if (!length(candidate)) candidate <- as.integer(names(sort(sil_clusters))[1])
recluster <- SCISSORS::ReclusterCells(
  seurat.object = seu,
  which.clust = candidate,
  auto = FALSE,
  merge.clusters = FALSE,
  use.parallel = FALSE,
  n.cores = 1,
  n.HVG = 120,
  n.PC = 10,
  redo.embedding = TRUE,
  resolution.vals = c(0.2, 0.4),
  k.vals = c(10),
  cutoff.score = 0.1,
  random.seed = 312
)
if (inherits(recluster, "Seurat")) recluster <- list(recluster)
if (!is.list(recluster) || !all(vapply(recluster, inherits, logical(1), what = "Seurat"))) {
  stop("ReclusterCells did not return Seurat object(s)")
}

integrated <- SCISSORS::IntegrateSubclusters(
  original.object = seu,
  reclust.results = recluster,
  do.plot = FALSE
)
if (!identical(colnames(integrated), colnames(seu))) {
  stop("IntegrateSubclusters changed the barcode namespace/order")
}
if (anyDuplicated(colnames(integrated))) stop("duplicate barcodes after integration")

write.csv(data.frame(
  check = c(
    "prepare_data",
    "silhouette_cells",
    "silhouette_clusters",
    "recluster_return_type",
    "integrate_subclusters",
    "barcode_identity"
  ),
  passed = TRUE
), file.path(out_dir, "scissors_smoke_summary.csv"), row.names = FALSE)
writeLines(capture.output(utils::sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
saveRDS(integrated, file.path(out_dir, "synthetic_scissors_object.rds"))
cat("SCISSORS SYNTHETIC SMOKE TEST COMPLETED.\nOutput: ", normalizePath(out_dir), "\n", sep = "")
