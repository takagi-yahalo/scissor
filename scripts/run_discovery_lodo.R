#!/usr/bin/env Rscript
# Custom discovery-LODO audit. The state discovery, marker selection and
# signature construction are repeated inside each held-out-donor fold.
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args_all[grepl("^--file=", args_all)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[[1]])) else getwd()
source(file.path(script_dir, "r_utils.R"))

config <- read_config()
required <- c(
  "single_cell_rds", "output_dir", "assay", "broad_cluster_column",
  "cell_type_column", "donor_id_column", "pca_reduction", "graph_name",
  "n_hvg", "n_pc", "candidate_clusters", "merge_clusters", "k_vals",
  "resolution_vals", "cutoff_score", "random_seed", "baseline_signature_path",
  "min_folds_with_state", "min_median_signature_jaccard"
)
missing <- required[vapply(required, function(x) is.null(config[[x]]), logical(1))]
if (length(missing)) fail("discovery LODO config is missing: ", paste(missing, collapse = ", "))
require_packages(c("Seurat", "SeuratObject", "SCISSORS", "Matrix"))
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(SCISSORS)
  library(Matrix)
})

out_dir <- normalizePath(config$output_dir, mustWork = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (length(list.files(out_dir, all.files = FALSE, no.. = TRUE))) {
  fail("discovery LODO output directory is not empty: ", out_dir)
}
started <- clock_seconds()
seu <- readRDS(normalizePath(config$single_cell_rds, mustWork = TRUE))
if (!inherits(seu, "Seurat")) fail("single_cell_rds must contain a Seurat object")
for (column in c(
  config$broad_cluster_column, config$cell_type_column, config$donor_id_column
)) {
  if (!column %in% colnames(seu@meta.data)) {
    fail("metadata column not found: ", column)
  }
}
if (anyDuplicated(colnames(seu))) fail("duplicate single-cell barcodes")
donor <- as.character(seu@meta.data[[config$donor_id_column]])
if (any(is.na(donor) | donor == "")) fail("blank donor IDs")
donors <- sort(unique(donor))
if (length(donors) < 3L) fail("discovery LODO requires at least three donors")

baseline_signature <- read_delim(
  normalizePath(config$baseline_signature_path, mustWork = TRUE),
  "auto"
)
if (!all(c("state", "gene") %in% colnames(baseline_signature))) {
  fail("baseline signature requires state and gene columns")
}
lodo_mode <- tolower(as.character(config$lodo_mode %||% "conditional"))
if (!lodo_mode %in% c("conditional", "full_pipeline")) {
  fail("discovery LODO mode must be conditional or full_pipeline")
}
if (identical(lodo_mode, "full_pipeline")) {
  fail(
    "full_pipeline discovery LODO is not implemented in this adapter; ",
    "use conditional mode and do not call it independent discovery validation"
  )
}

k_vals <- assert_finite_numeric(as_numeric_vector(config$k_vals), "k_vals")
r_vals <- assert_finite_numeric(as_numeric_vector(config$resolution_vals), "resolution_vals")
if (!length(k_vals) || !length(r_vals) || any(k_vals <= 0) || any(r_vals <= 0)) {
  fail("discovery LODO requires positive k_vals and resolution_vals")
}
set.seed(as.integer(config$random_seed))

gene_jaccard <- function(a, b) {
  a <- unique(as.character(a))
  b <- unique(as.character(b))
  union_n <- length(union(a, b))
  if (!union_n) 0 else length(intersect(a, b)) / union_n
}

fold_rows <- list()
recovery_rows <- list()
assignment_rows <- list()
for (held_out_donor in donors) {
  train_idx <- which(donor != held_out_donor)
  held_idx <- which(donor == held_out_donor)
  train <- subset(seu, cells = colnames(seu)[train_idx])
  held <- subset(seu, cells = colnames(seu)[held_idx])
  if (ncol(train) < 3L) next

  broad_values <- suppressWarnings(as.integer(as.character(
    train@meta.data[[config$broad_cluster_column]]
  )))
  if (any(is.na(broad_values))) {
    fail("broad_cluster_column must be integer-like in discovery LODO")
  }
  train$seurat_clusters <- factor(broad_values)
  train$broad_cluster <- factor(broad_values)
  Idents(train) <- "seurat_clusters"
  DefaultAssay(train) <- config$assay
  sil <- SCISSORS::ComputeSilhouetteScores(train, dist.metric = "cosine", avg = TRUE)
  candidate_value <- config$candidate_clusters
  if (length(candidate_value) == 1L && identical(as.character(candidate_value), "auto")) {
    candidates <- as.integer(names(which(sil < as.numeric(config$cutoff_score))))
  } else {
    candidates <- as.integer(unlist(candidate_value, use.names = FALSE))
  }
  candidates <- intersect(candidates, unique(broad_values))
  fold_signature <- data.frame(
    state = character(), gene = character(), direction = character(),
    effect = numeric(), p_adj = numeric(), source = character(),
    stringsAsFactors = FALSE
  )
  discovered_states <- character()
  fold_messages <- character()
  reclust <- NULL
  if (length(candidates)) {
    fold_messages <- capture.output({
      reclust <- SCISSORS::ReclusterCells(
        seurat.object = train,
        which.clust = candidates,
        auto = FALSE,
        merge.clusters = isTRUE(config$merge_clusters),
        use.parallel = isTRUE(config$use_parallel),
        n.cores = max(1L, as.integer(config$n_cores %||% 1L)),
        n.HVG = as.integer(config$n_hvg %||% 4000L),
        n.PC = if (identical(as.character(config$n_pc), "auto")) "auto" else as.integer(config$n_pc),
        redo.embedding = TRUE,
        resolution.vals = r_vals,
        k.vals = k_vals,
        cutoff.score = as.numeric(config$cutoff_score),
        random.seed = as.integer(config$random_seed)
      )
    }, type = "output")
    integrated <- if (inherits(reclust, "Seurat")) {
      SCISSORS::IntegrateSubclusters(
        original.object = train,
        reclust.results = reclust,
        do.plot = FALSE
      )
    } else {
      SCISSORS::IntegrateSubclusters(
        original.object = train,
        reclust.results = reclust,
        do.plot = FALSE
      )
    }
    if ("seurat_clusters_original" %in% colnames(integrated@meta.data)) {
      states <- paste0(
        "broad_", as.character(integrated$seurat_clusters_original),
        "__fine_", as.character(integrated$seurat_clusters)
      )
    } else {
      states <- paste0("broad_", as.character(integrated$seurat_clusters))
    }
    integrated$scissors_state <- states
    discovered_states <- unique(as.character(states))
    if (length(discovered_states) > 1L) {
      markers <- SCISSORS::FindSpecificMarkers(
        seurat.object = integrated,
        assay.use = config$assay,
        slot.use = "data",
        ident.use = "scissors_state",
        de.method = "wilcox",
        perc.cutoff = as.numeric(config$marker_perc_cutoff %||% 0.9),
        log2fc.cutoff = as.numeric(config$marker_log2fc_cutoff %||% 0.25),
        fdr.cutoff = as.numeric(config$marker_fdr_cutoff %||% 0.05),
        min.pct = as.numeric(config$marker_min_pct %||% 0.25)
      )
      if (nrow(markers) && all(c("cluster", "gene", "avg_log2FC", "p_val_adj") %in%
                              colnames(markers))) {
        keep <- is.finite(markers$avg_log2FC) &
          is.finite(markers$p_val_adj) &
          markers$p_val_adj < as.numeric(config$marker_fdr_cutoff %||% 0.05) &
          abs(markers$avg_log2FC) >= as.numeric(config$marker_log2fc_cutoff %||% 0.25)
        fold_signature <- data.frame(
          state = as.character(markers$cluster[keep]),
          gene = as.character(markers$gene[keep]),
          direction = ifelse(markers$avg_log2FC[keep] > 0, "up", "down"),
          effect = as.numeric(markers$avg_log2FC[keep]),
          p_adj = as.numeric(markers$p_val_adj[keep]),
          source = "discovery_lodo_FindSpecificMarkers",
          stringsAsFactors = FALSE
        )
      }
    }
  }
  fold_signature_path <- file.path(
    out_dir, paste0("fold_signature_", gsub("[^A-Za-z0-9_.-]", "_", held_out_donor), ".tsv")
  )
  write_tsv_noquote(fold_signature, fold_signature_path)

  baseline_states <- sort(unique(as.character(baseline_signature$state)))
  fold_states <- sort(unique(as.character(fold_signature$state)))
  signature_states <- fold_states
  recovery_best <- setNames(rep(0, length(baseline_states)), baseline_states)
  if (length(baseline_states) && length(fold_states)) {
    recovery_weights <- matrix(
      0,
      nrow = length(baseline_states),
      ncol = length(fold_states),
      dimnames = list(baseline_states, fold_states)
    )
    for (baseline_state in baseline_states) {
      baseline_genes <- baseline_signature$gene[
        baseline_signature$state == baseline_state
      ]
      for (fold_state in fold_states) {
        recovery_weights[baseline_state, fold_state] <- gene_jaccard(
          baseline_genes,
          fold_signature$gene[fold_signature$state == fold_state]
        )
      }
    }
    recovery_assignment <- max_weight_assignment(recovery_weights)
    for (i in seq_len(nrow(recovery_assignment))) {
      baseline_state <- recovery_assignment$row_name[[i]]
      fold_state <- recovery_assignment$column_name[[i]]
      recovery_best[[baseline_state]] <- recovery_assignment$weight[[i]]
      baseline_genes <- baseline_signature$gene[
        baseline_signature$state == baseline_state
      ]
      fold_genes <- if (is.na(fold_state)) {
        character()
      } else {
        fold_signature$gene[fold_signature$state == fold_state]
      }
      recovery_rows[[length(recovery_rows) + 1L]] <- data.frame(
        held_out_donor = held_out_donor,
        baseline_state = baseline_state,
        fold_state = if (is.na(fold_state)) NA_character_ else fold_state,
        gene_jaccard = recovery_assignment$weight[[i]],
        baseline_gene_count = length(unique(baseline_genes)),
        fold_gene_count = length(unique(fold_genes)),
        match_status = recovery_assignment$match_status[[i]],
        stringsAsFactors = FALSE
      )
    }
  } else if (length(baseline_states)) {
    for (baseline_state in baseline_states) {
      recovery_rows[[length(recovery_rows) + 1L]] <- data.frame(
        held_out_donor = held_out_donor,
        baseline_state = baseline_state,
        fold_state = NA_character_,
        gene_jaccard = 0,
        baseline_gene_count = length(unique(
          baseline_signature$gene[baseline_signature$state == baseline_state]
        )),
        fold_gene_count = 0L,
        match_status = "unmatched",
        stringsAsFactors = FALSE
      )
    }
  }

  held_assignment <- data.frame(
    cell_id = colnames(held),
    state = rep("unassigned", ncol(held)),
    top_state = NA_character_,
    top_score = NA_real_,
    second_state = NA_character_,
    second_score = NA_real_,
    top1_top2_margin = NA_real_,
    n_effective_markers = NA_integer_,
    assignment_status = "unassigned_no_signature",
    stringsAsFactors = FALSE
  )
  held_expression <- tryCatch(
    GetAssayData(held, assay = config$assay, layer = "data"),
    error = function(e) GetAssayData(held, assay = config$assay, slot = "data")
  )
  if (length(signature_states) && ncol(held_expression)) {
    min_effective <- max(
      1L,
      as.integer(config$min_effective_markers_per_state %||% 2L)
    )
    min_score <- as.numeric(config$min_assignment_score %||% 0)
    min_margin <- as.numeric(config$min_top2_margin %||% 0.05)
    if (!is.finite(min_score) || !is.finite(min_margin) ||
        min_margin < 0) {
      fail("discovery LODO assignment thresholds must be finite and nonnegative")
    }
    scores <- matrix(
      -Inf,
      nrow = ncol(held_expression),
      ncol = length(signature_states),
      dimnames = list(colnames(held_expression), signature_states)
    )
    effective_markers <- setNames(integer(length(signature_states)), signature_states)
    for (state in signature_states) {
      state_rows <- fold_signature[fold_signature$state == state, , drop = FALSE]
      score_sum <- rep(0, ncol(held_expression))
      effective <- 0L
      for (marker_index in seq_len(nrow(state_rows))) {
        gene <- as.character(state_rows$gene[[marker_index]])
        direction <- tolower(as.character(state_rows$direction[[marker_index]]))
        if (!gene %in% rownames(held_expression) ||
            !direction %in% c("up", "down")) {
          next
        }
        values <- as.numeric(held_expression[gene, , drop = TRUE])
        if (length(values) != ncol(held_expression) ||
            any(!is.finite(values))) {
          next
        }
        spread <- stats::sd(values)
        if (!is.finite(spread) || spread <= 0) next
        signed <- (values - mean(values)) / spread
        if (identical(direction, "down")) signed <- -signed
        score_sum <- score_sum + signed
        effective <- effective + 1L
      }
      effective_markers[[state]] <- effective
      if (effective >= min_effective) {
        scores[, state] <- score_sum / effective
      }
    }
    for (cell_index in seq_len(ncol(held_expression))) {
      values <- scores[cell_index, , drop = TRUE]
      finite_columns <- which(is.finite(values))
      if (!length(finite_columns)) {
        held_assignment$assignment_status[[cell_index]] <-
          "unassigned_no_effective_marker"
        next
      }
      ordered <- finite_columns[order(values[finite_columns], decreasing = TRUE)]
      top <- ordered[[1]]
      second <- if (length(ordered) >= 2L) ordered[[2]] else NA_integer_
      top_state <- signature_states[[top]]
      top_score <- values[[top]]
      second_state <- if (is.na(second)) NA_character_ else signature_states[[second]]
      second_score <- if (is.na(second)) -Inf else values[[second]]
      margin <- if (is.finite(second_score)) top_score - second_score else Inf
      status <- if (top_score < min_score) {
        "below_score"
      } else if (is.finite(margin) && margin < min_margin) {
        "low_margin"
      } else {
        "assigned"
      }
      held_assignment$top_state[[cell_index]] <- top_state
      held_assignment$top_score[[cell_index]] <- top_score
      held_assignment$second_state[[cell_index]] <- second_state
      held_assignment$second_score[[cell_index]] <- second_score
      held_assignment$top1_top2_margin[[cell_index]] <- margin
      held_assignment$n_effective_markers[[cell_index]] <-
        as.integer(effective_markers[[top_state]])
      held_assignment$assignment_status[[cell_index]] <- status
      if (identical(status, "assigned")) {
        held_assignment$state[[cell_index]] <- top_state
      }
    }
  }
  assignment_rows[[length(assignment_rows) + 1L]] <- held_assignment
  fold_rows[[length(fold_rows) + 1L]] <- data.frame(
    held_out_donor = held_out_donor,
    n_train_cells = ncol(train),
    n_heldout_cells = ncol(held),
    n_heldout_cells_assigned = sum(held_assignment$state != "unassigned"),
    heldout_assignment_coverage = mean(
      held_assignment$state != "unassigned"
    ),
    candidates = paste(candidates, collapse = ","),
    selected_k = {
      hit <- fold_messages[grepl("k = ", fold_messages, fixed = TRUE)]
      if (length(hit)) paste(sub(".*k = ([0-9.]+).*", "\\1", hit), collapse = ";") else NA_character_
    },
    selected_resolution = {
      hit <- fold_messages[grepl("resolution = ", fold_messages, fixed = TRUE)]
      if (length(hit)) paste(sub(".*resolution = ([0-9.]+).*", "\\1", hit), collapse = ";") else NA_character_
    },
    n_fine_states = length(discovered_states),
    n_signature_genes = nrow(fold_signature),
    median_signature_recovery = if (length(recovery_best)) {
      median(recovery_best, na.rm = TRUE)
    } else {
      NA_real_
    },
    heldout_cells_assigned = sum(held_assignment$state != "unassigned"),
    status = if (length(candidates)) "processed" else "no_candidate_clusters",
    stringsAsFactors = FALSE
  )
}

if (!length(fold_rows)) fail("discovery LODO produced no evaluable folds")
fold_summary <- do.call(rbind, fold_rows)
write_tsv_noquote(fold_summary, file.path(out_dir, "fold_summary.tsv"))
if (length(recovery_rows)) {
  recovery_table <- do.call(rbind, recovery_rows)
  write_tsv_noquote(recovery_table, file.path(out_dir, "signature_recovery.tsv"))
} else {
  recovery_table <- data.frame()
  write_tsv_noquote(recovery_table, file.path(out_dir, "signature_recovery.tsv"))
}
if (length(assignment_rows)) {
  assignments <- do.call(rbind, assignment_rows)
  write_tsv_noquote(assignments, file.path(out_dir, "heldout_state_assignments.tsv"))
}

folds_with_state <- sum(fold_summary$n_fine_states > 0L)
median_recovery <- median(fold_summary$median_signature_recovery, na.rm = TRUE)
min_folds <- as.integer(config$min_folds_with_state)
min_jaccard <- as.numeric(config$min_median_signature_jaccard)
median_assignment_coverage <- median(
  fold_summary$heldout_assignment_coverage,
  na.rm = TRUE
)
passed <- folds_with_state >= min_folds &&
  is.finite(median_recovery) && median_recovery >= min_jaccard
summary <- list(
  passed = passed,
  lodo_type = "conditional_discovery_lodo",
  implementation = "conditional_public_API_audit",
  conditional_preprocessing_reuse = TRUE,
  full_pipeline_discovery_lodo = FALSE,
  official_equivalent = FALSE,
  donors = I(donors),
  folds_with_fine_states = folds_with_state,
  minimum_folds_with_state = min_folds,
  median_signature_recovery = median_recovery,
  minimum_median_signature_jaccard = min_jaccard,
  median_heldout_assignment_coverage = median_assignment_coverage,
  assignment_rule = paste(
    "signed donor-independent marker z-score; minimum effective markers,",
    "score threshold, and top1-top2 margin required"
  ),
  interpretation = paste(
    "This is a conditional donor-held-out audit: inherited preprocessing and",
    "broad labels are reused, while reclustering, marker selection, and",
    "signature construction are rerun within each training fold. It is not",
    "full-pipeline independent discovery and not an official SCISSORS procedure."
  )
)
writeLines(
  jsonlite::toJSON(summary, auto_unbox = TRUE, pretty = TRUE, digits = NA),
  file.path(out_dir, "discovery_lodo_summary.json")
)
write_stage_metadata(
  file.path(out_dir, "stage_metadata.json"),
  list(
    status = if (passed) "complete" else "failed_gate",
    stage = "Discovery LODO",
    analysis_id = config$analysis_id,
    manifest_sha256 = config$manifest_sha256,
    script_sha256 = config$script_sha256,
    config_path = attr(config, "config_path"),
    elapsed_seconds = clock_seconds() - started,
    lodo_type = "conditional_discovery_lodo",
    implementation = "conditional_public_API_audit",
    conditional_preprocessing_reuse = TRUE,
    full_pipeline_discovery_lodo = FALSE,
    official_equivalent = FALSE,
    random_seed = as.integer(config$random_seed),
    summary = summary,
    package_versions = package_versions(c("R", "Seurat", "SCISSORS"))
  )
)
if (!passed) quit(save = "no", status = 2)
