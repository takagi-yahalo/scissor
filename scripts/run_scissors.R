#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args_all[grepl("^--file=", args_all)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[[1]])) else getwd()
source(file.path(script_dir, "r_utils.R"))

config <- read_config()
required <- c(
  "single_cell_rds", "output_dir", "assay", "broad_cluster_column",
  "cell_type_column", "donor_id_column", "pca_reduction", "graph_name", "cutoff_score",
  "k_vals", "resolution_vals"
)
missing <- required[vapply(required, function(x) is.null(config[[x]]), logical(1))]
if (length(missing)) fail("SCISSORS config is missing: ", paste(missing, collapse = ", "))

require_packages(c("Seurat", "SeuratObject", "SCISSORS", "cluster", "Matrix"))
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(SCISSORS)
})

out_dir <- normalizePath(config$output_dir, mustWork = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
existing <- list.files(out_dir, all.files = FALSE, no.. = TRUE)
if (length(existing)) fail("SCISSORS output directory is not empty: ", out_dir)

started <- clock_seconds()
seu <- readRDS(normalizePath(config$single_cell_rds, mustWork = TRUE))
if (!inherits(seu, "Seurat")) fail("single_cell_rds must contain a Seurat object")
if (!config$assay %in% names(seu@assays)) {
  fail("configured assay does not exist: ", config$assay)
}
if (!identical(config$expression_layer, "data")) {
  fail("SCISSORS adapter expects normalized expression in the RNA 'data' layer")
}
if (anyDuplicated(colnames(seu))) fail("single-cell object has duplicate cell IDs")

reference_scope <- as.character(config$cell_reference_scope %||% "discovery_only")
reference_cells_before <- ncol(seu)
reference_filter <- "none"
if (identical(reference_scope, "discovery_only")) {
  cell_id_path <- config$discovery_cell_ids_path
  donor_ids <- as_character_vector(config$discovery_donor_ids)
  if (!is.null(cell_id_path) && length(cell_id_path) && !is.na(cell_id_path)) {
    ids <- read_delimited(normalizePath(cell_id_path, mustWork = TRUE), "auto")
    candidate_columns <- intersect(
      c("cell_id", "cell", "barcode"),
      tolower(colnames(ids))
    )
    if (!length(candidate_columns)) {
      candidate_columns <- colnames(ids)[[1]]
    } else {
      candidate_columns <- colnames(ids)[match(candidate_columns[[1]], tolower(colnames(ids)))]
    }
    keep_ids <- unique(trimws(as.character(ids[[candidate_columns]])))
    missing_ids <- setdiff(keep_ids, colnames(seu))
    if (length(missing_ids)) {
      fail("discovery cell-ID file contains cells absent from the Seurat object: ",
           paste(head(missing_ids, 10), collapse = ", "))
    }
    seu <- subset(seu, cells = keep_ids)
    reference_filter <- "explicit_discovery_cell_ids"
  } else if (length(donor_ids)) {
    donor_column <- as.character(config$cell_donor_id_column %||% "donor_id")
    if (!donor_column %in% colnames(seu@meta.data)) {
      fail("single-cell donor column not found: ", donor_column)
    }
    available_donors <- unique(as.character(seu@meta.data[[donor_column]]))
    missing_donors <- setdiff(donor_ids, available_donors)
    if (length(missing_donors)) {
      fail("discovery donor IDs absent from the Seurat object: ",
           paste(missing_donors, collapse = ", "))
    }
    keep_cells <- colnames(seu)[
      as.character(seu@meta.data[[donor_column]]) %in% donor_ids
    ]
    seu <- subset(seu, cells = keep_cells)
    reference_filter <- paste0("discovery_donors:", paste(donor_ids, collapse = ","))
  } else {
    fail("discovery_only reference requires discovery cell IDs or donor IDs")
  }
} else if (identical(reference_scope, "external_outcome_blind")) {
  rationale <- trimws(as.character(config$scope_rationale %||% ""))
  if (!nzchar(rationale)) fail("external_outcome_blind reference requires scope_rationale")
  reference_filter <- "external_outcome_blind"
} else {
  fail("unsupported cell reference scope: ", reference_scope)
}
if (ncol(seu) < 3L) fail("fewer than three reference cells remain after scope filtering")

compat <- coerce_seurat_v3_compatible(
  seu,
  assay = config$assay,
  n_hvg = as.integer(config$n_hvg %||% 4000L),
  n_cores = as.integer(config$n_cores %||% 1L),
  preprocessing = config$compatibility %||% list()
)
seu <- compat$object
seurat_rebuilt_for_compatibility <- compat$rebuilt
if (!config$pca_reduction %in% names(seu@reductions)) {
  fail("configured PCA reduction is absent after compatibility preparation")
}
if (!config$graph_name %in% names(seu@graphs)) {
  fail("configured graph is absent after compatibility preparation")
}

graph <- seu@graphs[[config$graph_name]]
if (nrow(graph) != ncol(seu) || ncol(graph) != ncol(seu)) {
  fail("configured graph dimensions do not match the single-cell reference")
}
if (is.null(rownames(graph)) || is.null(colnames(graph))) {
  fail("configured graph must have barcode row and column names")
}
if (!setequal(rownames(graph), colnames(seu)) ||
    !setequal(colnames(graph), colnames(seu))) {
  fail("configured graph node IDs do not match single-cell barcodes")
}
graph <- graph[colnames(seu), colnames(seu), drop = FALSE]
seu@graphs[[config$graph_name]] <- graph

if (isTRUE(config$is_integrated)) {
  fail(
    "SCISSORS::ReclusterCells(is.integrated=TRUE) is blocked in the audited ",
    "upstream revision because its integration branch operates on the full object"
  )
}

meta <- seu@meta.data
if (!config$broad_cluster_column %in% colnames(meta)) {
  fail("broad cluster column not found: ", config$broad_cluster_column)
}
if (!config$cell_type_column %in% colnames(meta)) {
  fail("cell type column not found: ", config$cell_type_column)
}

broad <- as.character(meta[[config$broad_cluster_column]])
broad_int <- suppressWarnings(as.integer(broad))
if (any(is.na(broad_int))) {
  fail("broad_cluster_column must contain integer-like cluster labels")
}
if (length(unique(broad_int)) < 2L) {
  fail("SCISSORS silhouette analysis requires at least two broad clusters")
}

seu$broad_cluster <- factor(broad_int)
seu$seurat_clusters <- factor(broad_int)
Idents(seu) <- "seurat_clusters"
DefaultAssay(seu) <- config$assay

sil_cell_raw <- SCISSORS::ComputeSilhouetteScores(
  seu,
  dist.metric = "cosine",
  avg = FALSE
)
if (!all(c("Cluster", "Score") %in% colnames(sil_cell_raw))) {
  fail("SCISSORS::ComputeSilhouetteScores(avg=FALSE) lacks Cluster/Score fields")
}
if (nrow(sil_cell_raw) != ncol(seu)) {
  fail("per-cell silhouette row count does not match the Seurat cell count")
}
pca_reduction <- as.character(config$pca_reduction %||% "pca")
if (!pca_reduction %in% names(seu@reductions)) {
  fail("PCA reduction is unavailable for silhouette barcode audit: ", pca_reduction)
}
pca_embedding <- Seurat::Embeddings(seu, reduction = pca_reduction)
if (is.null(rownames(pca_embedding)) ||
    !identical(rownames(pca_embedding), colnames(seu))) {
  fail("PCA embedding rownames do not exactly match Seurat cell order")
}
if (nrow(pca_embedding) != nrow(sil_cell_raw)) {
  fail("PCA embedding and silhouette result have different cell counts")
}
expected_silhouette_cluster <- as.integer(factor(as.character(broad_int))) - 1L
silhouette_cluster <- as.integer(as.character(sil_cell_raw$Cluster))
silhouette_barcode_audit <- data.frame(
  cell_id = colnames(seu),
  pca_row_id = rownames(pca_embedding),
  object_cluster = as.character(broad_int),
  silhouette_cluster = as.character(sil_cell_raw$Cluster),
  expected_silhouette_cluster = as.character(expected_silhouette_cluster),
  barcode_match = identical(rownames(pca_embedding), colnames(seu)),
  cluster_match = identical(silhouette_cluster, expected_silhouette_cluster),
  stringsAsFactors = FALSE
)
if (!all(silhouette_barcode_audit$barcode_match) ||
    !all(silhouette_barcode_audit$cluster_match)) {
  fail(
    "silhouette barcode/cluster mapping audit failed; refusing to attach IDs"
  )
}
# The audited upstream table omits barcodes. The PCA rownames and the
# cluster-label comparison above establish identity before IDs are attached.
silhouette_cells <- data.frame(
  cell_id = colnames(seu),
  broad_cluster = as.character(broad_int),
  silhouette = as.numeric(sil_cell_raw$Score),
  stringsAsFactors = FALSE
)
if (any(!is.finite(silhouette_cells$silhouette))) {
  fail("non-finite per-cell silhouette score")
}
sil_df <- aggregate(
  silhouette ~ broad_cluster,
  data = silhouette_cells,
  FUN = mean
)
colnames(sil_df)[2] <- "mean_silhouette"
sil_median <- aggregate(
  silhouette ~ broad_cluster,
  data = silhouette_cells,
  FUN = stats::median
)
colnames(sil_median)[2] <- "median_silhouette"
sil_n <- aggregate(
  cell_id ~ broad_cluster,
  data = silhouette_cells,
  FUN = length
)
colnames(sil_n)[2] <- "n_cells"
sil_df <- merge(sil_df, sil_median, by = "broad_cluster", sort = FALSE)
sil_df <- merge(sil_df, sil_n, by = "broad_cluster", sort = FALSE)
sil_df <- sil_df[match(sort(unique(silhouette_cells$broad_cluster)), sil_df$broad_cluster), , drop = FALSE]

candidate_value <- config$candidate_clusters
if (length(candidate_value) == 1L && identical(as.character(candidate_value), "auto")) {
  candidates <- as.integer(sil_df$broad_cluster[
    sil_df$mean_silhouette < as.numeric(config$cutoff_score)
  ])
} else {
  candidates <- as.integer(unlist(candidate_value, use.names = FALSE))
}
if (any(is.na(candidates))) fail("candidate_clusters must be integer cluster IDs")
unknown_candidates <- setdiff(candidates, unique(broad_int))
if (length(unknown_candidates)) {
  fail("candidate_clusters not found in data: ", paste(unknown_candidates, collapse = ", "))
}

k_vals <- as_numeric_vector(config$k_vals)
r_vals <- as_numeric_vector(config$resolution_vals)
k_vals <- assert_finite_numeric(k_vals, "k_vals")
r_vals <- assert_finite_numeric(r_vals, "resolution_vals")
if (any(k_vals <= 0) || any(r_vals <= 0)) fail("k and resolution grids must be positive")

run_once <- function(seed_value, k_grid = k_vals, r_grid = r_vals, run_name = "baseline") {
  reclust <- NULL
  reclust_log <- character()
  if (length(candidates)) {
    message(
      "SCISSORS candidates: ", paste(candidates, collapse = ", "),
      "; seed=", seed_value, "; run=", run_name
    )
    reclust_log <- capture.output({
      reclust <- SCISSORS::ReclusterCells(
        seurat.object = seu,
        which.clust = candidates,
        auto = FALSE,
        merge.clusters = isTRUE(config$merge_clusters),
        use.parallel = isTRUE(config$use_parallel),
        n.cores = max(1L, as.integer(config$n_cores %||% 1L)),
        n.HVG = as.integer(config$n_hvg %||% 4000L),
        n.PC = if (identical(as.character(config$n_pc), "auto")) "auto" else as.integer(config$n_pc),
        redo.embedding = TRUE,
        resolution.vals = r_grid,
        k.vals = k_grid,
        cutoff.score = as.numeric(config$cutoff_score),
        random.seed = as.integer(seed_value)
      )
    }, type = "output")
  }
  subcluster_counts <- integer()
  if (!is.null(reclust)) {
    reclust_list <- if (inherits(reclust, "Seurat")) list(reclust) else reclust
    subcluster_counts <- vapply(
      reclust_list,
      function(x) length(unique(as.character(x$seurat_clusters))),
      integer(1)
    )
  }
  integrated <- seu
  if (length(subcluster_counts) && any(subcluster_counts > 1L)) {
    integrated <- SCISSORS::IntegrateSubclusters(
      original.object = seu,
      reclust.results = reclust,
      do.plot = FALSE
    )
  }
  if ("seurat_clusters_original" %in% colnames(integrated@meta.data)) {
    original_cluster <- as.character(integrated$seurat_clusters_original)
    fine_cluster <- as.character(integrated$seurat_clusters)
    state_labels <- paste0("broad_", original_cluster, "__fine_", fine_cluster)
  } else {
    state_labels <- paste0("broad_", as.character(integrated$seurat_clusters))
  }
  names(state_labels) <- colnames(integrated)
  integrated$scissors_state <- unname(state_labels[colnames(integrated)])
  integrated$broad_cluster <- factor(
    integrated$seurat_clusters_original %||% integrated$broad_cluster
  )
  list(
    object = integrated,
    labels = state_labels,
    messages = reclust_log,
    subcluster_counts = subcluster_counts
  )
}

parse_recluster_selection <- function(messages, candidate_value) {
  selected_lines <- messages[
    grepl("Reclustering cells", messages, fixed = TRUE) |
      grepl("Didn't find subclusters", messages, fixed = TRUE)
  ]
  if (!length(selected_lines)) {
    return(data.frame(
      candidate_scope = paste(candidate_value, collapse = ","),
      selected_k = NA_real_,
      selected_resolution = NA_real_,
      selected_score = NA_real_,
      cutoff_score = as.numeric(config$cutoff_score),
      eligible_by_cutoff = FALSE,
      best_unconstrained = FALSE,
      best_eligible = FALSE,
      matches_official_selection = NA,
      selected_by_grid = FALSE,
      score_source = "unavailable",
      full_grid_returned = FALSE,
      tie_status = "unavailable_due_to_upstream_return_contract",
      order_sensitive = NA,
      tie_member_parameters = NA_character_,
      selection_status = "selected_message_not_captured",
      status = "selected_message_not_captured",
      stringsAsFactors = FALSE
    ))
  }
  rows <- lapply(selected_lines, function(line) {
    k_match <- regexec("k = ([0-9.]+)", line)
    k_parts <- regmatches(line, k_match)[[1]]
    r_match <- regexec("resolution = ([0-9.]+)", line)
    r_parts <- regmatches(line, r_match)[[1]]
    s_match <- regexec("S = ([0-9.eE+-]+)", line)
    s_parts <- regmatches(line, s_match)[[1]]
    data.frame(
      candidate_scope = paste(candidate_value, collapse = ","),
      selected_k = if (length(k_parts) >= 2L) as.numeric(k_parts[[2]]) else NA_real_,
      selected_resolution = if (length(r_parts) >= 2L) as.numeric(r_parts[[2]]) else NA_real_,
      selected_score = if (length(s_parts) >= 2L) as.numeric(s_parts[[2]]) else NA_real_,
      cutoff_score = as.numeric(config$cutoff_score),
      eligible_by_cutoff = NA,
      best_unconstrained = NA,
      best_eligible = NA,
      matches_official_selection = NA,
      selected_by_grid = FALSE,
      score_source = "official_console_selected_only",
      full_grid_returned = FALSE,
      tie_status = "unavailable_due_to_upstream_return_contract",
      order_sensitive = NA,
      tie_member_parameters = NA_character_,
      selection_status = if (grepl("Didn't find subclusters", line, fixed = TRUE)) {
        "below_cutoff"
      } else {
        "selected"
      },
      status = if (grepl("Didn't find subclusters", line, fixed = TRUE)) {
        "no_subcluster_above_cutoff"
      } else {
        "selected"
      },
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

compute_grid_audit <- function(candidate_ids, seed_value, k_grid, r_grid) {
  if (!length(candidate_ids)) {
    return(data.frame(
      candidate_scope = character(),
      k = numeric(),
      resolution = numeric(),
      seed = integer(),
      cluster_count = integer(),
      silhouette_score = numeric(),
      grid_order = integer(),
      tie_count = integer(),
      eligible_by_cutoff = logical(),
      best_unconstrained = logical(),
      best_eligible = logical(),
      matches_official_selection = logical(),
      selected_by_grid = logical(),
      selected_k = numeric(),
      selected_resolution = numeric(),
      selected_score = numeric(),
      cutoff_score = numeric(),
      score_source = character(),
      order_sensitive = logical(),
      tie_member_parameters = character(),
      selection_status = character(),
      stringsAsFactors = FALSE
    ))
  }
  scopes <- if (isTRUE(config$merge_clusters)) {
    list(list(label = paste0("merged:", paste(candidate_ids, collapse = ",")),
              which_clust = candidate_ids,
              merge = TRUE))
  } else {
    lapply(candidate_ids, function(id) {
      list(label = paste0("cluster:", id), which_clust = id, merge = FALSE)
    })
  }
  rows <- list()
  for (r in r_grid) {
    for (k in k_grid) {
      for (scope in scopes) {
        suppressWarnings(suppressMessages(capture.output({
          value <- SCISSORS::ReclusterCells(
            seurat.object = seu,
            which.clust = scope$which_clust,
            auto = FALSE,
            merge.clusters = scope$merge,
            use.parallel = isTRUE(config$use_parallel),
            n.cores = max(1L, as.integer(config$n_cores %||% 1L)),
            n.HVG = as.integer(config$n_hvg %||% 4000L),
            n.PC = if (identical(as.character(config$n_pc), "auto")) "auto" else as.integer(config$n_pc),
            redo.embedding = TRUE,
            resolution.vals = as.numeric(r),
            k.vals = as.numeric(k),
            cutoff.score = -1,
            random.seed = as.integer(seed_value)
          )
        }, type = "output")))
        values <- if (inherits(value, "Seurat")) list(value) else value
        if (!is.list(values) || length(values) != 1L ||
            !inherits(values[[1]], "Seurat")) {
          fail(
            "grid audit did not receive one Seurat result for ",
            scope$label, " k=", k, " resolution=", r
          )
        }
        object <- values[[1]]
        cluster_count <- length(unique(as.character(object$seurat_clusters)))
        sil <- if (cluster_count > 1L) {
          as.numeric(SCISSORS::ComputeSilhouetteScores(
            object, dist.metric = "cosine", avg = TRUE
          ))
        } else {
          numeric()
        }
        score <- if (length(sil)) mean(sil) else 0
        rows[[length(rows) + 1L]] <- data.frame(
          candidate_scope = scope$label,
          k = as.numeric(k),
          resolution = as.numeric(r),
          seed = as.integer(seed_value),
          cluster_count = as.integer(cluster_count),
          silhouette_score = as.numeric(score),
          grid_order = NA_integer_,
          tie_count = NA_integer_,
          eligible_by_cutoff = FALSE,
          best_unconstrained = FALSE,
          best_eligible = FALSE,
          matches_official_selection = NA,
          selected_by_grid = FALSE,
          selected_k = NA_real_,
          selected_resolution = NA_real_,
          selected_score = NA_real_,
          cutoff_score = as.numeric(config$cutoff_score),
          score_source = "official_rerun",
          order_sensitive = FALSE,
          tie_member_parameters = NA_character_,
          selection_status = "below_cutoff",
          stringsAsFactors = FALSE
        )
      }
    }
  }
  audit <- do.call(rbind, rows)
  audit$grid_order <- seq_len(nrow(audit))
  audit$eligible_by_cutoff <- is.finite(audit$silhouette_score) &
    audit$silhouette_score > as.numeric(config$cutoff_score)
  for (scope_label in unique(audit$candidate_scope)) {
    index <- which(audit$candidate_scope == scope_label)
    best_score <- max(audit$silhouette_score[index], na.rm = TRUE)
    best_unconstrained <- index[
      which(audit$silhouette_score[index] == best_score)
    ]
    audit$best_unconstrained[best_unconstrained] <- TRUE
    eligible <- index[audit$eligible_by_cutoff[index]]
    if (length(eligible)) {
      eligible_score <- max(audit$silhouette_score[eligible], na.rm = TRUE)
      best_eligible <- eligible[
        which(audit$silhouette_score[eligible] == eligible_score)
      ]
      audit$best_eligible[best_eligible] <- TRUE
      audit$tie_count[index] <- length(best_eligible)
      audit$order_sensitive[index] <- length(best_eligible) > 1L
      audit$tie_member_parameters[index] <- paste0(
        "k=", audit$k[best_eligible],
        ";resolution=", audit$resolution[best_eligible],
        collapse = "|"
      )
    } else {
      audit$tie_count[index] <- 0L
      audit$order_sensitive[index] <- FALSE
      audit$tie_member_parameters[index] <- NA_character_
    }
    if (!is.finite(best_score) ||
        !length(eligible)) {
      audit$selection_status[index] <- "below_cutoff"
      next
    }
    selected <- best_eligible[[ceiling(length(best_eligible) / 2L)]]
    audit$selection_status[index] <- "selected"
    audit$selected_by_grid[selected] <- TRUE
    audit$selected_k[index] <- audit$k[selected]
    audit$selected_resolution[index] <- audit$resolution[selected]
    audit$selected_score[index] <- best_score
  }
  audit$selection_status[
    audit$eligible_by_cutoff & !audit$selected_by_grid
  ] <- "eligible_not_selected"
  audit
}

baseline_seed <- as.integer(config$random_seed %||% 312L)
baseline <- run_once(baseline_seed, k_vals, r_vals, "baseline")
integrated <- baseline$object
baseline_labels <- baseline$labels
subcluster_counts <- baseline$subcluster_counts
reclust_log <- baseline$messages
official_selection_trace <- parse_recluster_selection(reclust_log, candidates)
grid_audit <- official_selection_trace
if (isTRUE(config$grid_audit_enabled %||% TRUE) &&
    identical(as.character(config$grid_audit_mode %||% "official_rerun"),
              "official_rerun") &&
    length(candidates)) {
  grid_audit <- compute_grid_audit(candidates, baseline_seed, k_vals, r_vals)
  grid_audit$matches_official_selection <- NA
  official_selected <- official_selection_trace[
    is.finite(official_selection_trace$selected_k) &
      is.finite(official_selection_trace$selected_resolution),
    ,
    drop = FALSE
  ]
  if (nrow(official_selected) == 1L) {
    candidate_matches <- which(
      is.finite(grid_audit$k) & is.finite(grid_audit$resolution) &
        abs(grid_audit$k - official_selected$selected_k[[1]]) < 1e-8 &
        abs(grid_audit$resolution -
              official_selected$selected_resolution[[1]]) < 1e-8
    )
    if (length(candidate_matches) == 1L) {
      grid_audit$matches_official_selection[candidate_matches] <- TRUE
      grid_audit$matches_official_selection[
        setdiff(seq_len(nrow(grid_audit)), candidate_matches)
      ] <- FALSE
    } else {
      grid_audit$matches_official_selection[
        candidate_matches
      ] <- NA
    }
  }
} else if (isTRUE(config$grid_audit_enabled %||% TRUE) &&
           identical(as.character(config$grid_audit_mode %||% "official_rerun"),
                     "instrumented_patch")) {
  fail(
    "grid_audit_mode=instrumented_patch requires a separately supplied, ",
    "source-pinned patch; it is not silently substituted for the official package"
  )
}

stability <- config$stability %||% list(enabled = FALSE)
stability_summary <- data.frame(
  run_name = character(),
  run_type = character(),
  seed = integer(),
  adjusted_rand_index = numeric(),
  normalized_mutual_info = numeric(),
  n_states = integer(),
  median_state_jaccard = numeric(),
  fraction_states_passing_jaccard = numeric(),
  k_vals = character(),
  resolution_vals = character(),
  stringsAsFactors = FALSE
)
state_jaccard <- data.frame(
  run_name = character(),
  run_type = character(),
  seed = integer(),
  baseline_state = character(),
  comparison_state = character(),
  baseline_n = integer(),
  comparison_n = integer(),
  jaccard = numeric(),
  match_status = character(),
  stringsAsFactors = FALSE
)
state_jaccard_pairs <- data.frame(
  run_name = character(),
  run_type = character(),
  seed = integer(),
  baseline_state = character(),
  comparison_state = character(),
  baseline_n = integer(),
  comparison_n = integer(),
  jaccard = numeric(),
  pair_scope = character(),
  stringsAsFactors = FALSE
)
stability_passed <- FALSE
stability_status <- "not_run"
state_stability <- data.frame()
if (isTRUE(stability$enabled) && length(candidates)) {
  stability_seeds <- unique(as.integer(unlist(stability$seeds, use.names = FALSE)))
  stability_seeds <- setdiff(stability_seeds, baseline_seed)
  stability_runs <- lapply(
    stability_seeds,
    function(seed_value) list(
      name = paste0("seed_", seed_value),
      type = "seed",
      seed = seed_value,
      k_vals = k_vals,
      resolution_vals = r_vals
    )
  )
  variants <- stability$parameter_variants %||% list()
  for (variant_index in seq_along(variants)) {
    variant <- variants[[variant_index]]
    stability_runs[[length(stability_runs) + 1L]] <- list(
      name = as.character(variant$name %||% paste0("variant_", variant_index)),
      type = "parameter_variant",
      seed = baseline_seed,
      k_vals = as_numeric_vector(variant$k_vals),
      resolution_vals = as_numeric_vector(variant$resolution_vals)
    )
  }
  if (length(stability_runs)) {
    for (stability_run in stability_runs) {
      rerun <- run_once(
        stability_run$seed,
        stability_run$k_vals,
        stability_run$resolution_vals,
        stability_run$name
      )
      common_cells <- intersect(names(baseline_labels), names(rerun$labels))
      ari <- pairwise_ari(baseline_labels[common_cells], rerun$labels[common_cells])
      nmi <- pairwise_nmi(baseline_labels[common_cells], rerun$labels[common_cells])
      jaccard <- cluster_jaccard(
        baseline_labels[common_cells],
        rerun$labels[common_cells]
      )
      baseline_sizes <- table(baseline_labels[common_cells])
      comparison_sizes <- table(rerun$labels[common_cells])
      jaccard$run_name <- stability_run$name
      jaccard$run_type <- stability_run$type
      jaccard$seed <- stability_run$seed
      jaccard$baseline_n <- as.integer(baseline_sizes[jaccard$baseline_state])
      jaccard$comparison_n <- as.integer(comparison_sizes[jaccard$comparison_state])
      state_jaccard_pairs <- rbind(
        state_jaccard_pairs,
        jaccard[, c(
          "run_name", "run_type", "seed", "baseline_state", "comparison_state",
          "baseline_n", "comparison_n", "jaccard"
        )]
      )
      if (nrow(jaccard)) {
        pair_start <- nrow(state_jaccard_pairs) - nrow(jaccard) + 1L
        state_jaccard_pairs$pair_scope[
          pair_start:nrow(state_jaccard_pairs)
        ] <- "all_pairs"
      }
      matched <- one_to_one_jaccard(
        baseline_labels[common_cells],
        rerun$labels[common_cells]
      )
      matched$run_name <- stability_run$name
      matched$run_type <- stability_run$type
      matched$seed <- stability_run$seed
      matched$baseline_n <- as.integer(baseline_sizes[matched$baseline_state])
      matched$comparison_n <- as.integer(comparison_sizes[matched$comparison_state])
      matched$match_status <- "matched"
      baseline_levels <- sort(unique(as.character(baseline_labels[common_cells])))
      complete_run <- do.call(rbind, lapply(baseline_levels, function(state) {
        hit <- matched[matched$baseline_state == state, , drop = FALSE]
        if (nrow(hit)) return(hit[1, c(
          "baseline_state", "comparison_state", "baseline_n",
          "comparison_n", "jaccard"
        ), drop = FALSE])
        data.frame(
          baseline_state = state,
          comparison_state = NA_character_,
          baseline_n = as.integer(baseline_sizes[[state]]),
          comparison_n = NA_integer_,
          jaccard = 0,
          match_status = "state_absent",
          stringsAsFactors = FALSE
        )
      }))
      complete_run$run_name <- stability_run$name
      complete_run$run_type <- stability_run$type
      complete_run$seed <- stability_run$seed
      complete_run$match_status[is.na(complete_run$match_status)] <- "matched"
      # Keep one observation per baseline state and run, including unmatched
      # states. Missing states are failures, not omitted denominators.
      state_jaccard <- rbind(
        state_jaccard[state_jaccard$run_name != stability_run$name, , drop = FALSE],
        transform(
          complete_run,
          seed = as.integer(complete_run$seed),
          baseline_n = as.integer(complete_run$baseline_n),
          comparison_n = as.integer(complete_run$comparison_n),
          jaccard = as.numeric(complete_run$jaccard)
        )[, c(
          "run_name", "run_type", "seed", "baseline_state", "comparison_state",
          "baseline_n", "comparison_n", "jaccard", "match_status"
        )]
      )
      run_passing <- complete_run$jaccard >= as.numeric(
        stability$min_state_jaccard %||% 0.5
      )
      stability_summary <- rbind(
        stability_summary,
        data.frame(
          run_name = stability_run$name,
          run_type = stability_run$type,
          seed = stability_run$seed,
          adjusted_rand_index = ari,
          normalized_mutual_info = nmi,
          n_states = length(unique(rerun$labels[common_cells])),
          median_state_jaccard = median(complete_run$jaccard, na.rm = TRUE),
          fraction_states_passing_jaccard = mean(run_passing, na.rm = TRUE),
          k_vals = paste(stability_run$k_vals, collapse = ","),
          resolution_vals = paste(stability_run$resolution_vals, collapse = ","),
          stringsAsFactors = FALSE
        )
      )
    }
    median_ari <- median(stability_summary$adjusted_rand_index, na.rm = TRUE)
    min_jaccard <- as.numeric(stability$min_state_jaccard %||% 0.5)
    min_fraction <- as.numeric(stability$min_fraction_states_passing_jaccard %||% 0.8)
    min_run_fraction <- as.numeric(
      stability$min_run_fraction_states_passing_jaccard %||% 0.8
    )
    expected_runs <- nrow(stability_summary)
    state_stability <- do.call(rbind, lapply(
      sort(unique(state_jaccard$baseline_state)),
      function(state) {
        rows <- state_jaccard[state_jaccard$baseline_state == state, , drop = FALSE]
        values <- as.numeric(rows$jaccard)
        passing <- sum(values >= min_jaccard, na.rm = TRUE)
        qs <- if (any(is.finite(values))) {
          stats::quantile(values, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
        } else {
          c(NA_real_, NA_real_, NA_real_)
        }
        data.frame(
          baseline_state = state,
          n_runs_expected = expected_runs,
          n_runs_observed = sum(!is.na(values)),
          n_runs_matched = sum(rows$match_status == "matched", na.rm = TRUE),
          n_runs_passing = passing,
          run_fraction_passing = if (expected_runs) passing / expected_runs else NA_real_,
          median_jaccard = unname(qs[[2]]),
          q25_jaccard = unname(qs[[1]]),
          q75_jaccard = unname(qs[[3]]),
          min_jaccard = if (length(values)) min(values, na.rm = TRUE) else NA_real_,
          state_stability_passed = is.finite(qs[[2]]) &&
            (passing / expected_runs) >= min_run_fraction &&
            qs[[2]] >= min_jaccard,
          stringsAsFactors = FALSE
        )
      }
    ))
    fraction_passing <- mean(state_stability$state_stability_passed, na.rm = TRUE)
    stability_passed <- is.finite(median_ari) &&
      is.finite(fraction_passing) &&
      median_ari >= as.numeric(stability$min_median_pairwise_ari %||% 0.6) &&
      fraction_passing >= min_fraction &&
      all(state_stability$n_runs_observed == expected_runs)
    stability_status <- if (stability_passed) "passed" else "unstable"
  } else {
    stability_status <- "no_additional_seeds"
  }
} else if (isTRUE(stability$enabled)) {
  stability_status <- "not_applicable_no_candidate_subclusters"
}
stability_applicable <- isTRUE(stability$enabled) && length(candidates) > 0L
stability_gate_ok <- !stability_applicable || stability_passed
write.csv(stability_summary, file.path(out_dir, "stability_summary.csv"), row.names = FALSE)
write.csv(state_jaccard, file.path(out_dir, "state_jaccard.csv"), row.names = FALSE)
write.csv(state_jaccard_pairs, file.path(out_dir, "state_jaccard_pairs.csv"), row.names = FALSE)
write.csv(state_stability, file.path(out_dir, "state_stability.csv"), row.names = FALSE)

markers <- data.frame(
  p_val = numeric(),
  avg_log2FC = numeric(),
  pct.1 = numeric(),
  pct.2 = numeric(),
  p_val_adj = numeric(),
  cluster = character(),
  gene = character(),
  stringsAsFactors = FALSE
)
marker_perc_cutoff <- as.numeric(config$marker_perc_cutoff %||% 0.9)
marker_log2fc_cutoff <- as.numeric(config$marker_log2fc_cutoff %||% 0.25)
marker_fdr_cutoff <- as.numeric(config$marker_fdr_cutoff %||% 0.05)
marker_min_pct <- as.numeric(config$marker_min_pct %||% 0.25)
if (length(unique(integrated$scissors_state)) > 1L) {
  markers <- SCISSORS::FindSpecificMarkers(
    seurat.object = integrated,
    assay.use = config$assay,
    slot.use = "data",
    ident.use = "scissors_state",
    de.method = "wilcox",
    perc.cutoff = marker_perc_cutoff,
    log2fc.cutoff = marker_log2fc_cutoff,
    fdr.cutoff = marker_fdr_cutoff,
    min.pct = marker_min_pct
  )
}

signature_rule <- config$signature_rule %||% list()
marker_fdr_max <- as.numeric(signature_rule$marker_fdr_max %||%
                              marker_fdr_cutoff %||% 0.05)
marker_log2fc_min <- as.numeric(signature_rule$marker_log2fc_min %||%
                                 marker_log2fc_cutoff %||% 0.25)
min_donors_supporting <- max(
  0L,
  as.integer(signature_rule$min_donors_supporting %||% 0L)
)
min_donor_arm_cells <- max(
  1L,
  as.integer(signature_rule$min_cells_per_donor_arm %||% 3L)
)
require_donor_support <- isTRUE(signature_rule$require_donor_support)
if (!is.finite(marker_fdr_max) || !is.finite(marker_log2fc_min) ||
    marker_log2fc_min < 0) {
  fail("signature rule thresholds must be finite and nonnegative")
}

signature_definition <- data.frame(
  state = character(),
  gene = character(),
  direction = character(),
  effect = numeric(),
  p_adj = numeric(),
  source = character(),
  signature_tier = character(),
  n_donors_evaluated = integer(),
  n_donors_supporting = integer(),
  support_fraction = numeric(),
  stringsAsFactors = FALSE
)
if (nrow(markers) && all(c("cluster", "gene", "avg_log2FC", "p_val_adj") %in% colnames(markers))) {
  keep_marker <- is.finite(markers$avg_log2FC) &
    is.finite(markers$p_val_adj) &
    markers$p_val_adj < marker_fdr_max &
    abs(markers$avg_log2FC) >= marker_log2fc_min
  signature_candidates <- data.frame(
    state = as.character(markers$cluster[keep_marker]),
    gene = as.character(markers$gene[keep_marker]),
    direction = ifelse(markers$avg_log2FC[keep_marker] > 0, "up", "down"),
    effect = as.numeric(markers$avg_log2FC[keep_marker]),
    p_adj = as.numeric(markers$p_val_adj[keep_marker]),
    source = "SCISSORS_FindSpecificMarkers",
    stringsAsFactors = FALSE
  )
  marker_donor_pseudobulk <- data.frame(
    state = character(), gene = character(), direction = character(),
    donor_id = character(), n_state_cells = integer(), n_other_cells = integer(),
    state_mean = numeric(), other_mean = numeric(), effect = numeric(),
    supporting = logical(), stringsAsFactors = FALSE
  )
  support_evaluated <- integer(nrow(signature_candidates))
  support_supporting <- integer(nrow(signature_candidates))
  support_effects <- vector("list", nrow(signature_candidates))
  if (nrow(signature_candidates)) {
    expression_for_support <- tryCatch(
      GetAssayData(integrated, assay = config$assay, layer = "data"),
      error = function(e) GetAssayData(integrated, assay = config$assay, slot = "data")
    )
    support_donor <- as.character(
      integrated@meta.data[[config$donor_id_column]]
    )
    support_state <- as.character(integrated$scissors_state)
    for (i in seq_len(nrow(signature_candidates))) {
      state <- as.character(signature_candidates$state[[i]])
      gene <- as.character(signature_candidates$gene[[i]])
      direction <- as.character(signature_candidates$direction[[i]])
      if (!gene %in% rownames(expression_for_support)) next
      state_idx <- which(support_state == state)
      effects <- numeric()
      for (donor_value in unique(support_donor)) {
        state_cells <- intersect(state_idx, which(support_donor == donor_value))
        other_cells <- setdiff(which(support_donor == donor_value), state_cells)
        if (length(state_cells) < min_donor_arm_cells ||
            length(other_cells) < min_donor_arm_cells) {
          next
        }
        state_mean <- mean(
          as.numeric(expression_for_support[gene, state_cells]), na.rm = TRUE
        )
        other_mean <- mean(
          as.numeric(expression_for_support[gene, other_cells]), na.rm = TRUE
        )
        if (!is.finite(state_mean) || !is.finite(other_mean)) next
        effect <- state_mean - other_mean
        supporting <- (direction == "up" && effect > 0) ||
          (direction == "down" && effect < 0)
        support_evaluated[[i]] <- support_evaluated[[i]] + 1L
        support_supporting[[i]] <- support_supporting[[i]] + as.integer(supporting)
        effects <- c(effects, effect)
        marker_donor_pseudobulk <- rbind(
          marker_donor_pseudobulk,
          data.frame(
            state = state,
            gene = gene,
            direction = direction,
            donor_id = donor_value,
            n_state_cells = length(state_cells),
            n_other_cells = length(other_cells),
            state_mean = state_mean,
            other_mean = other_mean,
            effect = effect,
            supporting = supporting,
            stringsAsFactors = FALSE
          )
        )
      }
      support_effects[[i]] <- effects
    }
    support_fraction <- ifelse(
      support_evaluated > 0L,
      support_supporting / support_evaluated,
      NA_real_
    )
    signature_definition <- data.frame(
      state = signature_candidates$state,
      gene = signature_candidates$gene,
      direction = signature_candidates$direction,
      effect = signature_candidates$effect,
      p_adj = signature_candidates$p_adj,
      source = signature_candidates$source,
      signature_tier = ifelse(
        support_supporting >= max(1L, min_donors_supporting) &
          support_evaluated > 0L,
        "donor_supported",
        "cell_level_candidate"
      ),
      n_donors_evaluated = support_evaluated,
      n_donors_supporting = support_supporting,
      support_fraction = support_fraction,
      stringsAsFactors = FALSE
    )
  }
  if (require_donor_support) {
    signature_definition <- signature_definition[
      signature_definition$signature_tier == "donor_supported",
      ,
      drop = FALSE
    ]
  }
  marker_donor_support <- data.frame(
    state = signature_definition$state,
    gene = signature_definition$gene,
    direction = signature_definition$direction,
    n_donors_evaluated = signature_definition$n_donors_evaluated,
    n_donors_supporting = signature_definition$n_donors_supporting,
    support_fraction = signature_definition$support_fraction,
    median_effect = vapply(
      seq_len(nrow(signature_definition)),
      function(i) {
        candidate_index <- match(
          paste(signature_definition$state[[i]], signature_definition$gene[[i]], sep = "\r"),
          paste(signature_candidates$state, signature_candidates$gene, sep = "\r")
        )
        if (is.na(candidate_index)) return(NA_real_)
        values <- support_effects[[candidate_index]]
        if (length(values)) median(values, na.rm = TRUE) else NA_real_
      },
      numeric(1)
    ),
    signature_tier = signature_definition$signature_tier,
    stringsAsFactors = FALSE
  )
} else {
  marker_donor_pseudobulk <- data.frame(
    state = character(), gene = character(), direction = character(),
    donor_id = character(), n_state_cells = integer(), n_other_cells = integer(),
    state_mean = numeric(), other_mean = numeric(), effect = numeric(),
    supporting = logical(), stringsAsFactors = FALSE
  )
  marker_donor_support <- data.frame(
    state = character(), gene = character(), direction = character(),
    n_donors_evaluated = integer(), n_donors_supporting = integer(),
    support_fraction = numeric(), median_effect = numeric(),
    signature_tier = character(), stringsAsFactors = FALSE
  )
}

fine_states <- data.frame(
  cell_id = colnames(integrated),
  broad_cluster = as.character(integrated$broad_cluster),
  cell_type = as.character(integrated@meta.data[[config$cell_type_column]]),
  scissors_state = as.character(integrated$scissors_state),
  stringsAsFactors = FALSE
)
fine_states$donor_id <- as.character(
  integrated@meta.data[[config$donor_id_column]]
)
if (any(is.na(fine_states$donor_id) | fine_states$donor_id == "")) {
  fail("blank donor IDs in single-cell metadata")
}
state_donor_summary <- aggregate(
  cell_id ~ donor_id + scissors_state,
  data = fine_states,
  FUN = length
)
colnames(state_donor_summary)[3] <- "n_cells_state_in_donor"
state_totals <- aggregate(
  n_cells_state_in_donor ~ scissors_state,
  data = state_donor_summary,
  FUN = sum
)
colnames(state_totals)[2] <- "state_total"
donor_totals <- aggregate(
  n_cells_state_in_donor ~ donor_id,
  data = state_donor_summary,
  FUN = sum
)
colnames(donor_totals)[2] <- "donor_total"
state_donor_summary <- merge(state_donor_summary, state_totals, by = "scissors_state")
state_donor_summary <- merge(state_donor_summary, donor_totals, by = "donor_id")
state_donor_summary$fraction_of_state <- (
  state_donor_summary$n_cells_state_in_donor / state_donor_summary$state_total
)
state_donor_summary$fraction_of_donor <- (
  state_donor_summary$n_cells_state_in_donor / state_donor_summary$donor_total
)

embedding_candidates <- unique(c(
  as.character(config$embedding_reduction %||% ""),
  "umap",
  "tsne",
  "pca"
))
embedding_candidates <- embedding_candidates[nzchar(embedding_candidates)]
available_embeddings <- embedding_candidates[
  embedding_candidates %in% names(integrated@reductions)
]
embedding_name <- if (length(available_embeddings)) available_embeddings[[1]] else NULL
if (is.null(embedding_name) || is.na(embedding_name)) {
  fail("no UMAP, t-SNE, or PCA embedding is available for figure export")
}
embedding <- Seurat::Embeddings(integrated, reduction = embedding_name)
if (nrow(embedding) != ncol(integrated) || ncol(embedding) < 2L) {
  fail("selected embedding dimensions do not match the integrated object")
}
if (is.null(rownames(embedding)) || !identical(rownames(embedding), colnames(integrated))) {
  fail("embedding row order does not exactly match integrated cell IDs")
}
scissors_embeddings <- data.frame(
  cell_id = rownames(embedding),
  embedding_name = embedding_name,
  embedding_1 = as.numeric(embedding[, 1]),
  embedding_2 = as.numeric(embedding[, 2]),
  broad_cluster = as.character(integrated$broad_cluster),
  scissors_state = as.character(integrated$scissors_state),
  donor_id = as.character(integrated@meta.data[[config$donor_id_column]]),
  stringsAsFactors = FALSE
)
if (any(!is.finite(scissors_embeddings$embedding_1)) ||
    any(!is.finite(scissors_embeddings$embedding_2))) {
  fail("non-finite embedding coordinates")
}

utils::write.csv(
  sil_df,
  file = file.path(out_dir, "silhouette_scores.csv"),
  row.names = FALSE,
  quote = FALSE
)
write_tsv_noquote(
  silhouette_cells,
  file.path(out_dir, "silhouette_cells.tsv")
)
write_tsv_noquote(
  silhouette_barcode_audit,
  file.path(out_dir, "silhouette_barcode_audit.tsv")
)
write_tsv_noquote(
  grid_audit,
  file.path(out_dir, "scissors_grid_audit.tsv")
)
write_tsv_noquote(
  official_selection_trace,
  file.path(out_dir, "scissors_official_selected_trace.tsv")
)
utils::write.csv(
  fine_states,
  file = file.path(out_dir, "fine_states.csv"),
  row.names = FALSE
)
utils::write.csv(
  markers,
  file = file.path(out_dir, "markers.csv"),
  row.names = FALSE
)
write_tsv_noquote(
  state_donor_summary,
  file.path(out_dir, "state_donor_summary.tsv")
)
write_tsv_noquote(
  scissors_embeddings,
  file.path(out_dir, "scissors_embeddings.tsv")
)
write_tsv_noquote(
  signature_definition,
  file.path(out_dir, "signature_definition.tsv")
)
write_tsv_noquote(
  signature_definition,
  file.path(out_dir, "state_marker_annotation.tsv")
)
write_tsv_noquote(
  marker_donor_support,
  file.path(out_dir, "marker_donor_support.tsv")
)
write_tsv_noquote(
  marker_donor_pseudobulk,
  file.path(out_dir, "donor_marker_pseudobulk.tsv")
)
writeLines(reclust_log, file.path(out_dir, "recluster_messages.txt"))
save_rds_atomic(integrated, file.path(out_dir, "scissors_object.rds"))

stage_status <- if (stability_gate_ok) "complete" else "unstable"
write_stage_metadata(
  file.path(out_dir, "stage_metadata.json"),
  list(
    status = stage_status,
    stage = "SCISSORS",
    analysis_id = config$analysis_id,
    manifest_sha256 = config$manifest_sha256,
    script_sha256 = config$script_sha256,
    config_path = attr(config, "config_path"),
    elapsed_seconds = clock_seconds() - started,
    reference_scope = reference_scope,
    reference_filter = reference_filter,
    reference_cells_before = reference_cells_before,
    reference_cells_after = ncol(seu),
    assay = config$assay,
    expression_layer = config$expression_layer,
    graph_name = config$graph_name,
    graph_nodes_checked = TRUE,
    silhouette_barcode_audit_passed = all(
      silhouette_barcode_audit$barcode_match &
        silhouette_barcode_audit$cluster_match
    ),
    silhouette_barcode_audit_path = file.path(
      out_dir, "silhouette_barcode_audit.tsv"
    ),
    seurat_v3_compatibility_rebuild = seurat_rebuilt_for_compatibility,
    compatibility_adapter = compat$adapter,
    compatibility_preprocessing = compat$preprocessing,
    scope_rationale = config$scope_rationale,
    seed = as.integer(config$random_seed %||% 312L),
    candidate_clusters = candidates,
    candidate_mode = if (length(candidate_value) == 1L &&
                         identical(as.character(candidate_value), "auto")) {
      "automatic_silhouette"
    } else {
      "user_supplied"
    },
    parameter_grid = list(
      k_vals = k_vals,
      resolution_vals = r_vals,
      cutoff_score = as.numeric(config$cutoff_score)
    ),
    grid_audit = grid_audit,
    official_selection_trace = official_selection_trace,
    grid_audit_mode = config$grid_audit_mode %||% "official_rerun",
    grid_audit_rows = nrow(grid_audit),
    grid_audit_source = if (identical(config$grid_audit_mode %||% "official_rerun", "official_rerun")) {
      "official_ReclusterCells_rerun_per_candidate_grid"
    } else {
      "selected_console_only"
    },
    grid_audit_eligibility = "strictly_greater_than_cutoff",
    grid_audit_best_unconstrained_and_eligible_separated = TRUE,
    grid_audit_official_match_field = "matches_official_selection",
    grid_audit_boundary = paste(
      "The upstream ReclusterCells() return object does not expose sil_scores.",
      "When grid_audit_mode=official_rerun, the adapter reruns each candidate",
      "with the public official function, computes the same mean of",
      "cluster-level silhouettes, and preserves grid order and middle-tie",
      "selection. This is an audit wrapper, not an upstream return field."
    ),
    subcluster_counts = I(as.integer(subcluster_counts)),
    stability_status = stability_status,
    stability_passed = stability_passed,
    stability_applicable = stability_applicable,
    stability_gate_ok = stability_gate_ok,
    stability_summary = stability_summary,
    state_jaccard = state_jaccard,
    state_jaccard_pairs = state_jaccard_pairs,
    state_stability = state_stability,
    state_stability_path = file.path(out_dir, "state_stability.csv"),
    jaccard_matching_method = "global_max_weight_assignment",
    stability_run_unit = "run_name_by_baseline_state",
    stability_missing_state_policy = "jaccard_zero_counted_as_failure",
    stability_min_run_fraction_states_passing_jaccard = as.numeric(
      stability$min_run_fraction_states_passing_jaccard %||% 0.8
    ),
    recluster_messages = reclust_log,
    fine_state_counts = as.list(table(integrated$scissors_state)),
    donor_count = length(unique(fine_states$donor_id)),
    signature_gene_count = nrow(signature_definition),
    marker_donor_support_gene_count = nrow(marker_donor_support),
    marker_donor_support_summary = if (nrow(marker_donor_support)) {
      as.list(table(
        marker_donor_support$n_donors_supporting > 1L
      ))
    } else {
      list()
    },
    signature_boundary = paste(
      "signature_definition.tsv is a state-marker annotation unless a",
      "donor-support rule was prespecified. Cell-level SCISSORS markers remain",
      "candidates; donor pseudobulk and external replication are separate",
      "evidence requirements."
    ),
    signature_rule = list(
      marker_fdr_max = marker_fdr_max,
      marker_log2fc_min = marker_log2fc_min,
      min_donors_supporting = min_donors_supporting,
      min_cells_per_donor_arm = min_donor_arm_cells,
      require_donor_support = require_donor_support
    ),
    signature_rule_input = config$signature_rule %||% list(),
    signature_rule_applied = require_donor_support,
    signature_tier_counts = as.list(table(signature_definition$signature_tier)),
    marker_donor_support_path = file.path(out_dir, "marker_donor_support.tsv"),
    donor_marker_pseudobulk_path = file.path(out_dir, "donor_marker_pseudobulk.tsv"),
    embedding_name = embedding_name,
    package_versions = package_versions(c("R", "Seurat", "SCISSORS")),
    session = list(R.version.string = R.version.string, platform = R.version$platform),
    warnings = character()
  )
)

if (!identical(stage_status, "complete")) {
  quit(save = "no", status = 2)
}
