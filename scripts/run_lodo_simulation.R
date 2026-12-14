#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args_all[grepl("^--file=", args_all)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[[1]])) else getwd()
source(file.path(script_dir, "r_utils.R"))

config <- read_config()
required <- c(
  "single_cell_rds", "output_dir", "assay", "cell_type_column",
  "cell_state_column", "donor_id_column", "mixtures_per_donor",
  "mixture_cells", "dirichlet_alpha", "min_cells_per_state",
  "reference_scale"
)
missing <- required[vapply(required, function(x) is.null(config[[x]]), logical(1))]
if (length(missing)) fail("LODO config is missing: ", paste(missing, collapse = ", "))
require_packages(c("Seurat", "SeuratObject", "BayesPrism", "Matrix"))
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(BayesPrism)
  library(Matrix)
})

out_dir <- normalizePath(config$output_dir, mustWork = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (length(list.files(out_dir, all.files = FALSE, no.. = TRUE))) {
  fail("LODO output directory is not empty: ", out_dir)
}
started <- clock_seconds()
seu <- readRDS(normalizePath(config$single_cell_rds, mustWork = TRUE))
if (!inherits(seu, "Seurat")) fail("single_cell_rds must contain a Seurat object")
if (anyDuplicated(colnames(seu))) fail("duplicate single-cell barcodes")
for (column in c(
  config$cell_type_column, config$cell_state_column, config$donor_id_column
)) {
  if (!column %in% colnames(seu@meta.data)) fail("metadata column not found: ", column)
}
counts <- tryCatch(
  GetAssayData(seu, assay = config$assay, layer = "counts"),
  error = function(e) GetAssayData(seu, assay = config$assay, slot = "counts")
)
if (!inherits(counts, "dgCMatrix")) counts <- as(counts, "dgCMatrix")
if (is.null(rownames(counts)) || anyDuplicated(rownames(counts))) {
  fail("single-cell counts require unique gene IDs")
}
if (is.null(colnames(counts)) || !identical(colnames(counts), colnames(seu))) {
  fail("single-cell counts columns do not exactly match Seurat cell order")
}
reference_scale <- as.character(config$reference_scale)
if (!identical(reference_scale, "raw_counts")) {
  fail(
    "deconvolution LODO requires reference_scale=raw_counts; ",
    "it synthesizes count mixtures and does not back-transform linear or log data"
  )
}
reference_values <- counts@x
if (any(!is.finite(reference_values)) || any(reference_values < 0)) {
  fail("BayesPrism LODO reference counts contain negative or non-finite values")
}
if (any(abs(reference_values - round(reference_values)) > 1e-8)) {
  fail(
    "reference_scale=raw_counts but the LODO reference matrix is not integer-like; ",
    "refusing to synthesize count mixtures from normalized values"
  )
}
cell_type <- as.character(seu@meta.data[[config$cell_type_column]])
cell_state <- as.character(seu@meta.data[[config$cell_state_column]])
donor <- as.character(seu@meta.data[[config$donor_id_column]])
if (any(is.na(cell_type) | cell_type == "") ||
    any(is.na(cell_state) | cell_state == "") ||
    any(is.na(donor) | donor == "")) {
  fail("blank cell type, state, or donor labels")
}
donors <- sort(unique(donor))
if (length(donors) < 3L) fail("LODO simulation requires at least three donors")

species <- as.character(config$species %||% "hs")
removed_groups <- as_character_vector(config$gene_groups_to_remove)
cleanup <- isTRUE(config$cleanup_genes)
mixtures_per_donor <- as.integer(config$mixtures_per_donor)
mixture_cells <- as.integer(config$mixture_cells)
dirichlet_alpha <- as.numeric(config$dirichlet_alpha %||% 1)
min_cells <- as.integer(config$min_cells_per_state)
if (mixtures_per_donor < 1L || mixture_cells < 10L || dirichlet_alpha <= 0) {
  fail("invalid LODO simulation sizes")
}

set.seed(as.integer(config$simulation_seed %||% config$gibbs_seed %||% 123L))
predictions <- list()
skipped_donors <- data.frame(
  held_out_donor = character(),
  reason = character(),
  stringsAsFactors = FALSE
)
run_index <- 0L
for (held_out_donor in donors) {
  held_idx <- which(donor == held_out_donor)
  ref_idx <- which(donor != held_out_donor)
  held_states <- unique(cell_state[held_idx])
  reference_state_counts <- table(cell_state[ref_idx])
  missing_states <- held_states[!held_states %in% names(reference_state_counts)]
  short_states <- held_states[
    is.na(reference_state_counts[held_states]) |
      reference_state_counts[held_states] < min_cells
  ]
  if (length(missing_states) || length(short_states)) {
    warning(
      "Skipping donor ", held_out_donor, ": reference is missing/short for states ",
      paste(unique(c(missing_states, short_states)), collapse = ", ")
    )
    skipped_donors <- rbind(
      skipped_donors,
      data.frame(
        held_out_donor = held_out_donor,
        reason = "reference_missing_or_short_state",
        stringsAsFactors = FALSE
      )
    )
    next
  }

  reference <- Matrix::t(counts[, ref_idx, drop = FALSE])
  ref_type <- cell_type[ref_idx]
  ref_state <- cell_state[ref_idx]
  if (cleanup) {
    reference <- BayesPrism::cleanup.genes(
      reference,
      input.type = "count.matrix",
      species = species,
      gene.group = removed_groups,
      exp.cells = 1
    )
  }
  if (ncol(reference) < 100L) {
    warning("Skipping donor ", held_out_donor, ": fewer than 100 reference genes")
    skipped_donors <- rbind(
      skipped_donors,
      data.frame(
        held_out_donor = held_out_donor,
        reason = "fewer_than_100_reference_genes",
        stringsAsFactors = FALSE
      )
    )
    next
  }

  truth <- matrix(
    0,
    nrow = mixtures_per_donor,
    ncol = length(held_states),
    dimnames = list(NULL, held_states)
  )
  mixtures <- matrix(
    0,
    nrow = mixtures_per_donor,
    ncol = ncol(reference),
    dimnames = list(NULL, colnames(reference))
  )
  for (mixture_index in seq_len(mixtures_per_donor)) {
    weights <- as.numeric(stats::rgamma(length(held_states), dirichlet_alpha, 1))
    if (sum(weights) <= 0) weights <- rep(1, length(held_states))
    weights <- weights / sum(weights)
    state_counts <- as.integer(stats::rmultinom(1, mixture_cells, weights))
    names(state_counts) <- held_states
    sampled_cells <- unlist(lapply(held_states, function(state) {
      available <- held_idx[cell_state[held_idx] == state]
      if (!length(available)) character()
      sample(available, size = state_counts[[state]], replace = TRUE)
    }))
    if (!length(sampled_cells)) fail("empty simulated mixture")
    sampled_table <- table(sampled_cells)
    matrix_columns <- as.integer(names(sampled_table))
    matrix_counts <- as.numeric(sampled_table)
    simulated <- as.numeric(
      counts[, matrix_columns, drop = FALSE] %*% Matrix::Matrix(matrix_counts, ncol = 1)
    )
    names(simulated) <- rownames(counts)
    shared <- intersect(names(simulated), colnames(reference))
    mixtures[mixture_index, shared] <- simulated[shared]
    # The mixture is generated from state_counts, so the truth must use the
    # same multinomial draw. Re-tabulating unique sampled cell IDs would discard
    # replacement multiplicity and make the LODO target inconsistent.
    truth[mixture_index, names(state_counts)] <- as.numeric(state_counts) / sum(state_counts)
    if (abs(sum(truth[mixture_index, ]) - 1) > 1e-10) {
      fail("LODO ground-truth fraction does not sum to one")
    }
  }
  mixtures <- mixtures[, colSums(mixtures) > 0, drop = FALSE]
  shared <- intersect(colnames(reference), colnames(mixtures))
  if (length(shared) < 100L) {
    warning("Skipping donor ", held_out_donor, ": fewer than 100 shared mixture genes")
    skipped_donors <- rbind(
      skipped_donors,
      data.frame(
        held_out_donor = held_out_donor,
        reason = "fewer_than_100_shared_mixture_genes",
        stringsAsFactors = FALSE
      )
    )
    next
  }
  reference <- reference[, shared, drop = FALSE]
  mixtures <- mixtures[, shared, drop = FALSE]

  prism <- BayesPrism::new.prism(
    reference = reference,
    mixture = mixtures,
    input.type = "count.matrix",
    cell.type.labels = ref_type,
    cell.state.labels = ref_state,
    key = NULL,
    outlier.cut = as.numeric(config$outlier_cut %||% 0.01),
    outlier.fraction = as.numeric(config$outlier_fraction %||% 0.1)
  )
  fit <- BayesPrism::run.prism(
    prism = prism,
    n.cores = max(1L, as.integer(config$n_cores %||% 1L)),
    update.gibbs = FALSE,
    gibbs.control = list(
      chain.length = as.integer(config$simulation_chain_length %||% 300L),
      burn.in = as.integer(config$simulation_burn_in %||% 100L),
      thinning = as.integer(config$simulation_thinning %||% 2L),
      seed = as.integer(config$gibbs_seed %||% 123L)
    )
  )
  predicted <- BayesPrism::get.fraction(
    fit, which.theta = "first", state.or.type = "state"
  )
  if (!is.matrix(predicted) && !is.data.frame(predicted)) {
    fail("BayesPrism LODO prediction output is not a matrix/data.frame")
  }
  if (nrow(predicted) != nrow(truth)) {
    fail(
      "BayesPrism LODO returned ", nrow(predicted),
      " mixture rows; expected ", nrow(truth)
    )
  }
  expected_states <- colnames(truth)
  for (mixture_index in seq_len(nrow(truth))) {
    for (state in expected_states) {
      run_index <- run_index + 1L
      returned <- state %in% colnames(predicted)
      predicted_value <- if (returned) {
        as.numeric(predicted[mixture_index, state])
      } else {
        NA_real_
      }
      prediction_status <- if (!returned) {
        "missing_state"
      } else if (!is.finite(predicted_value)) {
        "nonfinite_prediction"
      } else {
        "ok"
      }
      predictions[[run_index]] <- data.frame(
        held_out_donor = held_out_donor,
        mixture = mixture_index,
        state = state,
        truth_fraction = as.numeric(truth[mixture_index, state]),
        predicted_fraction = predicted_value,
        state_observed_in_heldout_donor = state %in% held_states,
        state_present_in_reference = state %in%
          names(reference_state_counts)[reference_state_counts >= min_cells],
        state_returned_by_model = returned,
        prediction_status = prediction_status,
        stringsAsFactors = FALSE
      )
    }
  }
}
if (!length(predictions)) fail("no donor passed LODO simulation prerequisites")
predictions <- do.call(rbind, predictions)
write_tsv_noquote(predictions, file.path(out_dir, "lodo_predictions.tsv"))

metric_rows <- lapply(unique(predictions$state), function(state) {
  data <- predictions[predictions$state == state, , drop = FALSE]
  available <- data$prediction_status == "ok" &
    is.finite(data$predicted_fraction)
  usable <- data[available, , drop = FALSE]
  if (nrow(usable) < 3L || stats::sd(usable$truth_fraction) == 0) {
    pearson <- spearman <- NA_real_
  } else {
    pearson <- stats::cor(
      usable$truth_fraction, usable$predicted_fraction, method = "pearson"
    )
    spearman <- stats::cor(
      usable$truth_fraction, usable$predicted_fraction, method = "spearman"
    )
  }
  error <- usable$predicted_fraction - usable$truth_fraction
  data.frame(
    state = state,
    n_observations = nrow(data),
    n_predictions = nrow(usable),
    n_missing_or_nonfinite = nrow(data) - nrow(usable),
    prediction_coverage_fraction = if (nrow(data)) nrow(usable) / nrow(data) else NA_real_,
    truth_min = min(data$truth_fraction),
    truth_median = stats::median(data$truth_fraction),
    observed_pearson = pearson,
    observed_spearman = spearman,
    rmse = if (length(error)) sqrt(mean(error^2)) else NA_real_,
    mae = if (length(error)) mean(abs(error)) else NA_real_,
    bias = if (length(error)) mean(error) else NA_real_,
    stringsAsFactors = FALSE
  )
})
metrics <- do.call(rbind, metric_rows)
write_tsv_noquote(metrics, file.path(out_dir, "lodo_metrics.tsv"))

coverage_rows <- lapply(
  split(
    predictions,
    list(predictions$held_out_donor, predictions$state),
    drop = TRUE
  ),
  function(data) {
    data.frame(
      held_out_donor = data$held_out_donor[[1]],
      state = data$state[[1]],
      n_expected_mixtures = nrow(data),
      n_predicted_mixtures = sum(
        data$prediction_status == "ok" & is.finite(data$predicted_fraction)
      ),
      n_missing_or_nonfinite = sum(
        data$prediction_status != "ok" | !is.finite(data$predicted_fraction)
      ),
      state_returned_by_model = any(data$state_returned_by_model),
      prediction_coverage_fraction = mean(
        data$prediction_status == "ok" & is.finite(data$predicted_fraction)
      ),
      stringsAsFactors = FALSE
    )
  }
)
coverage <- do.call(rbind, coverage_rows)
write_tsv_noquote(coverage, file.path(out_dir, "lodo_state_coverage.tsv"))

median_pearson <- stats::median(metrics$observed_pearson, na.rm = TRUE)
median_rmse <- stats::median(metrics$rmse, na.rm = TRUE)
min_pearson <- as.numeric(config$min_median_pearson %||% 0.8)
max_rmse <- as.numeric(config$max_median_rmse %||% 0.1)
min_donor_fraction <- as.numeric(config$min_donor_included_fraction %||% 0.8)
min_state_fraction <- as.numeric(config$min_state_evaluated_fraction %||% 0.8)
if (!is.finite(min_donor_fraction) || min_donor_fraction < 0 || min_donor_fraction > 1) {
  fail("min_donor_included_fraction must be in [0, 1]")
}
if (!is.finite(min_state_fraction) || min_state_fraction < 0 || min_state_fraction > 1) {
  fail("min_state_evaluated_fraction must be in [0, 1]")
}
included_donor_fraction <- length(unique(predictions$held_out_donor)) / length(donors)
evaluated_state_fraction <- mean(
  predictions$prediction_status == "ok" &
    is.finite(predictions$predicted_fraction)
)
missing_state_opportunities <- sum(
  predictions$prediction_status != "ok" |
    !is.finite(predictions$predicted_fraction)
)
missing_states <- sort(unique(predictions$state[
  predictions$prediction_status != "ok" |
    !is.finite(predictions$predicted_fraction)
]))
passed <- is.finite(median_pearson) && is.finite(median_rmse) &&
  median_pearson >= min_pearson && median_rmse <= max_rmse &&
  included_donor_fraction >= min_donor_fraction &&
  evaluated_state_fraction >= min_state_fraction
summary <- list(
  passed = passed,
  lodo_type = "deconvolution_lodo",
  donors_included = length(unique(predictions$held_out_donor)),
  donor_names = I(unique(predictions$held_out_donor)),
  eligible_donor_count = length(donors),
  skipped_donors = skipped_donors,
  included_donor_fraction = included_donor_fraction,
  evaluated_state_fraction = evaluated_state_fraction,
  prediction_coverage_fraction = evaluated_state_fraction,
  missing_state_opportunities = missing_state_opportunities,
  missing_states = I(missing_states),
  state_coverage_path = file.path(out_dir, "lodo_state_coverage.tsv"),
  states = I(sort(unique(predictions$state))),
  median_state_pearson = median_pearson,
  median_state_rmse = median_rmse,
  thresholds = list(
    min_median_pearson = min_pearson,
    max_median_rmse = max_rmse,
    min_donor_included_fraction = min_donor_fraction,
    min_state_evaluated_fraction = min_state_fraction
  ),
  interpretation = paste(
    "Leave-one-donor-out single-cell pseudobulk simulation;",
    "this is internal identifiability evidence, not external validation."
  )
)
writeLines(
  jsonlite::toJSON(summary, auto_unbox = TRUE, pretty = TRUE, digits = NA),
  file.path(out_dir, "lodo_summary.json")
)

write_stage_metadata(
  file.path(out_dir, "stage_metadata.json"),
  list(
    status = if (passed) "complete" else "failed_gate",
    stage = "Deconvolution LODO",
    analysis_id = config$analysis_id,
    manifest_sha256 = config$manifest_sha256,
    script_sha256 = config$script_sha256,
    config_path = attr(config, "config_path"),
    elapsed_seconds = clock_seconds() - started,
    lodo_type = "deconvolution_lodo",
    mixtures_per_donor = mixtures_per_donor,
    mixture_cells = mixture_cells,
    dirichlet_alpha = dirichlet_alpha,
    simulation_seed = as.integer(config$simulation_seed %||% config$gibbs_seed %||% 123L),
    gibbs_seed = as.integer(config$gibbs_seed %||% 123L),
    summary = summary,
    package_versions = package_versions(c("R", "Seurat", "BayesPrism"))
  )
)

if (!passed) quit(save = "no", status = 2)
