#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args_all[grepl("^--file=", args_all)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[[1]])) else getwd()
source(file.path(script_dir, "r_utils.R"))

config <- read_config()
required <- c(
  "single_cell_rds", "bulk_path", "phenotype_path", "output_dir",
  "bulk_orientation", "sample_id_column", "assay", "expression_layer",
  "graph_name", "network_alignment", "cell_type_column", "outcome",
  "cutoff", "run_reliability_test", "donor_id_column", "cv_policy",
  "bulk_expression_scale", "bulk_normalization_method",
  "bulk_platform", "tissue_compartment"
)
missing <- required[vapply(required, function(x) is.null(config[[x]]), logical(1))]
if (length(missing)) fail("Scissor config is missing: ", paste(missing, collapse = ", "))
if (!identical(config$bulk_orientation, "genes_by_samples")) {
  fail("Scissor adapter currently requires tables.bulk_orientation = genes_by_samples")
}
if (!identical(config$assay, "RNA")) {
  fail("the official Scissor R implementation requires the RNA assay")
}
if (!identical(config$expression_layer, "data")) {
  fail("the official Scissor R implementation expects the normalized RNA 'data' layer")
}
if (!identical(config$network_alignment, "barcode_strict")) {
  fail("network_alignment must be barcode_strict")
}
bulk_expression_scale <- tolower(as.character(config$bulk_expression_scale))
allowed_bulk_scales <- c(
  "raw_counts", "counts_per_million", "normalized_linear",
  "log_expression", "unknown"
)
if (!bulk_expression_scale %in% allowed_bulk_scales) {
  fail("unsupported bulk_expression_scale")
}
if (identical(bulk_expression_scale, "unknown")) {
  fail("bulk_expression_scale must be declared before Scissor fitting")
}
if (identical(bulk_expression_scale, "raw_counts") &&
    !isTRUE(config$allow_raw_bulk_counts)) {
  fail(
    "raw bulk counts are blocked by default; normalize or explicitly review ",
    "allow_raw_bulk_counts=true"
  )
}
if (!nzchar(trimws(as.character(config$bulk_normalization_method))) ||
    !nzchar(trimws(as.character(config$bulk_platform))) ||
    !nzchar(trimws(as.character(config$tissue_compartment)))) {
  fail("bulk normalization, platform, and tissue/compartment metadata are required")
}

require_packages(c("Seurat", "SeuratObject", "Scissor", "Matrix", "preprocessCore"))
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Scissor)
  library(Matrix)
})

out_dir <- normalizePath(config$output_dir, mustWork = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
existing <- list.files(out_dir, all.files = FALSE, no.. = TRUE)
if (length(existing)) fail("Scissor output directory is not empty: ", out_dir)

started <- clock_seconds()
seu <- readRDS(normalizePath(config$single_cell_rds, mustWork = TRUE))
if (!inherits(seu, "Seurat")) fail("single_cell_rds must contain a Seurat object")
if (anyDuplicated(colnames(seu))) fail("single-cell object has duplicate cell IDs")
has_scissors_state <- "scissors_state" %in% colnames(seu@meta.data)

compat <- coerce_seurat_v3_compatible(
  seu,
  assay = config$assay,
  n_hvg = 3000L,
  n_cores = 1L,
  preprocessing = config$compatibility %||% list()
)
seu <- compat$object
graph_rebuilt <- compat$rebuilt

if (!config$graph_name %in% names(seu@graphs)) {
  fail(
    "configured graph is absent: ", config$graph_name,
    "; available: ", paste(names(seu@graphs), collapse = ", ")
  )
}
graph <- seu@graphs[[config$graph_name]]
cell_ids <- colnames(seu)
if (nrow(graph) != length(cell_ids) || ncol(graph) != length(cell_ids)) {
  fail("graph dimensions do not match the single-cell expression columns")
}
if (is.null(rownames(graph)) || is.null(colnames(graph))) {
  fail("barcode_strict alignment requires named graph nodes")
}
if (!setequal(rownames(graph), cell_ids) || !setequal(colnames(graph), cell_ids)) {
  fail("graph node names and single-cell barcodes are not identical sets")
}
graph <- graph[cell_ids, cell_ids, drop = FALSE]
seu@graphs$RNA_snn <- graph

expression <- tryCatch(
  GetAssayData(seu, assay = config$assay, layer = config$expression_layer),
  error = function(e) GetAssayData(seu, assay = config$assay, slot = config$expression_layer)
)
if (is.null(colnames(expression)) || !identical(colnames(expression), cell_ids)) {
  fail("normalized expression columns do not match Seurat cell barcodes exactly")
}
if (is.null(rownames(expression)) || anyDuplicated(rownames(expression))) {
  fail("single-cell expression requires unique gene IDs")
}

bulk <- read_genes_by_samples(
  normalizePath(config$bulk_path, mustWork = TRUE),
  config$delimiter %||% "auto"
)
phenotype <- read_delimited(
  normalizePath(config$phenotype_path, mustWork = TRUE),
  config$delimiter %||% "auto"
)
sample_column <- config$sample_id_column %||% "sample_id"
if (!sample_column %in% colnames(phenotype)) {
  fail("phenotype table lacks sample ID column: ", sample_column)
}
phenotype_ids <- trimws(as.character(phenotype[[sample_column]]))
if (anyDuplicated(phenotype_ids)) fail("duplicate phenotype sample IDs")
bulk_ids <- trimws(colnames(bulk))
missing_phenotype <- setdiff(bulk_ids, phenotype_ids)
if (length(missing_phenotype)) {
  fail("phenotype is missing bulk sample IDs: ", paste(missing_phenotype, collapse = ", "))
}
extra_phenotype <- setdiff(phenotype_ids, bulk_ids)
if (length(extra_phenotype)) {
  fail(
    "phenotype contains sample IDs absent from bulk columns: ",
    paste(extra_phenotype, collapse = ", ")
  )
}
phenotype_index <- match(bulk_ids, phenotype_ids)
phenotype <- phenotype[phenotype_index, , drop = FALSE]
phenotype_ids <- phenotype_ids[phenotype_index]
if (!identical(phenotype_ids, bulk_ids)) {
  fail("explicit sample-ID alignment failed")
}

donor_column <- as.character(config$donor_id_column)
if (!donor_column %in% colnames(phenotype)) {
  fail("phenotype table lacks donor ID column: ", donor_column)
}
donor_ids <- trimws(as.character(phenotype[[donor_column]]))
if (any(is.na(donor_ids) | donor_ids == "")) {
  fail("blank donor IDs in Scissor training phenotype")
}
if (anyDuplicated(phenotype_ids)) fail("duplicate phenotype sample IDs")

cv_policy <- as.character(config$cv_policy)
if (!cv_policy %in% c(
  "require_unique_donors",
  "one_representative_sample_per_donor",
  "custom_grouped_cv_supplement"
)) {
  fail("unsupported Scissor cv_policy: ", cv_policy)
}

if (identical(cv_policy, "one_representative_sample_per_donor")) {
  representative_path <- config$representative_sample_path
  if (is.null(representative_path) || length(representative_path) == 0L ||
      is.na(representative_path) || !nzchar(as.character(representative_path))) {
    fail(
      "one_representative_sample_per_donor requires ",
      "scissor.representative_sample_path"
    )
  }
  representative <- read_delimited(
    normalizePath(representative_path, mustWork = TRUE),
    "auto"
  )
  representative_column <- config$representative_sample_id_column %||% sample_column
  if (!representative_column %in% colnames(representative)) {
    if (!ncol(representative)) fail("representative sample file has no columns")
    representative_column <- colnames(representative)[[1]]
  }
  selected_ids <- unique(trimws(as.character(representative[[representative_column]])))
  missing_selected <- setdiff(selected_ids, bulk_ids)
  if (length(missing_selected)) {
    fail(
      "representative sample file contains samples absent from bulk: ",
      paste(missing_selected, collapse = ", ")
    )
  }
  selected_index <- match(selected_ids, bulk_ids)
  bulk <- bulk[, selected_ids, drop = FALSE]
  phenotype <- phenotype[selected_index, , drop = FALSE]
  phenotype_ids <- selected_ids
  bulk_ids <- selected_ids
  donor_ids <- donor_ids[selected_index]
}

donor_map <- data.frame(
  sample_id = bulk_ids,
  donor_id = donor_ids,
  stringsAsFactors = FALSE
)
donor_counts <- table(donor_map$donor_id)
repeated_donors <- names(donor_counts[donor_counts > 1L])
if (identical(cv_policy, "one_representative_sample_per_donor") &&
    length(repeated_donors)) {
  fail(
    "representative sample selection still contains repeated donors: ",
    paste(repeated_donors, collapse = ", ")
  )
}
donor_independence_verified <- length(repeated_donors) == 0L ||
  identical(cv_policy, "one_representative_sample_per_donor")
exploratory_override <- isTRUE(config$allow_exploratory_sample_cv) ||
  identical(cv_policy, "custom_grouped_cv_supplement")
donor_cv_blocked <- length(repeated_donors) > 0L &&
  !donor_independence_verified &&
  !exploratory_override
exploratory_sample_cv <- length(repeated_donors) > 0L &&
  !donor_independence_verified
write_tsv_noquote(
  donor_map,
  file.path(out_dir, "scissor_sample_donor_map.tsv")
)
writeLines(
  jsonlite::toJSON(
    list(
      sample_count = nrow(donor_map),
      donor_count = length(unique(donor_map$donor_id)),
      repeated_donors = I(repeated_donors),
      cv_policy = cv_policy,
      official_lambda_cv_unit = "bulk_sample",
      official_reliability_cv_unit = "bulk_sample",
      donor_independence_verified = donor_independence_verified,
      official_cv_donor_independent = donor_independence_verified,
      stage_blocked_for_official_cv = donor_cv_blocked,
      exploratory_sample_cv = exploratory_sample_cv,
      exploratory_override_requested = exploratory_override,
      confirmatory_evidence_allowed = donor_independence_verified,
      custom_grouped_cv_required = !donor_independence_verified,
      note = paste(
        "Official Scissor lambda tuning and reliability.test() do not expose",
        "a donor-grouped fold argument. Any grouped-CV result is custom."
      )
    ),
    auto_unbox = TRUE,
    pretty = TRUE,
    digits = NA
  ),
  file.path(out_dir, "scissor_donor_cv_audit.json")
)
if (donor_cv_blocked) {
  warning(
    "Repeated donor IDs detected. Official Scissor sample-level CV is unsafe ",
    "for a donor-independent claim; stage will be marked blocked_donor_cv."
  )
  write_stage_metadata(
    file.path(out_dir, "stage_metadata.json"),
    list(
      status = "blocked_donor_cv",
      stage = "Scissor",
      analysis_id = config$analysis_id,
      manifest_sha256 = config$manifest_sha256,
      script_sha256 = config$script_sha256,
      config_path = attr(config, "config_path"),
      donor_cv_policy = cv_policy,
      donor_cv_blocked = TRUE,
      donor_independence_verified = FALSE,
      official_cv_donor_independent = FALSE,
      custom_grouped_cv_required = TRUE,
      blocked_reason = paste(
        "Official Scissor was not called. Use a representative-sample map,",
        "or explicitly set allow_exploratory_sample_cv only for an isolated",
        "exploratory result; grouped-CV remains a separate custom audit."
      )
    )
  )
  quit(save = "no", status = 2)
} else if (!donor_independence_verified) {
  warning(
    "Repeated donor IDs detected under custom_grouped_cv_supplement. ",
    "The official sample-level CV remains non-donor-independent; ",
    "the result is exploratory and the separate custom grouped-CV audit is",
    "required for the sensitivity claim."
  )
}

outcome <- config$outcome
family <- tolower(as.character(outcome$family))
if (!family %in% c("gaussian", "binomial", "cox")) {
  fail("unsupported outcome family: ", family)
}

tag <- NULL
if (family %in% c("gaussian", "binomial")) {
  column <- as.character(outcome$variable)
  if (!column %in% colnames(phenotype)) {
    fail("phenotype column not found: ", column)
  }
  raw <- phenotype[[column]]
  if (family == "binomial") {
    positive <- outcome$positive_value
    if (is.null(positive)) fail("outcome.positive_value is required for binomial")
    positive_text <- as.character(positive)
    raw_text <- as.character(raw)
    raw_numeric <- suppressWarnings(as.numeric(raw_text))
    positive_numeric <- suppressWarnings(as.numeric(positive_text))
    if (!is.na(positive_numeric) && !any(is.na(raw_numeric))) {
      y <- as.integer(raw_numeric == positive_numeric)
    } else {
      y <- as.integer(raw_text == positive_text)
    }
    if (length(unique(y)) != 2L) {
      fail("positive_value must identify exactly one of two phenotype classes")
    }
    negative_label <- setdiff(unique(raw_text), positive_text)
    tag <- c(negative_label[[1]], positive_text)
  } else {
    y <- suppressWarnings(as.numeric(raw))
    if (any(!is.finite(y))) fail("gaussian outcome must be numeric")
    tag <- names(table(y))
  }
} else {
  time_column <- as.character(outcome$time)
  status_column <- as.character(outcome$status)
  if (!all(c(time_column, status_column) %in% colnames(phenotype))) {
    fail("survival time/status columns are missing")
  }
  time_value <- suppressWarnings(as.numeric(phenotype[[time_column]]))
  status_value <- suppressWarnings(as.numeric(phenotype[[status_column]]))
  if (any(!is.finite(time_value)) || any(time_value < 0)) {
    fail("survival time must be nonnegative and finite")
  }
  if (any(!status_value %in% c(0, 1))) fail("survival status must be encoded 0/1")
  y <- cbind(time = time_value, status = status_value)
  rownames(y) <- phenotype_ids
}

alpha_value <- as_numeric_vector(config$alpha)
if (length(alpha_value) == 0L) {
  alpha_value <- NULL
} else if (any(!is.finite(alpha_value)) || any(alpha_value < 0 | alpha_value > 1)) {
  fail("alpha values must be finite and within [0, 1]")
}

scissor_save <- file.path(out_dir, "Scissor_inputs.RData")
infos <- NULL
scissor_console <- capture.output({
  infos <- Scissor::Scissor(
    bulk_dataset = bulk,
    sc_dataset = seu,
    phenotype = y,
    tag = tag,
    alpha = alpha_value,
    cutoff = as.numeric(config$cutoff),
    family = family,
    Save_file = scissor_save
  )
}, type = "output")
writeLines(scissor_console, file.path(out_dir, "scissor_console.txt"))

parse_alpha_trace <- function(lines) {
  alpha_index <- grep("alpha = ", lines)
  result <- data.frame(
    alpha = numeric(),
    scissor_positive = integer(),
    scissor_negative = integer(),
    selected_fraction = numeric(),
    source = character(),
    stringsAsFactors = FALSE
  )
  if (!length(alpha_index)) return(result)
  for (line_index in alpha_index) {
    line <- lines[[line_index]]
    alpha_match <- regexec("alpha = ([0-9.eE+-]+)", line)
    alpha_parts <- regmatches(line, alpha_match)[[1]]
    selection_line <- if (line_index + 1L <= length(lines)) {
      lines[[line_index + 1L]]
    } else {
      ""
    }
    fraction_line <- if (line_index + 2L <= length(lines)) {
      lines[[line_index + 2L]]
    } else {
      ""
    }
    selection_match <- regexec(
      "identified ([0-9]+) Scissor\\+ cells and ([0-9]+) Scissor- cells",
      selection_line
    )
    selection_parts <- regmatches(selection_line, selection_match)[[1]]
    fraction_match <- regexec("selected cell is: ([0-9.]+)%", fraction_line)
    fraction_parts <- regmatches(fraction_line, fraction_match)[[1]]
    result <- rbind(
      result,
      data.frame(
        alpha = if (length(alpha_parts) >= 2L) as.numeric(alpha_parts[[2]]) else NA_real_,
        scissor_positive = if (length(selection_parts) >= 3L) as.integer(selection_parts[[2]]) else NA_integer_,
        scissor_negative = if (length(selection_parts) >= 3L) as.integer(selection_parts[[3]]) else NA_integer_,
        selected_fraction = if (length(fraction_parts) >= 2L) as.numeric(fraction_parts[[2]]) / 100 else NA_real_,
        source = "official_console",
        stringsAsFactors = FALSE
      )
    )
  }
  result
}
alpha_trace <- parse_alpha_trace(scissor_console)
alpha_trace_status <- if (!nrow(alpha_trace)) {
  "unparsed_no_alpha_output"
} else if (any(!is.finite(alpha_trace$alpha)) ||
           any(!is.finite(alpha_trace$scissor_positive)) ||
           any(!is.finite(alpha_trace$scissor_negative)) ||
           any(!is.finite(alpha_trace$selected_fraction))) {
  "incomplete"
} else if (!is.null(alpha_value) &&
           length(alpha_value) != nrow(alpha_trace)) {
  "incomplete_alpha_count_mismatch"
} else {
  "complete"
}
alpha_trace_complete <- identical(alpha_trace_status, "complete")
write_tsv_noquote(alpha_trace, file.path(out_dir, "scissor_alpha_trace.tsv"))

required_result_fields <- c("para", "Coefs", "Scissor_pos", "Scissor_neg")
if (!all(required_result_fields %in% names(infos))) {
  fail(
    "installed Scissor result lacks expected fields: ",
    paste(setdiff(required_result_fields, names(infos)), collapse = ", ")
  )
}
cell_ids <- colnames(seu)

input_env <- new.env(parent = emptyenv())
loaded_names <- load(scissor_save, envir = input_env)
required_archive <- c("X", "Y", "network", "Expression_bulk", "Expression_cell")
if (!all(required_archive %in% loaded_names)) {
  fail(
    "Scissor input archive is missing fields: ",
    paste(setdiff(required_archive, loaded_names), collapse = ", ")
  )
}
if (!identical(dim(input_env$X), c(ncol(bulk), length(cell_ids)))) {
  fail("saved Scissor X dimensions do not equal bulk samples x cells")
}
if (is.null(colnames(input_env$X)) || !identical(colnames(input_env$X), cell_ids)) {
  fail("saved X cell order does not exactly match the Seurat cell order")
}
if (is.null(rownames(input_env$X)) || !identical(rownames(input_env$X), colnames(bulk))) {
  fail("saved X bulk-sample order does not exactly match bulk columns")
}
if (!identical(dim(input_env$network), c(length(cell_ids), length(cell_ids)))) {
  fail("saved Scissor network dimensions do not match the cell count")
}
if (is.null(rownames(input_env$network)) || is.null(colnames(input_env$network)) ||
    !identical(rownames(input_env$network), cell_ids) ||
    !identical(colnames(input_env$network), cell_ids)) {
  fail("saved Scissor network nodes do not exactly match X cell order")
}
if (!identical(colnames(input_env$Expression_bulk), colnames(bulk)) ||
    !identical(colnames(input_env$Expression_cell), cell_ids)) {
  fail("saved Scissor expression blocks do not match the declared sample/cell order")
}
if (!identical(rownames(input_env$Expression_bulk), rownames(input_env$Expression_cell))) {
  fail("saved Scissor expression blocks do not share the same common-gene universe")
}

raw_values <- infos$Coefs
coefficient_mapping <- "position matching against normalized expression columns"
if (!is.null(names(raw_values))) {
  if (!setequal(names(raw_values), cell_ids)) {
    fail("named Scissor coefficients do not match input cell barcodes")
  }
  raw_values <- raw_values[cell_ids]
  coefficient_mapping <- "explicit coefficient names reordered to barcode order"
}
coefs <- as.numeric(raw_values)
if (length(coefs) != length(cell_ids)) {
  fail("Scissor returned a coefficient vector with the wrong length")
}
if (any(!is.finite(coefs))) fail("Scissor returned non-finite coefficients")
if (length(intersect(infos$Scissor_pos, infos$Scissor_neg))) {
  fail("Scissor_pos and Scissor_neg overlap")
}
if (any(!infos$Scissor_pos %in% cell_ids) || any(!infos$Scissor_neg %in% cell_ids)) {
  fail("Scissor returned selected-cell IDs absent from the input barcode namespace")
}
expected_positive <- cell_ids[coefs > 0]
expected_negative <- cell_ids[coefs < 0]
if (!setequal(expected_positive, infos$Scissor_pos)) {
  fail("positive coefficient positions do not match Scissor_pos")
}
if (!setequal(expected_negative, infos$Scissor_neg)) {
  fail("negative coefficient positions do not match Scissor_neg")
}
selected_percent <- (length(infos$Scissor_pos) + length(infos$Scissor_neg)) /
  length(cell_ids)
cutoff_reached <- selected_percent < as.numeric(config$cutoff)

status <- rep("background", length(cell_ids))
status[match(infos$Scissor_pos, cell_ids)] <- "Scissor+"
status[match(infos$Scissor_neg, cell_ids)] <- "Scissor-"
labels <- data.frame(
  cell_id = cell_ids,
  scissors_state = if (has_scissors_state) {
    as.character(seu$scissors_state)
  } else {
    NA_character_
  },
  cell_type = as.character(
    seu@meta.data[[config$cell_type_column %||% "cell_type"]]
  ),
  scissor = status,
  coefficient = coefs,
  stringsAsFactors = FALSE
)
alignment <- list(
  passed = TRUE,
  cell_id_count = length(cell_ids),
  expression_columns_identical = identical(colnames(expression), cell_ids),
  graph_target_nodes_identical = identical(rownames(seu@graphs$RNA_snn), cell_ids),
  coefficient_count = length(coefs),
  selected_ids_in_namespace = all(
    c(infos$Scissor_pos, infos$Scissor_neg) %in% cell_ids
  ),
  coefficient_signs_match_selected_ids = identical(expected_positive, infos$Scissor_pos) &&
    identical(expected_negative, infos$Scissor_neg),
  saved_x_cell_order_identical = identical(colnames(input_env$X), cell_ids),
  saved_network_node_order_identical = identical(rownames(input_env$network), cell_ids),
  common_gene_count = nrow(input_env$Expression_bulk),
  mapping = coefficient_mapping
)
writeLines(
  jsonlite::toJSON(alignment, auto_unbox = TRUE, pretty = TRUE),
  file.path(out_dir, "barcode_alignment.json")
)
utils::write.csv(
  labels,
  file = file.path(out_dir, "scissor_cell_labels.csv"),
  row.names = FALSE
)
utils::write.csv(
  labels[, c("cell_id", "coefficient", "scissor")],
  file = file.path(out_dir, "scissor_coefficients.csv"),
  row.names = FALSE
)

reliability <- NULL
reliability_performed <- isTRUE(config$run_reliability_test)
reliability_passed <- NA
reliability_gate_ok <- !reliability_performed
permutation_count <- as.integer(config$reliability_permutations %||% 100L)
if (reliability_performed) {
  reliability <- Scissor::reliability.test(
    X = input_env$X,
    Y = input_env$Y,
    network = input_env$network,
    alpha = as.numeric(infos$para$alpha),
    family = family,
    cell_num = length(infos$Scissor_pos) + length(infos$Scissor_neg),
    n = permutation_count,
    nfold = as.integer(config$reliability_folds %||% 10L)
  )
  reliability_passed <- is.finite(reliability$p) &&
    reliability$p <= as.numeric(config$reliability_alpha %||% 0.05)
  reliability_gate_ok <- isTRUE(reliability_passed)
  saveRDS(reliability, file.path(out_dir, "reliability_test.rds"))
}
empirical_k <- if (is.null(reliability)) {
  NA_integer_
} else {
  as.integer(round(as.numeric(reliability$p) * permutation_count))
}
reliability_output <- list(
  performed = reliability_performed,
  status = if (!reliability_performed) "not_run" else if (isTRUE(reliability_passed)) "passed" else "failed",
  p_value = if (is.null(reliability)) NA_real_ else as.numeric(reliability$p),
  statistic = if (is.null(reliability)) NA_real_ else as.numeric(reliability$statistic),
  empirical_favorable_count_k = empirical_k,
  empirical_denominator_n = permutation_count,
  alpha = as.numeric(config$reliability_alpha %||% 0.05),
  permutations = permutation_count,
  empirical_p_resolution = 1 / permutation_count,
  source_seed_note = "audited helpers set internal seeds; requested global seed is not sufficient provenance",
  folds = as.integer(config$reliability_folds %||% 10L),
  family = family,
  passed = reliability_passed
)
writeLines(
  jsonlite::toJSON(reliability_output, auto_unbox = TRUE, pretty = TRUE, digits = NA),
  file.path(out_dir, "reliability_test.json")
)

evaluate_cell_status <- "not_requested"
evaluate_cell_raw <- NULL
if (isTRUE(config$run_evaluate_cell)) {
  if (!length(selected_ids <- c(infos$Scissor_pos, infos$Scissor_neg))) {
    fail("evaluate.cell was requested but Scissor selected no cells")
  }
  evaluate_cell_raw <- Scissor::evaluate.cell(
    Load_file = scissor_save,
    Scissor_result = infos,
    FDR_cutoff = as.numeric(config$evaluate_cell_fdr_cutoff %||% 0.05),
    bootstrap_n = as.integer(config$evaluate_cell_bootstrap_n %||% 20L)
  )
  expected_eval_columns <- c(
    "Mean correlation", "Correlation > 0", "Correlation < 0",
    "Significant Correlation", "Coefficient", "Beta 0%", "Beta 25%",
    "Beta 50%", "Beta 75%", "Beta 100%", "Probability of zero"
  )
  missing_eval_columns <- setdiff(expected_eval_columns, colnames(evaluate_cell_raw))
  if (length(missing_eval_columns)) {
    fail(
      "evaluate.cell output lacks columns: ",
      paste(missing_eval_columns, collapse = ", ")
    )
  }
  if (is.null(rownames(evaluate_cell_raw)) ||
      anyDuplicated(rownames(evaluate_cell_raw))) {
    fail("evaluate.cell output requires unique selected-cell row IDs")
  }
  saveRDS(evaluate_cell_raw, file.path(out_dir, "evaluate_cell_raw.rds"))
  raw_export <- data.frame(
    cell_id = rownames(evaluate_cell_raw),
    evaluate_cell_raw,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  write.csv(
    raw_export,
    file.path(out_dir, "evaluate_cell_raw.csv"),
    row.names = FALSE,
    quote = TRUE
  )
  numeric_export <- evaluate_cell_raw
  percent_columns <- c("Correlation > 0", "Correlation < 0", "Significant Correlation")
  for (column in percent_columns) {
    numeric_export[[column]] <- suppressWarnings(
      as.numeric(gsub("%", "", as.character(numeric_export[[column]]), fixed = TRUE)) / 100
    )
  }
  numeric_export <- data.frame(
    cell_id = rownames(numeric_export),
    numeric_export,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  write.csv(
    numeric_export,
    file.path(out_dir, "evaluate_cell_numeric.csv"),
    row.names = FALSE,
    quote = TRUE
  )
  evaluate_cell_status <- "completed"
}

if (donor_cv_blocked) {
  stage_status <- "blocked_donor_cv"
} else {
  stage_status <- if (cutoff_reached && reliability_gate_ok) "complete" else "failed_gate"
}
model_fit_status <- "complete"
cutoff_status <- if (cutoff_reached) "reached" else "not_reached"
runtime_validation_status <- "not_run_in_authoring_environment"
write_stage_metadata(
  file.path(out_dir, "stage_metadata.json"),
  list(
    status = stage_status,
    execution_status = stage_status,
    model_fit_status = model_fit_status,
    cutoff_status = cutoff_status,
    runtime_validation_status = runtime_validation_status,
    stage = "Scissor",
    analysis_id = config$analysis_id,
    manifest_sha256 = config$manifest_sha256,
    script_sha256 = config$script_sha256,
    config_path = attr(config, "config_path"),
    elapsed_seconds = clock_seconds() - started,
    family = family,
    outcome = outcome,
    sample_alignment = "explicit sample IDs, bulk-column order",
    donor_cv_policy = cv_policy,
    donor_cv_blocked = donor_cv_blocked,
    donor_independence_verified = donor_independence_verified,
    official_cv_donor_independent = donor_independence_verified,
    custom_grouped_cv_required = !donor_independence_verified,
    exploratory_sample_cv = exploratory_sample_cv,
    exploratory_override_requested = exploratory_override,
    evidence_status = if (exploratory_sample_cv) {
      "exploratory_sample_cv_not_confirmatory"
    } else {
      "confirmatory_donor_independent_cv"
    },
    confirmatory_evidence_allowed = donor_independence_verified,
    donor_count = length(unique(donor_map$donor_id)),
    repeated_donor_count = length(repeated_donors),
    official_lambda_cv_unit = "bulk_sample",
    official_reliability_cv_unit = "bulk_sample",
    network_alignment = "barcode_strict",
    source_graph_name = config$graph_name,
    scissor_graph_name = "RNA_snn",
    expression_layer = config$expression_layer,
    bulk_expression_scale = bulk_expression_scale,
    bulk_normalization_method = as.character(config$bulk_normalization_method),
    bulk_platform = as.character(config$bulk_platform),
    tissue_compartment = as.character(config$tissue_compartment),
    allow_raw_bulk_counts = isTRUE(config$allow_raw_bulk_counts),
    joint_quantile_normalization_note = paste(
      "Official Scissor joint quantile normalization does not repair raw",
      "count scale or platform/tissue mismatch."
    ),
    conditional_on_scissors = isTRUE(config$conditional_on_scissors),
    positive_label = outcome$positive_value,
    alpha_requested = if (is.null(alpha_value)) "official_default_sequence" else alpha_value,
    result_fields = I(required_result_fields),
    wrapper_derived_fields = I(c(
      "background", "selected_percent", "cutoff_reached", "scissor label"
    )),
    alpha = as.numeric(infos$para$alpha),
    lambda = as.numeric(infos$para$lambda),
    alpha_trace = alpha_trace,
    alpha_trace_status = alpha_trace_status,
    alpha_trace_complete = alpha_trace_complete,
    alpha_trace_rows = nrow(alpha_trace),
    alpha_trace_source = "parsed official console output; per-alpha lambda is not printed upstream",
    cutoff = as.numeric(config$cutoff),
    selected_percent = selected_percent,
    cutoff_reached = cutoff_reached,
    reliability_passed = reliability_passed,
    reliability_requested = reliability_performed,
    reliability_status = reliability_output$status,
    reliability_empirical_k = empirical_k,
    reliability_empirical_n = permutation_count,
    evaluate_cell_requested = isTRUE(config$run_evaluate_cell),
    evaluate_cell_status = evaluate_cell_status,
    evaluate_cell_fdr_scope = "global FDR across selected-cell x bulk-sample correlation tests",
    evaluate_cell_bootstrap_scope = "fixed selected alpha/lambda; parameter-selection uncertainty not included",
    scissor_positive = length(infos$Scissor_pos),
    scissor_negative = length(infos$Scissor_neg),
    requested_seed = as.integer(config$seed %||% NA_integer_),
    implementation_seed_note = "Scissor uses set.seed(123) inside each alpha; reliability helpers use source-defined seeds",
    graph_rebuilt_for_seurat_v5 = graph_rebuilt,
    compatibility_adapter = compat$adapter,
    compatibility_preprocessing = compat$preprocessing,
    reliability_result = reliability_output,
    package_versions = package_versions(c("R", "Seurat", "Scissor")),
    warnings = character()
  )
)

if (!identical(stage_status, "complete")) {
  quit(save = "no", status = 2)
}
