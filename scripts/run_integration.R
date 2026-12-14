#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args_all[grepl("^--file=", args_all)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[[1]])) else getwd()
source(file.path(script_dir, "r_utils.R"))

config <- read_config()
required <- c(
  "single_cell_rds", "scissors_fine_states", "scissor_cell_labels",
  "output_dir", "donor_id_column", "allow_scissor_subset",
  "min_cells_per_donor_state", "donor_test"
)
missing <- required[vapply(required, function(x) is.null(config[[x]]), logical(1))]
if (length(missing)) fail("integration config is missing: ", paste(missing, collapse = ", "))
require_packages(c("Seurat", "survival"))
suppressPackageStartupMessages({
  library(Seurat)
  library(survival)
})

out_dir <- normalizePath(config$output_dir, mustWork = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (length(list.files(out_dir, all.files = FALSE, no.. = TRUE))) {
  fail("integration output directory is not empty: ", out_dir)
}
started <- clock_seconds()

seu <- readRDS(normalizePath(config$single_cell_rds, mustWork = TRUE))
if (!inherits(seu, "Seurat")) fail("single_cell_rds must contain a Seurat object")
object_cells <- colnames(seu)
if (anyDuplicated(object_cells)) fail("duplicate cell barcodes in the Seurat object")
if (!config$donor_id_column %in% colnames(seu@meta.data)) {
  fail("donor column not found in single-cell metadata: ", config$donor_id_column)
}
cell_meta <- data.frame(
  cell_id = object_cells,
  donor_id = as.character(seu@meta.data[[config$donor_id_column]]),
  stringsAsFactors = FALSE
)
if (any(is.na(cell_meta$donor_id) | cell_meta$donor_id == "")) {
  fail("blank donor IDs in single-cell metadata")
}
if (!is.null(config$condition_column) &&
    length(config$condition_column) &&
    nzchar(as.character(config$condition_column))) {
  condition_column <- as.character(config$condition_column)
  if (!condition_column %in% colnames(seu@meta.data)) {
    fail("condition column not found in single-cell metadata: ", condition_column)
  }
  cell_meta$condition <- seu@meta.data[[condition_column]]
}
donor_test_config <- config$donor_test %||% list()
donor_outcome_column <- as.character(
  donor_test_config$outcome_variable %||%
    config$condition_column %||%
    "condition"
)
if (isTRUE(donor_test_config$enabled) && nzchar(donor_outcome_column)) {
  if (!donor_outcome_column %in% colnames(seu@meta.data)) {
    fail(
      "donor-test outcome variable not found in single-cell metadata: ",
      donor_outcome_column
    )
  }
  cell_meta$donor_outcome <- seu@meta.data[[donor_outcome_column]]
}

fine <- read.csv(
  normalizePath(config$scissors_fine_states, mustWork = TRUE),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
labels <- read.csv(
  normalizePath(config$scissor_cell_labels, mustWork = TRUE),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
for (spec in list(
  list(data = fine, name = "SCISSORS fine states", columns = c("cell_id", "scissors_state")),
  list(data = labels, name = "Scissor labels", columns = c("cell_id", "scissor"))
)) {
  if (!all(spec$columns %in% colnames(spec$data))) {
    fail(spec$name, " lacks columns: ", paste(setdiff(spec$columns, colnames(spec$data)), collapse = ", "))
  }
  if (anyDuplicated(spec$data$cell_id)) fail(spec$name, " contains duplicate cell IDs")
}

fine_ids <- as.character(fine$cell_id)
label_ids <- as.character(labels$cell_id)
missing_fine <- setdiff(object_cells, fine_ids)
missing_labels <- setdiff(object_cells, label_ids)
extra_fine <- setdiff(fine_ids, object_cells)
extra_labels <- setdiff(label_ids, object_cells)
exact_fine <- !length(missing_fine) && !length(extra_fine) && length(fine_ids) == length(object_cells)
exact_labels <- !length(missing_labels) && !length(extra_labels) && length(label_ids) == length(object_cells)
passed <- exact_fine && (exact_labels || isTRUE(config$allow_scissor_subset))
barcode_audit <- list(
  passed = passed,
  exact_scissors_coverage = exact_fine,
  exact_scissor_coverage = exact_labels,
  allow_scissor_subset = isTRUE(config$allow_scissor_subset),
  object_cells = length(object_cells),
  scissors_cells = length(fine_ids),
  scissor_cells = length(label_ids),
  missing_scissors_cells = length(missing_fine),
  missing_scissor_cells = length(missing_labels),
  extra_scissors_cells = length(extra_fine),
  extra_scissor_cells = length(extra_labels),
  note = "Cell barcodes are the only join key; row order is not used."
)
writeLines(
  jsonlite::toJSON(barcode_audit, auto_unbox = TRUE, pretty = TRUE, digits = NA),
  file.path(out_dir, "barcode_audit.json")
)
if (!passed) {
  fail("SCISSORS/Scissor barcode reconciliation failed; inspect barcode_audit.json")
}

merged <- merge(
  cell_meta,
  fine[, c("cell_id", "scissors_state")],
  by = "cell_id",
  all = FALSE,
  sort = FALSE
)
merged <- merge(
  merged,
  labels[, intersect(c("cell_id", "scissor", "coefficient"), colnames(labels)), drop = FALSE],
  by = "cell_id",
  all = FALSE,
  sort = FALSE
)
if (!nrow(merged)) fail("barcode reconciliation produced no integrated cells")
if (any(!merged$scissor %in% c("Scissor+", "Scissor-", "background"))) {
  fail("unexpected Scissor label")
}

state_levels <- unique(as.character(fine$scissors_state))
label_levels <- c("Scissor+", "Scissor-", "background")
state_counts <- expand.grid(
  scissors_state = state_levels,
  scissor = label_levels,
  stringsAsFactors = FALSE
)
counts <- as.data.frame(
  table(merged$scissors_state, factor(merged$scissor, levels = label_levels)),
  stringsAsFactors = FALSE
)
colnames(counts) <- c("scissors_state", "scissor", "n_cells")
state_counts <- merge(state_counts, counts, by = c("scissors_state", "scissor"), all.x = TRUE)
state_counts$n_cells[is.na(state_counts$n_cells)] <- 0L
state_totals <- aggregate(n_cells ~ scissors_state, data = state_counts, sum)
colnames(state_totals)[2] <- "state_total"
state_counts <- merge(state_counts, state_totals, by = "scissors_state", sort = FALSE)
state_counts$fraction_within_state <- state_counts$n_cells / state_counts$state_total
write_tsv_noquote(state_counts, file.path(out_dir, "state_scissor_counts.tsv"))

donor_state <- aggregate(
  cbind(is_positive = merged$scissor == "Scissor+",
        is_negative = merged$scissor == "Scissor-",
        is_background = merged$scissor == "background") ~ donor_id + scissors_state,
  data = merged,
  FUN = sum
)
donor_totals <- aggregate(cell_id ~ donor_id + scissors_state, data = merged, FUN = length)
colnames(donor_totals)[3] <- "n_cells_state"
donor_state <- merge(donor_state, donor_totals, by = c("donor_id", "scissors_state"))
donor_state$positive_fraction <- donor_state$is_positive / donor_state$n_cells_state
donor_state$negative_fraction <- donor_state$is_negative / donor_state$n_cells_state
full_donor_state <- expand.grid(
  donor_id = unique(as.character(cell_meta$donor_id)),
  scissors_state = unique(as.character(fine$scissors_state)),
  stringsAsFactors = FALSE
)
full_donor_state <- merge(
  full_donor_state,
  donor_state,
  by = c("donor_id", "scissors_state"),
  all.x = TRUE,
  sort = FALSE
)
full_donor_state$n_cells_state[is.na(full_donor_state$n_cells_state)] <- 0L
full_donor_state$is_positive[is.na(full_donor_state$is_positive)] <- 0L
full_donor_state$is_negative[is.na(full_donor_state$is_negative)] <- 0L
full_donor_state$is_background[is.na(full_donor_state$is_background)] <- 0L
full_donor_state$positive_fraction[full_donor_state$n_cells_state == 0L] <- NA_real_
full_donor_state$negative_fraction[full_donor_state$n_cells_state == 0L] <- NA_real_
donor_state <- full_donor_state
write_tsv_noquote(donor_state, file.path(out_dir, "donor_state_summary.tsv"))

donor_test <- config$donor_test
donor_stats <- data.frame(
  scissors_state = character(),
  selection_class = character(),
  method = character(),
  effect = numeric(),
  ci_low = numeric(),
  ci_high = numeric(),
  p_value = numeric(),
  n_donors = integer(),
  n_events = integer(),
  status = character(),
  stringsAsFactors = FALSE
)
bootstrap_seed <- as.integer(config$bootstrap_seed %||% 20261111L)
set.seed(bootstrap_seed)
bootstrap_ci <- function(values, statistic, n_boot = 2000L) {
  if (length(values) < 3L || any(!is.finite(values))) return(c(NA_real_, NA_real_))
  draws <- replicate(
    as.integer(n_boot),
    statistic(values[sample.int(length(values), length(values), replace = TRUE)])
  )
  as.numeric(stats::quantile(draws, probs = c(0.025, 0.975), na.rm = TRUE))
}
donor_condition <- NULL
if ("donor_outcome" %in% colnames(cell_meta)) {
  donor_condition <- unique(cell_meta[, c("donor_id", "donor_outcome")])
  if (anyDuplicated(donor_condition$donor_id)) {
    fail("single-cell condition is not constant within donor")
  }
  if (any(is.na(donor_condition$donor_outcome) | donor_condition$donor_outcome == "")) {
    fail("blank or missing single-cell donor condition")
  }
}

if (isTRUE(donor_test$enabled) && !is.null(donor_condition)) {
  tested <- donor_state[donor_state$n_cells_state >= as.integer(config$min_cells_per_donor_state), ]
  tested <- merge(tested, donor_condition, by = "donor_id", all.x = TRUE)
  family <- tolower(as.character(donor_test$outcome_family))
  if (family == "binomial" && is.null(donor_test$positive_value)) {
    fail("binomial donor test requires positive_value")
  }
  if (family == "binomial") {
    condition_values <- unique(as.character(donor_condition$donor_outcome))
    if (length(condition_values) != 2L) {
      fail("binomial donor condition must contain exactly two classes")
    }
    if (!as.character(donor_test$positive_value) %in% condition_values) {
      fail("positive_value is absent from donor condition")
    }
  }
  if (family == "cox" &&
      (is.null(donor_test$time) || is.null(donor_test$status))) {
    fail("Cox donor test requires time and status columns")
  }
  min_donors <- as.integer(donor_test$min_donors_per_group %||% 3L)
  for (state in unique(tested$scissors_state)) {
    for (selection_class in c("positive_fraction", "negative_fraction")) {
      frame <- tested[tested$scissors_state == state, ]
      response <- frame[[selection_class]]
      result <- NULL
      if (family == "binomial") {
        keep <- !is.na(frame$donor_outcome)
        frame <- frame[keep, ]
        response <- response[keep]
        groups <- split(response, as.character(frame$donor_outcome))
        if (length(groups) == 2L && all(vapply(groups, length, integer(1)) >= min_donors)) {
          test <- suppressWarnings(stats::wilcox.test(groups[[1]], groups[[2]], exact = FALSE))
          positive <- as.character(donor_test$positive_value)
          group_names <- names(groups)
          effect <- median(groups[[positive]], na.rm = TRUE) -
            median(groups[[setdiff(group_names, positive)[1]]], na.rm = TRUE)
          negative_group <- setdiff(group_names, positive)[1]
          boot_diff <- replicate(
            2000L,
            stats::median(sample(groups[[positive]], replace = TRUE), na.rm = TRUE) -
              stats::median(sample(groups[[negative_group]], replace = TRUE), na.rm = TRUE)
          )
          ci <- unname(stats::quantile(boot_diff, c(0.025, 0.975), na.rm = TRUE))
          result <- c(
            effect = effect, ci_low = ci[[1]], ci_high = ci[[2]],
            p = test$p.value, n = nrow(frame)
          )
        }
      } else if (family == "gaussian") {
        outcome_numeric <- suppressWarnings(as.numeric(as.character(frame$donor_outcome)))
        keep <- is.finite(response) & is.finite(outcome_numeric)
        if (sum(keep) >= min_donors) {
          test <- suppressWarnings(stats::cor.test(
            outcome_numeric[keep],
            response[keep],
            method = "spearman",
            exact = FALSE
          ))
          ci <- bootstrap_ci(
            seq_along(response[keep]),
            function(index) suppressWarnings(stats::cor(
              outcome_numeric[keep][index],
              response[keep][index],
              method = "spearman"
            ))
          )
          result <- c(
            effect = unname(test$estimate), ci_low = ci[[1]], ci_high = ci[[2]],
            p = test$p.value, n = sum(keep)
          )
        }
      } else if (family == "cox") {
        time_column <- as.character(donor_test$time)
        status_column <- as.character(donor_test$status)
        if (!all(c(time_column, status_column) %in% colnames(seu@meta.data))) {
          fail("Cox time/status columns are absent from single-cell metadata")
        }
        if (all(c(time_column, status_column) %in% colnames(seu@meta.data))) {
          donor_survival <- unique(seu@meta.data[, c(
            config$donor_id_column, time_column, status_column
          )])
          colnames(donor_survival) <- c("donor_id", "time_value", "status_value")
          if (anyDuplicated(donor_survival$donor_id)) {
            fail("donor time/status values are not constant within donor")
          }
          frame$response_value <- as.numeric(frame[[selection_class]])
          frame <- merge(frame, donor_survival, by = "donor_id", all.x = TRUE)
          frame <- frame[order(frame$donor_id), , drop = FALSE]
          frame$time_value <- suppressWarnings(as.numeric(frame$time_value))
          frame$status_value <- suppressWarnings(as.numeric(frame$status_value))
          if (any(!is.finite(frame$time_value)) ||
              any(!is.finite(frame$status_value)) ||
              any(frame$time_value < 0) ||
              any(!frame$status_value %in% c(0, 1))) {
            fail(
              "Cox donor time/status must be finite, nonnegative, ",
              "and status must be encoded 0/1"
            )
          }
          events <- sum(frame$status_value == 1)
          if (events >= 2L) {
            fit <- survival::coxph(
              survival::Surv(time_value, status_value) ~ response_value,
              data = frame
            )
            ci <- tryCatch(
              exp(stats::confint(fit, parm = "response_value")),
              error = function(e) c(NA_real_, NA_real_)
            )
            result <- c(
              effect = exp(unname(coef(fit)[["response_value"]])),
              ci_low = ci[[1]],
              ci_high = ci[[2]],
              p = summary(fit)$coefficients["response_value", "Pr(>|z|)"],
              n = as.integer(fit$n),
              events = events
            )
          }
        }
      }
      if (!is.null(result)) {
        donor_stats <- rbind(
          donor_stats,
          data.frame(
            scissors_state = state,
            selection_class = selection_class,
            method = if (family == "binomial") {
              "wilcoxon_rank_sum"
            } else if (family == "gaussian") {
              "spearman_donor"
            } else {
              "cox_donor"
            },
            effect = as.numeric(result[["effect"]]),
            ci_low = as.numeric(result[["ci_low"]]),
            ci_high = as.numeric(result[["ci_high"]]),
            p_value = as.numeric(result[["p"]]),
            n_donors = as.integer(result[["n"]]),
            n_events = if ("events" %in% names(result)) {
              as.integer(result[["events"]])
            } else {
              NA_integer_
            },
            status = "tested",
            stringsAsFactors = FALSE
          )
        )
      }
    }
  }
  if (nrow(donor_stats)) {
    donor_stats$fdr <- stats::p.adjust(donor_stats$p_value, method = "BH")
  } else {
    donor_stats <- data.frame(
      scissors_state = NA_character_,
      selection_class = NA_character_,
      method = family,
      effect = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      p_value = NA_real_,
      n_donors = NA_integer_,
      n_events = NA_integer_,
      status = "no state/selection class met minimum donor-cell count",
      fdr = NA_real_,
      stringsAsFactors = FALSE
    )
  }
} else if (isTRUE(donor_test$enabled)) {
  donor_stats <- rbind(
    donor_stats,
    data.frame(
      scissors_state = NA_character_,
      selection_class = NA_character_,
      method = "not_tested",
      effect = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      p_value = NA_real_,
      n_donors = NA_integer_,
      n_events = NA_integer_,
      status = "condition metadata unavailable",
      fdr = NA_real_,
      stringsAsFactors = FALSE
    )
  )
} else {
  donor_stats$fdr <- numeric()
}
write_tsv_noquote(donor_stats, file.path(out_dir, "donor_stats.tsv"))

write_stage_metadata(
  file.path(out_dir, "stage_metadata.json"),
  list(
    status = "complete",
    stage = "integration",
    analysis_id = config$analysis_id,
    manifest_sha256 = config$manifest_sha256,
    script_sha256 = config$script_sha256,
    config_path = attr(config, "config_path"),
    elapsed_seconds = clock_seconds() - started,
    integrated_cells = nrow(merged),
    donor_count = length(unique(merged$donor_id)),
    state_count = length(unique(merged$scissors_state)),
    complete_scissors_coverage = exact_fine,
    complete_scissor_coverage = exact_labels,
    donor_test_requested = isTRUE(donor_test$enabled),
    donor_outcome_variable = donor_outcome_column,
    donor_state_grid_complete = TRUE,
    donor_state_zero_cell_rows_retained = TRUE,
    donor_test_completed = any(donor_stats$status == "tested"),
    bootstrap_seed = bootstrap_seed,
    cell_level_tests = "not used for inferential claims",
    covariate_adjustment = "none in the built-in donor screening tests",
    package_versions = package_versions(c("R", "Seurat", "survival"))
  )
)
