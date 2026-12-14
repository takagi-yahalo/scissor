#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args_all[grepl("^--file=", args_all)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[[1]])) else getwd()
source(file.path(script_dir, "r_utils.R"))

config <- read_config()
required <- c(
  "values_path", "phenotype_path", "output_dir", "delimiter",
  "sample_id_column", "outcome", "transform", "pseudocount",
  "value_semantics", "analysis_unit"
)
missing <- required[vapply(required, function(x) is.null(config[[x]]), logical(1))]
if (length(missing)) fail("validation config is missing: ", paste(missing, collapse = ", "))

require_packages(c("survival"))
suppressPackageStartupMessages(library(survival))

out_dir <- normalizePath(config$output_dir, mustWork = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
existing <- list.files(out_dir, all.files = FALSE, no.. = TRUE)
if (length(existing)) fail("validation output directory is not empty: ", out_dir)

started <- clock_seconds()
fractions <- read.delim(
  normalizePath(config$values_path, mustWork = TRUE),
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN")
)
if (!"sample_id" %in% colnames(fractions)) {
  fail("fraction table must begin with sample_id")
}
sample_ids <- trimws(as.character(fractions$sample_id))
if (anyDuplicated(sample_ids)) fail("duplicate fraction sample IDs")
input_sample_count <- nrow(fractions)

phenotype <- read_delimited(
  normalizePath(config$phenotype_path, mustWork = TRUE),
  config$delimiter
)
sample_column <- config$sample_id_column
if (!sample_column %in% colnames(phenotype)) {
  fail("phenotype table lacks sample ID column: ", sample_column)
}
phenotype_ids <- trimws(as.character(phenotype[[sample_column]]))
if (!identical(phenotype_ids, sample_ids)) {
  fail("validation fractions and phenotype sample IDs must match exactly and in order")
}

if (identical(config$analysis_unit, "donor")) {
  donor_column <- as.character(config$donor_id_column %||% "")
  if (!nzchar(donor_column)) fail("donor-level validation requires donor_id_column")
  if (!donor_column %in% colnames(phenotype)) {
    fail("donor column is absent from validation phenotype: ", donor_column)
  }
  sample_to_donor <- data.frame(
    sample_id = sample_ids,
    donor_id = as.character(phenotype[[donor_column]]),
    stringsAsFactors = FALSE
  )
  if (any(is.na(sample_to_donor$donor_id) | sample_to_donor$donor_id == "")) {
    fail("blank donor IDs in validation phenotype")
  }
  value_columns <- setdiff(colnames(fractions), "sample_id")
  values_long <- merge(
    sample_to_donor,
    fractions,
    by = "sample_id",
    all.x = TRUE,
    sort = FALSE
  )
  fractions <- aggregate(
    values_long[, value_columns, drop = FALSE],
    by = list(donor_id = values_long$donor_id),
    FUN = mean
  )
  colnames(fractions)[colnames(fractions) == "donor_id"] <- "sample_id"

  keep_columns <- unique(c(
    donor_column,
    if (identical(tolower(as.character(config$outcome$family)), "cox")) {
      c(as.character(config$outcome$time), as.character(config$outcome$status))
    } else {
      as.character(config$outcome$variable)
    },
    as_character_vector(config$covariates)
  ))
  phenotype_with_donor <- phenotype
  phenotype_with_donor$donor_id <- as.character(phenotype[[donor_column]])
  phenotype_by_donor <- unique(phenotype_with_donor[, keep_columns, drop = FALSE])
  if (anyDuplicated(phenotype_by_donor[[donor_column]])) {
    fail("outcome or covariates vary within validation donor")
  }
  phenotype <- phenotype_by_donor[
    match(fractions$sample_id, phenotype_by_donor[[donor_column]]),
    ,
    drop = FALSE
  ]
  sample_column <- donor_column
  sample_ids <- trimws(as.character(fractions$sample_id))
  phenotype_ids <- trimws(as.character(phenotype[[sample_column]]))
  if (!identical(phenotype_ids, sample_ids)) fail("donor-level alignment failed")
} else if (!identical(config$analysis_unit, "sample")) {
  fail("validation analysis_unit must be donor or sample")
}

state_names <- setdiff(colnames(fractions), "sample_id")
if (!length(state_names)) fail("no cell-state columns in fraction table")
if (anyDuplicated(state_names)) fail("duplicate cell-state columns in fraction table")
fraction_matrix <- as.matrix(fractions[, state_names, drop = FALSE])
storage.mode(fraction_matrix) <- "numeric"
if (any(!is.finite(fraction_matrix)) || any(fraction_matrix < -1e-8)) {
  fail("fraction table contains non-finite or negative values")
}
fraction_matrix[fraction_matrix < 0] <- 0

pseudocount <- as.numeric(config$pseudocount %||% 1e-8)
if (!is.finite(pseudocount) || pseudocount <= 0) fail("pseudocount must be positive")
transform_name <- tolower(as.character(config$transform %||% "none"))
value_semantics <- as.character(config$value_semantics)
is_absolute <- identical(value_semantics, "absolute_score")
if (is_absolute && transform_name %in% c("clr", "logit")) {
  fail("absolute scores cannot use a fraction transform")
}
if (identical(transform_name, "clr")) {
  log_values <- log(fraction_matrix + pseudocount)
  fraction_matrix <- log_values - rowMeans(log_values)
} else if (identical(transform_name, "logit")) {
  clipped <- pmin(pmax(fraction_matrix, pseudocount), 1 - pseudocount)
  fraction_matrix <- log(clipped / (1 - clipped))
} else if (identical(transform_name, "log")) {
  fraction_matrix <- log(fraction_matrix + pseudocount)
} else if (!identical(transform_name, "none")) {
  fail("unsupported validation transform: ", transform_name)
}

outcome <- config$outcome
family <- tolower(as.character(outcome$family))
covariate_names <- as_character_vector(config$covariates)
if (length(covariate_names) && any(!covariate_names %in% colnames(phenotype))) {
  fail("one or more covariates are absent from the validation phenotype table")
}

make_safe_data <- function(state) {
  frame <- data.frame(fraction_value = as.numeric(fraction_matrix[, state]))
  for (index in seq_along(covariate_names)) {
    original <- covariate_names[[index]]
    safe <- paste0("covariate_", index)
    frame[[safe]] <- phenotype[[original]]
  }
  frame
}

fit_one <- function(state) {
  frame <- make_safe_data(state)
  covariate_terms <- if (length(covariate_names)) {
    paste0("covariate_", seq_along(covariate_names), collapse = " + ")
  } else {
    NULL
  }

  if (family == "cox") {
    time_column <- as.character(outcome$time)
    status_column <- as.character(outcome$status)
    if (!all(c(time_column, status_column) %in% colnames(phenotype))) {
      fail("survival time/status columns are absent from the validation phenotype")
    }
    frame$time_value <- as.numeric(phenotype[[time_column]])
    frame$status_value <- as.numeric(phenotype[[status_column]])
    if (any(!is.finite(frame$time_value)) || any(frame$time_value < 0)) {
      fail("survival time must be nonnegative and finite")
    }
    if (any(!frame$status_value %in% c(0, 1))) fail("survival status must be 0/1")
    rhs <- if (is.null(covariate_terms)) {
      "fraction_value"
    } else {
      paste("fraction_value", covariate_terms, sep = " + ")
    }
    formula <- as.formula(paste("Surv(time_value, status_value) ~", rhs))
    fit <- survival::coxph(formula, data = frame)
    effect <- exp(unname(coef(fit)["fraction_value"]))
    ci <- tryCatch(exp(stats::confint(fit, parm = "fraction_value")),
                   error = function(e) c(NA_real_, NA_real_))
    p_value <- summary(fit)$coefficients["fraction_value", "Pr(>|z|)"]
    measure <- "hazard_ratio"
    events <- sum(frame$status_value)
  } else if (family == "binomial") {
    variable <- as.character(outcome$variable)
    if (!variable %in% colnames(phenotype)) {
      fail("binomial outcome column is absent from validation phenotype")
    }
    positive <- outcome$positive_value
    if (is.null(positive)) fail("outcome.positive_value is required for binomial")
    raw_value <- phenotype[[variable]]
    raw_text <- as.character(raw_value)
    positive_text <- as.character(positive)
    raw_numeric <- suppressWarnings(as.numeric(raw_text))
    positive_numeric <- suppressWarnings(as.numeric(positive_text))
    if (!is.na(positive_numeric) && !any(is.na(raw_numeric))) {
      frame$outcome_value <- as.integer(raw_numeric == positive_numeric)
    } else {
      frame$outcome_value <- as.integer(raw_text == positive_text)
    }
    if (length(unique(frame$outcome_value)) != 2L) {
      fail("positive_value does not identify both validation outcome classes")
    }
    rhs <- if (is.null(covariate_terms)) {
      "fraction_value"
    } else {
      paste("fraction_value", covariate_terms, sep = " + ")
    }
    fit <- stats::glm(
      as.formula(paste("outcome_value ~", rhs)),
      data = frame,
      family = stats::binomial()
    )
    effect <- exp(unname(coef(fit)["fraction_value"]))
    ci <- tryCatch(exp(stats::confint.default(fit, parm = "fraction_value")),
                   error = function(e) c(NA_real_, NA_real_))
    p_value <- summary(fit)$coefficients["fraction_value", "Pr(>|z|)"]
    measure <- "odds_ratio"
    events <- sum(frame$outcome_value)
  } else if (family == "gaussian") {
    variable <- as.character(outcome$variable)
    if (!variable %in% colnames(phenotype)) {
      fail("gaussian outcome column is absent from validation phenotype")
    }
    frame$outcome_value <- as.numeric(phenotype[[variable]])
    if (any(!is.finite(frame$outcome_value))) fail("gaussian outcome must be numeric")
    rhs <- if (is.null(covariate_terms)) {
      "fraction_value"
    } else {
      paste("fraction_value", covariate_terms, sep = " + ")
    }
    fit <- stats::lm(
      as.formula(paste("outcome_value ~", rhs)),
      data = frame
    )
    effect <- unname(coef(fit)["fraction_value"])
    ci <- tryCatch(stats::confint(fit, parm = "fraction_value"),
                   error = function(e) c(NA_real_, NA_real_))
    p_value <- summary(fit)$coefficients["fraction_value", "Pr(>|t|)"]
    measure <- "beta"
    events <- NA_integer_
  } else {
    fail("unsupported outcome family: ", family)
  }

  data.frame(
    state = state,
    effect_measure = measure,
    effect = as.numeric(effect),
    ci_low = as.numeric(ci[[1]]),
    ci_high = as.numeric(ci[[2]]),
    p_value = as.numeric(p_value),
    n = nrow(frame),
    events = as.integer(events),
    transform = transform_name,
    family = family,
    covariates = paste(covariate_names, collapse = ","),
    stringsAsFactors = FALSE
  )
}

results <- lapply(state_names, function(state) {
  tryCatch(
    fit_one(state),
    error = function(e) data.frame(
      state = state,
      effect_measure = NA_character_,
      effect = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      p_value = NA_real_,
      n = nrow(fractions),
      events = NA_integer_,
      transform = transform_name,
      family = family,
      covariates = paste(covariate_names, collapse = ","),
      stringsAsFactors = FALSE
    )
  )
})
results <- do.call(rbind, results)
results$fdr <- stats::p.adjust(results$p_value, method = "BH")

if (all(is.na(results$p_value))) fail("all validation models failed")
success_fraction <- mean(!is.na(results$p_value))
min_success_fraction <- as.numeric(config$min_model_success_fraction %||% 0.8)
if (!is.finite(min_success_fraction) || min_success_fraction < 0 ||
    min_success_fraction > 1) {
  fail("validation.min_model_success_fraction must be in [0, 1]")
}
validation_passed <- success_fraction >= min_success_fraction
write_tsv_noquote(results, file.path(out_dir, "validation_association.tsv"))

write_stage_metadata(
  file.path(out_dir, "validation_stage_metadata.json"),
  list(
    status = if (validation_passed) "complete" else "failed_gate",
    stage = "independent_validation",
    analysis_id = config$analysis_id,
    manifest_sha256 = config$manifest_sha256,
    script_sha256 = config$script_sha256,
    config_path = attr(config, "config_path"),
    elapsed_seconds = clock_seconds() - started,
    family = family,
    value_semantics = value_semantics,
    analysis_unit = config$analysis_unit,
    transform = transform_name,
    pseudocount = pseudocount,
    covariates = I(covariate_names),
    states_tested = length(state_names),
    models_succeeded = sum(!is.na(results$p_value)),
    model_success_fraction = success_fraction,
    min_model_success_fraction = min_success_fraction,
    fdr_method = "Benjamini-Hochberg",
    fdr_alpha = as.numeric(config$fdr_alpha %||% 0.05),
    input_samples = input_sample_count,
    analysis_units = nrow(fractions),
    package_versions = package_versions(c("R", "survival")),
    interpretation = "association, not causal effect"
  )
)

if (!validation_passed) quit(save = "no", status = 2)
