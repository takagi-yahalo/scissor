#!/usr/bin/env Rscript
# Custom supplemental donor-grouped lambda-tuning audit.
# This is intentionally not called "official" Scissor CV.
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args_all[grepl("^--file=", args_all)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[[1]])) else getwd()
source(file.path(script_dir, "r_utils.R"))
config <- read_config()

required <- c(
  "scissor_inputs", "donor_map_path", "output_dir", "analysis_id",
  "manifest_sha256", "script_sha256", "grouped_cv_folds"
)
missing <- required[vapply(required, function(x) is.null(config[[x]]), logical(1))]
if (length(missing)) fail("grouped-CV config is missing: ", paste(missing, collapse = ", "))
require_packages(c("Scissor", "Matrix"))
suppressPackageStartupMessages({
  library(Scissor)
  library(Matrix)
})

out_dir <- normalizePath(config$output_dir, mustWork = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (length(list.files(out_dir, all.files = FALSE, no.. = TRUE))) {
  fail("grouped-CV output directory is not empty: ", out_dir)
}
started <- clock_seconds()
env <- new.env(parent = emptyenv())
loaded <- load(normalizePath(config$scissor_inputs, mustWork = TRUE), envir = env)
if (!all(c("X", "Y", "network") %in% loaded)) {
  fail("Scissor input archive is missing X, Y, or network")
}
donor_map <- read_delim(normalizePath(config$donor_map_path, mustWork = TRUE), "auto")
if (!all(c("sample_id", "donor_id") %in% colnames(donor_map))) {
  fail("donor map requires sample_id and donor_id columns")
}
if (anyDuplicated(donor_map$sample_id)) fail("donor map has duplicate sample IDs")
if (is.null(rownames(env$X)) || !identical(rownames(env$X), as.character(donor_map$sample_id))) {
  stop("donor map sample order does not match X row order")
}
donors <- unique(as.character(donor_map$donor_id))
folds <- min(as.integer(config$grouped_cv_folds), length(donors))
if (folds < 2L) fail("grouped CV requires at least two donor groups")
set.seed(as.integer(config$random_seed %||% 312L))
donor_fold <- sample(rep(seq_len(folds), length.out = length(donors)))
names(donor_fold) <- donors
foldid <- unname(donor_fold[as.character(donor_map$donor_id)])
if (any(is.na(foldid))) fail("could not assign every sample to a donor fold")
fold_map <- data.frame(
  sample_id = as.character(donor_map$sample_id),
  donor_id = as.character(donor_map$donor_id),
  fold = as.integer(foldid),
  stringsAsFactors = FALSE
)
write_tsv_noquote(fold_map, file.path(out_dir, "grouped_cv_fold_map.tsv"))

apml1 <- getFromNamespace("APML1", "Scissor")
alpha_values <- as_numeric_vector(config$alpha)
if (!length(alpha_values)) {
  alpha_values <- c(0.005, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)
}
family <- as.character(config$family)
if (!family %in% c("gaussian", "binomial", "cox")) fail("unsupported family")
cutoff <- as.numeric(config$cutoff)
selected <- NULL
traces <- list()
for (i in seq_along(alpha_values)) {
  alpha <- alpha_values[[i]]
  fit0 <- apml1(
    env$X, env$Y,
    family = family,
    penalty = "Net",
    alpha = alpha,
    Omega = env$network,
    nlambda = 100,
    foldid = foldid
  )
  fit1 <- apml1(
    env$X, env$Y,
    family = family,
    penalty = "Net",
    alpha = alpha,
    Omega = env$network,
    lambda = fit0$lambda.min
  )
  coefs <- if (family == "binomial") {
    as.numeric(fit1$Beta[2:(ncol(env$X) + 1)])
  } else {
    as.numeric(fit1$Beta)
  }
  pos <- colnames(env$X)[coefs > 0]
  neg <- colnames(env$X)[coefs < 0]
  fraction <- (length(pos) + length(neg)) / ncol(env$X)
  traces[[length(traces) + 1L]] <- data.frame(
    alpha = alpha,
    lambda = as.numeric(fit0$lambda.min),
    positive = length(pos),
    negative = length(neg),
    selected_fraction = fraction,
    method = "custom_donor_grouped_CV",
    stringsAsFactors = FALSE
  )
  selected <- list(
    alpha = alpha, lambda = as.numeric(fit0$lambda.min),
    coefs = coefs, pos = pos, neg = neg, fraction = fraction
  )
  if (fraction < cutoff) break
}
traces <- do.call(rbind, traces)
write_tsv_noquote(traces, file.path(out_dir, "grouped_cv_parameter_trace.tsv"))
write_tsv_noquote(
  data.frame(
    cell_id = colnames(env$X),
    coefficient = selected$coefs,
    scissor_label = ifelse(
      colnames(env$X) %in% selected$pos, "Scissor+",
      ifelse(colnames(env$X) %in% selected$neg, "Scissor-", "background")
    ),
    stringsAsFactors = FALSE
  ),
  file.path(out_dir, "grouped_cv_cell_labels.tsv")
)
summary <- list(
  status = "complete",
  official_equivalent = FALSE,
  method = "custom_donor_grouped_CV",
  fold_unit = "donor",
  n_donors = length(donors),
  n_samples = nrow(env$X),
  selected_alpha = selected$alpha,
  selected_lambda = selected$lambda,
  selected_fraction = selected$fraction,
  fold_assignment_path = file.path(out_dir, "grouped_cv_fold_map.tsv"),
  seed = as.integer(config$random_seed %||% 312L),
  cutoff = cutoff,
  cutoff_reached = selected$fraction < cutoff,
  interpretation = "Supplemental sensitivity audit only; not official Scissor CV."
)
writeLines(
  jsonlite::toJSON(summary, auto_unbox = TRUE, pretty = TRUE, digits = NA),
  file.path(out_dir, "grouped_cv_summary.json")
)
write_stage_metadata(
  file.path(out_dir, "stage_metadata.json"),
  list(
    status = "complete",
    stage = "custom donor-grouped CV audit",
    analysis_id = config$analysis_id,
    manifest_sha256 = config$manifest_sha256,
    script_sha256 = config$script_sha256,
    config_path = attr(config, "config_path"),
    elapsed_seconds = clock_seconds() - started,
    official_equivalent = FALSE,
    summary = summary,
    package_versions = package_versions(c("R", "Scissor"))
  )
)
cat("CUSTOM DONOR-GROUPED CV AUDIT COMPLETED. This is not official Scissor CV.\n")
