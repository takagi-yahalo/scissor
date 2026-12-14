#!/usr/bin/env Rscript
# Synthetic smoke test of the installed official Scissor API.
# This tests software execution and result identity, not biological validity.
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(prefix, default) {
  hit <- grep(paste0("^", prefix), args, value = TRUE)
  if (!length(hit)) default else sub(paste0("^", prefix), "", hit[[1]])
}
families <- strsplit(get_arg("--families=", "binomial"), ",", fixed = TRUE)[[1]]
run_reliability <- identical(tolower(get_arg("--reliability=", "true")), "true")
run_evaluate <- identical(tolower(get_arg("--evaluate-cell=", "false")), "true")

if (!requireNamespace("Scissor", quietly = TRUE)) stop("Scissor package is not installed. Do not auto-install; request authorization first.")
if (!requireNamespace("Seurat", quietly = TRUE)) stop("Seurat is not installed.")
if (!requireNamespace("preprocessCore", quietly = TRUE)) stop("preprocessCore is not installed.")

allowed <- c("binomial", "gaussian", "cox")
if (any(!families %in% allowed)) stop("Unsupported family requested. Allowed: ", paste(allowed, collapse = ", "))

set.seed(20261111)
n_gene <- 240L
n_cell <- 80L
n_bulk <- 30L
genes <- paste0("GENE", seq_len(n_gene))
cells <- paste0("cell_", sprintf("%03d", seq_len(n_cell)))
cell_group <- rep(c(0L, 1L), each = n_cell / 2)
base_mu <- runif(n_gene, min = 3, max = 20)
mu <- matrix(rep(base_mu, n_cell), nrow = n_gene)
mu[1:60, cell_group == 1] <- mu[1:60, cell_group == 1] * 4
mu[61:120, cell_group == 0] <- mu[61:120, cell_group == 0] * 4
sc_counts <- matrix(rnbinom(n_gene * n_cell, mu = as.vector(mu), size = 8), nrow = n_gene,
                    dimnames = list(genes, cells))

# Build aggregate bulk-like samples with different mixtures of the two synthetic cell groups.
# These are intentionally simple test data, not a biological benchmark.
y_binary <- rep(c(0, 1), each = n_bulk / 2)
bulk_counts <- matrix(0, nrow = n_gene, ncol = n_bulk,
                      dimnames = list(genes, paste0("bulk_", sprintf("%02d", seq_len(n_bulk)))))
for (j in seq_len(n_bulk)) {
  if (y_binary[[j]] == 0) {
    idx0 <- sample(which(cell_group == 0), 32, replace = TRUE)
    idx1 <- sample(which(cell_group == 1), 8, replace = TRUE)
  } else {
    idx0 <- sample(which(cell_group == 0), 8, replace = TRUE)
    idx1 <- sample(which(cell_group == 1), 32, replace = TRUE)
  }
  bulk_counts[, j] <- rowSums(sc_counts[, c(idx0, idx1), drop = FALSE])
}
# Use a log-expression-like bulk matrix; the package performs its own joint quantile normalization.
bulk_expr <- log2(1 + sweep(bulk_counts, 2, pmax(colSums(bulk_counts), 1), "/") * 1e6)

out_dir <- file.path(getwd(), paste0("scissor_smoke_", format(Sys.time(), "%Y%m%d_%H%M%S")))
dir.create(out_dir, recursive = TRUE)
results <- list()

for (fam in families) {
  cat("\n--- Smoke test family:", fam, "---\n")
  if (fam == "binomial") {
    phenotype <- y_binary
    tag <- c("class_0", "class_1")
  } else if (fam == "gaussian") {
    phenotype <- seq_len(n_bulk) + rnorm(n_bulk, sd = 0.1)
    # The audited implementation checks length(tag) == length(table(Y)); this tag only
    # satisfies that source-level check and does not discretize or replace the continuous Y.
    tag <- names(table(phenotype))
  } else {
    phenotype <- cbind(time = rexp(n_bulk, rate = ifelse(y_binary == 1, 0.12, 0.06)) + 0.1,
                       status = rbinom(n_bulk, size = 1, prob = 0.75))
    tag <- NULL
  }

  save_file <- file.path(out_dir, paste0("Scissor_inputs_", fam, ".RData"))
  fit <- Scissor::Scissor(
    bulk_dataset = bulk_expr,
    sc_dataset = sc_counts,
    phenotype = phenotype,
    tag = tag,
    alpha = 0.5,
    cutoff = 0.20,
    family = fam,
    Save_file = save_file
  )

  required_fields <- c("para", "Coefs", "Scissor_pos", "Scissor_neg")
  missing_fields <- setdiff(required_fields, names(fit))
  if (length(missing_fields)) stop("Result is missing expected audited fields: ", paste(missing_fields, collapse = ", "))

  input_env <- new.env(parent = emptyenv())
  loaded_names <- load(save_file, envir = input_env)
  required_inputs <- c("X", "Y", "network", "Expression_bulk", "Expression_cell")
  if (!all(required_inputs %in% loaded_names)) stop("Saved inputs missing: ", paste(setdiff(required_inputs, loaded_names), collapse = ", "))
  X <- input_env$X
  if (!identical(dim(X), c(n_bulk, n_cell))) stop("X dimensions do not equal bulk samples x single cells.")
  if (!identical(rownames(X), colnames(bulk_expr))) stop("X bulk-sample row order does not exactly match bulk expression column order.")
  if (!identical(colnames(X), colnames(sc_counts))) stop("X cell order does not exactly match the supplied cell-matrix column order.")
  if (anyDuplicated(colnames(X)) || anyDuplicated(rownames(X))) stop("Duplicate sample or cell IDs detected in X.")
  if (length(fit$Coefs) != ncol(X)) stop("Coefficient length does not match X cell dimension.")
  if (!identical(dim(input_env$network), c(n_cell, n_cell))) stop("Network dimensions do not equal cells x cells.")
  if (!identical(rownames(input_env$network), colnames(X)) || !identical(colnames(input_env$network), colnames(X))) stop("Network node order does not exactly match X cell order.")
  if (!identical(dim(input_env$Expression_bulk), c(n_gene, n_bulk))) stop("Expression_bulk dimensions are unexpected.")
  if (!identical(dim(input_env$Expression_cell), c(n_gene, n_cell))) stop("Expression_cell dimensions are unexpected.")
  if (!identical(colnames(input_env$Expression_bulk), colnames(bulk_expr))) stop("Saved bulk expression order mismatch.")
  if (!identical(colnames(input_env$Expression_cell), colnames(sc_counts))) stop("Saved cell expression order mismatch.")
  if (length(fit$para$alpha) != 1 || !is.finite(fit$para$alpha) || length(fit$para$lambda) != 1 || !is.finite(fit$para$lambda)) stop("Selected alpha/lambda are not finite scalar values.")
  if (!identical(as.character(fit$para$family), fam)) stop("Returned family does not match requested family.")
  if (is.null(names(fit$Coefs))) {
    message("Official Coefs are unnamed; a wrapper-derived cell mapping will be written only after dimension/order checks.")
  } else if (!identical(names(fit$Coefs), colnames(X))) {
    stop("Named coefficient vector is not in exact X cell order.")
  }
  if (length(intersect(fit$Scissor_pos, fit$Scissor_neg))) stop("Scissor_pos and Scissor_neg overlap.")
  selected <- c(fit$Scissor_pos, fit$Scissor_neg)
  if (length(setdiff(selected, colnames(X)))) stop("Selected cell IDs are not a subset of X columns.")
  if (any(!is.finite(fit$Coefs))) stop("Non-finite coefficients in Scissor result.")
  expected_pos <- colnames(X)[fit$Coefs > 0]
  expected_neg <- colnames(X)[fit$Coefs < 0]
  if (!setequal(expected_pos, fit$Scissor_pos)) stop("Scissor_pos does not match positive coefficient positions.")
  if (!setequal(expected_neg, fit$Scissor_neg)) stop("Scissor_neg does not match negative coefficient positions.")

  # Attach IDs to a local copy only after the order/sign/length checks above.
  coef_with_cell_id <- fit$Coefs
  names(coef_with_cell_id) <- colnames(X)
  write.csv(data.frame(cell_id = names(coef_with_cell_id), coefficient = as.numeric(coef_with_cell_id)),
            file.path(out_dir, paste0("coefficients_", fam, ".csv")), row.names = FALSE)
  writeLines(capture.output(str(fit)), file.path(out_dir, paste0("result_structure_", fam, ".txt")))

  reliability_result <- NULL
  if (run_reliability && length(selected) > 0) {
    nfold <- if (fam == "binomial") min(3L, min(table(phenotype))) else 3L
    if (nfold < 2L) {
      warning("Not enough observations per binary class for a 2-fold reliability smoke test; skipped.")
    } else {
      reliability_result <- Scissor::reliability.test(
        X = input_env$X, Y = input_env$Y, network = input_env$network,
        alpha = fit$para$alpha, family = fam, cell_num = length(selected),
        n = 5, nfold = nfold
      )
      if (!all(c("statistic", "p") %in% names(reliability_result))) stop("Unexpected reliability.test result structure.")
      writeLines(capture.output(str(reliability_result)), file.path(out_dir, paste0("reliability_", fam, ".txt")))
    }
  } else if (run_reliability) {
    message("No selected cells in this synthetic run; reliability.test skipped because cell_num=0 is not meaningful.")
  }

  eval_result <- NULL
  if (run_evaluate && length(selected) > 0) {
    eval_result <- Scissor::evaluate.cell(
      Load_file = save_file, Scissor_result = fit,
      FDR_cutoff = 0.05, bootstrap_n = 5
    )
    required_cols <- c("Mean correlation", "Correlation > 0", "Correlation < 0", "Significant Correlation",
                       "Coefficient", "Beta 0%", "Beta 25%", "Beta 50%", "Beta 75%", "Beta 100%", "Probability of zero")
    if (!all(required_cols %in% colnames(eval_result))) stop("evaluate.cell output columns differ from audited API.")
    write.csv(eval_result, file.path(out_dir, paste0("evaluate_cell_", fam, ".csv")))
  }

  results[[fam]] <- data.frame(
    family = fam,
    selected_alpha = as.numeric(fit$para$alpha),
    selected_lambda = as.numeric(fit$para$lambda),
    cutoff = 0.20,
    selected_positive = length(fit$Scissor_pos),
    selected_negative = length(fit$Scissor_neg),
    selected_fraction = length(selected) / n_cell,
    reliability_test_run = !is.null(reliability_result),
    evaluate_cell_run = !is.null(eval_result),
    stringsAsFactors = FALSE
  )
}

summary_df <- do.call(rbind, results)
write.csv(summary_df, file.path(out_dir, "smoke_test_summary.csv"), row.names = FALSE)
writeLines(capture.output(utils::sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("\nSMOKE TEST COMPLETED. Synthetic execution only; no biological inference.\nOutput directory: ", normalizePath(out_dir), "\n", sep = "")
print(summary_df)
