#!/usr/bin/env Rscript
# Global assignment regression. This script is PENDING unless R is available.
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args_all[grepl("^--file=", args_all)])
script_dir <- if (length(file_arg)) dirname(normalizePath(file_arg[[1]])) else getwd()
source(file.path(script_dir, "..", "scripts", "r_utils.R"))

weights <- matrix(
  c(
    0.90, 0.85, 0.00,
    0.80, 0.70, 0.00,
    0.10, 0.20, 0.60
  ),
  nrow = 3,
  byrow = TRUE,
  dimnames = list(c("r1", "r2", "r3"), c("c1", "c2", "c3"))
)
assignment <- max_weight_assignment(weights)
stopifnot(abs(sum(assignment$weight) - 2.25) < 1e-12)
stopifnot(sum(assignment$match_status == "matched") == 3L)
cat("GLOBAL_MATCHING_TEST PASS\n")
