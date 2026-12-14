#!/usr/bin/env Rscript
# Synthetic orientation and API smoke test for BayesPrism.
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1L) args[[1]] else paste0(
  "bayesprism_smoke_", format(Sys.time(), "%Y%m%d_%H%M%S")
)
if (file.exists(out_dir) && length(list.files(out_dir, all.files = FALSE, no.. = TRUE))) {
  stop("refusing to overwrite non-empty BayesPrism smoke output: ", out_dir)
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (!requireNamespace("BayesPrism", quietly = TRUE)) {
  stop("BayesPrism is not installed")
}

set.seed(20261111)
genes <- paste0("G", 1:180)
types <- rep(c("A", "B"), each = 60)
states <- rep(c("A0", "A1", "B0", "B1"), each = 30)
base <- stats::rpois(length(genes), lambda = 8)
ref <- matrix(0, nrow = 120, ncol = length(genes), dimnames = list(NULL, genes))
for (i in seq_along(states)) {
  rows <- which(states == states[[i]])
  signal <- if (states[[i]] == "A0") 1:45 else
    if (states[[i]] == "A1") 46:90 else
      if (states[[i]] == "B0") 91:135 else 136:180
  ref[rows, ] <- matrix(stats::rpois(length(rows) * length(genes), lambda = rep(base, each = length(rows))),
                        nrow = length(rows))
  ref[rows, signal] <- ref[rows, signal] + stats::rpois(length(rows) * length(signal), lambda = 18)
}
rownames(ref) <- paste0("cell_", seq_len(nrow(ref)))

weights <- rbind(c(0.4, 0.25, 0.25, 0.10), c(0.1, 0.2, 0.3, 0.4), c(0.25, 0.25, 0.25, 0.25))
mixture <- matrix(0, nrow = 3, ncol = length(genes), dimnames = list(paste0("sample_", 1:3), genes))
for (j in 1:nrow(weights)) {
  sampled_weights <- weights[j, ]
  mixture[j, ] <- colSums(ref * sampled_weights[rep(seq_along(states), length.out = nrow(ref))])
}
mixture <- round(mixture)

prism <- BayesPrism::new.prism(
  reference = ref,
  mixture = mixture,
  input.type = "count.matrix",
  cell.type.labels = types,
  cell.state.labels = states,
  key = NULL,
  outlier.cut = 0.01,
  outlier.fraction = 0.1
)
fit <- BayesPrism::run.prism(
  prism = prism,
  n.cores = 1,
  update.gibbs = FALSE,
  gibbs.control = list(chain.length = 100, burn.in = 40, thinning = 2, seed = 123)
)
fraction <- BayesPrism::get.fraction(
  bp = fit,
  which.theta = "first",
  state.or.type = "state"
)
if (nrow(fraction) != nrow(mixture) || !all(c("A0", "A1", "B0", "B1") %in% colnames(fraction))) {
  stop("BayesPrism fraction orientation/state contract failed")
}
if (any(!is.finite(fraction)) || any(fraction < 0)) {
  stop("BayesPrism returned invalid fractions")
}

write.table(
  data.frame(sample_id = rownames(fraction), fraction, check.names = FALSE),
  file.path(out_dir, "synthetic_fraction_state_first.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.csv(data.frame(
  check = c("reference_cells_by_genes", "mixture_samples_by_genes", "state_output", "fraction_orientation"),
  passed = TRUE
), file.path(out_dir, "bayesprism_smoke_summary.csv"), row.names = FALSE)
writeLines(capture.output(utils::sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("BAYESPRISM SYNTHETIC SMOKE TEST COMPLETED.\nOutput: ", normalizePath(out_dir), "\n", sep = "")
