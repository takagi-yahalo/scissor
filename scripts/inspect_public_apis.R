#!/usr/bin/env Rscript
# Read-only public API and source-contract audit for SCISSORS, Scissor, BayesPrism.
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1L) args[[1]] else "public_api_audit"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1]])))
lines <- c(
  "PUBLIC API AND SOURCE CONTRACT AUDIT",
  paste0("UTC: ", format(Sys.time(), tz = "UTC", usetz = TRUE)),
  paste0("R: ", R.version.string),
  ""
)
errors <- character()
warnings <- character()

record_package <- function(pkg, required = TRUE) {
  available <- requireNamespace(pkg, quietly = TRUE)
  version <- if (available) as.character(utils::packageVersion(pkg)) else "NOT_INSTALLED"
  desc <- if (available) utils::packageDescription(pkg) else NULL
  remote_sha <- if (available && !is.null(desc$RemoteSha)) desc$RemoteSha else "NOT_RECORDED"
  lines <<- c(
    lines,
    paste0(pkg, " version: ", version),
    paste0(pkg, " RemoteSha/GithubSHA1: ", remote_sha)
  )
  if (required && !available) errors <<- c(errors, paste0(pkg, " is not installed"))
  available
}

scissors_ok <- record_package("SCISSORS")
scissor_ok <- record_package("Scissor")
bayes_ok <- record_package("BayesPrism")

check_formals <- function(pkg, fn, expected, required = TRUE) {
  if (!requireNamespace(pkg, quietly = TRUE)) return(FALSE)
  exports <- getNamespaceExports(pkg)
  if (!fn %in% exports) {
    if (required) errors <<- c(errors, paste0(pkg, "::", fn, " is not exported"))
    return(FALSE)
  }
  actual <- names(formals(getExportedValue(pkg, fn)))
  passed <- identical(actual, expected)
  lines <<- c(
    lines,
    paste0(pkg, "::", fn, " formals exact match: ", passed),
    paste0("  actual: ", paste(actual, collapse = ", ")),
    paste0("  expected: ", paste(expected, collapse = ", "))
  )
  if (required && !passed) {
    errors <<- c(errors, paste0(pkg, "::", fn, " formals differ from the audited contract"))
  }
  passed
}

if (scissors_ok) {
  check_formals("SCISSORS", "PrepareData", c(
    "seurat.object", "use.sct", "n.HVG", "use.parallel", "n.cores",
    "regress.mt", "regress.cc", "n.PC", "var.cutoff", "which.dim.reduc",
    "perplexity", "umap.lr", "initial.resolution", "nn.metric", "k.val",
    "do.plot", "random.seed"
  ))
  check_formals("SCISSORS", "ComputeSilhouetteScores", c(
    "seurat.obj", "dist.metric", "avg"
  ))
  check_formals("SCISSORS", "ReclusterCells", c(
    "seurat.object", "which.clust", "auto", "merge.clusters", "use.parallel",
    "n.cores", "use.sct", "n.HVG", "n.PC", "redo.embedding",
    "resolution.vals", "k.vals", "is.integrated", "integration.ident",
    "cutoff.score", "nn.metric", "regress.mt", "regress.cc", "random.seed"
  ))
  check_formals("SCISSORS", "IntegrateSubclusters", c(
    "original.object", "reclust.results", "do.plot"
  ))
  check_formals("SCISSORS", "FindSpecificMarkers", c(
    "seurat.object", "assay.use", "slot.use", "ident.use", "de.method",
    "perc.cutoff", "log2fc.cutoff", "fdr.cutoff", "min.pct"
  ))

  re_body <- gsub("[[:space:]]+", "", paste(deparse(body(SCISSORS::ReclusterCells)), collapse = ""))
  silhouette_body <- gsub("[[:space:]]+", "", paste(deparse(body(SCISSORS::ComputeSilhouetteScores)), collapse = ""))
  lines <<- c(
    lines,
    "",
    "SCISSORS SOURCE CAUTIONS",
    paste0("candidate score uses unweighted mean cluster silhouettes: ",
           grepl("mean\\(sil_res\\)", re_body, fixed = FALSE)),
    paste0("selected score must exceed cutoff strictly: ",
           grepl("max\\(sil_scores\\)>cutoff.score", re_body, fixed = FALSE)),
    paste0("ties use middle candidate: ",
           grepl("ceiling\\(length\\(best_params\\)/2\\)", re_body, fixed = FALSE)),
    paste0("is.integrated branch splits full seurat.object: ",
           grepl("SplitObject\\(seurat.object,split.by=integration.ident\\)", re_body, fixed = FALSE)),
    paste0("avg=FALSE result omits barcode column in source: ",
           !grepl("CellID|cell_id|barcode", silhouette_body, fixed = FALSE))
  )
}

if (scissor_ok) {
  expected_scissor <- c(
    "bulk_dataset", "sc_dataset", "phenotype", "tag", "alpha", "cutoff",
    "family", "Save_file", "Load_file"
  )
  expected_preprocess <- c(
    "counts", "project", "min.cells", "min.features", "normalization.method",
    "scale.factor", "selection.method", "resolution", "dims_Neighbors",
    "dims_TSNE", "dims_UMAP", "verbose"
  )
  expected_reliability <- c(
    "X", "Y", "network", "alpha", "family", "cell_num", "n", "nfold"
  )
  expected_evaluate <- c("Load_file", "Scissor_result", "FDR_cutoff", "bootstrap_n")
  check_formals("Scissor", "Scissor", expected_scissor)
  check_formals("Scissor", "Seurat_preprocessing", expected_preprocess)
  check_formals("Scissor", "reliability.test", expected_reliability)
  check_formals("Scissor", "evaluate.cell", expected_evaluate, required = FALSE)
  if ("APML1" %in% getNamespaceExports("Scissor") ||
      exists("APML1", envir = asNamespace("Scissor"), inherits = FALSE)) {
    apml1 <- get("APML1", envir = asNamespace("Scissor"), inherits = FALSE)
    lines <<- c(
      lines,
      "",
      "SCISSOR APML1 CUSTOM-CV HOOK",
      paste0("APML1 formals: ", paste(names(formals(apml1)), collapse = ", ")),
      paste0("foldid hook present: ", "foldid" %in% names(formals(apml1)))
    )
  }

  scissor_body <- gsub("[[:space:]]+", "", paste(deparse(body(Scissor::Scissor)), collapse = ""))
  lines <<- c(
    lines,
    "",
    "SCISSOR SOURCE CHECKS",
    paste0("joint quantile normalization on concatenated matrix: ",
           grepl("dataset0<-cbind\\(bulk_dataset\\[common,\\],sc_exprs\\[common,\\]\\)", scissor_body, fixed = FALSE) &&
             grepl("dataset1<-normalize.quantiles\\(dataset0\\)", scissor_body, fixed = FALSE)),
    paste0("legacy RNA data and graph paths: ",
           grepl("sc_dataset@assays\\$RNA@data", scissor_body, fixed = FALSE) &&
             grepl("sc_dataset@graphs\\$RNA_snn", scissor_body, fixed = FALSE)),
    paste0("matrix route lacks explicit NormalizeData call: ",
           !grepl("NormalizeData\\(", scissor_body, fixed = FALSE)),
    paste0("per-alpha internal set.seed(123): ",
           grepl("set.seed\\(123\\)", scissor_body, fixed = FALSE)),
    paste0("cutoff is selected-fraction stop rule: ",
           grepl("percentage<cutoff", scissor_body, fixed = FALSE))
  )
}

if (bayes_ok) {
  check_formals("BayesPrism", "new.prism", c(
    "reference", "input.type", "cell.type.labels", "cell.state.labels",
    "key", "mixture", "outlier.cut", "outlier.fraction"
  ))
  lines <- c(
    lines,
    paste0("BayesPrism::run.prism formals: ",
           paste(names(formals(BayesPrism::run.prism)), collapse = ", "))
  )
  check_formals("BayesPrism", "get.fraction", c(
    "bp", "which.theta", "state.or.type"
  ))
  extract_body <- gsub("[[:space:]]+", "", paste(deparse(body(BayesPrism::get.fraction)), collapse = ""))
  lines <<- c(
    lines,
    "",
    "BAYESPRISM SOURCE CAUTIONS",
    paste0("final state request warns and returns type information: ",
           grepl("onlycelltypeisavailable", extract_body, ignore.case = TRUE))
  )
}

lines <- c(lines, "", "ERRORS", if (length(errors)) paste0("- ", errors) else "None",
           "", "WARNINGS", if (length(warnings)) paste0("- ", warnings) else "None",
           "", "SESSION INFO", capture.output(utils::sessionInfo()))
writeLines(lines, file.path(out_dir, "public_api_audit.txt"), useBytes = TRUE)
cat(paste(lines, collapse = "\n"), "\n")

if (length(errors)) quit(status = 1)
cat("\nPUBLIC API CONTRACT CHECKS PASSED. RUNTIME SMOKE TESTS ARE STILL REQUIRED.\n")
