#!/usr/bin/env Rscript
# Audit the installed official Scissor package against a pinned source contract.
# This script never installs, updates, patches, or modifies package source.
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[[1]] else "scissor_api_audit"
expected_commit <- if (length(args) >= 2) tolower(args[[2]]) else "311560a1f160f665917e7da0fcf289914ee99773"
require_exact_commit <- if (length(args) >= 3) tolower(args[[3]]) == "true" else FALSE
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("Scissor", quietly = TRUE)) {
  stop("Package 'Scissor' is not installed. Do not auto-install; obtain user authorization first.")
}

pkg_desc <- utils::packageDescription("Scissor")
exports <- getNamespaceExports("Scissor")
core_functions <- c("Scissor", "Seurat_preprocessing", "reliability.test")
optional_functions <- c("evaluate.cell")
missing_core <- setdiff(core_functions, exports)
installed_sha <- if (!is.null(pkg_desc$RemoteSha)) pkg_desc$RemoteSha else if (!is.null(pkg_desc$GithubSHA1)) pkg_desc$GithubSHA1 else NA_character_
commit_match <- !is.na(installed_sha) && identical(tolower(installed_sha), expected_commit)

expected_formals <- list(
  Scissor = c("bulk_dataset", "sc_dataset", "phenotype", "tag", "alpha", "cutoff", "family", "Save_file", "Load_file"),
  Seurat_preprocessing = c("counts", "project", "min.cells", "min.features", "normalization.method", "scale.factor", "selection.method", "resolution", "dims_Neighbors", "dims_TSNE", "dims_UMAP", "verbose"),
  reliability.test = c("X", "Y", "network", "alpha", "family", "cell_num", "n", "nfold"),
  evaluate.cell = c("Load_file", "Scissor_result", "FDR_cutoff", "bootstrap_n")
)
formals_ok <- list()
function_bodies <- list()
lines <- c(
  "SCISSOR OFFICIAL API AUDIT",
  paste0("Audit timestamp UTC: ", format(Sys.time(), tz = "UTC", usetz = TRUE)),
  paste0("Package version: ", as.character(utils::packageVersion("Scissor"))),
  paste0("DESCRIPTION Version: ", if (!is.null(pkg_desc$Version)) pkg_desc$Version else "NA"),
  paste0("RemoteSha: ", if (!is.null(pkg_desc$RemoteSha)) pkg_desc$RemoteSha else "NOT_RECORDED"),
  paste0("GithubSHA1: ", if (!is.null(pkg_desc$GithubSHA1)) pkg_desc$GithubSHA1 else "NOT_RECORDED"),
  paste0("RemoteRef: ", if (!is.null(pkg_desc$RemoteRef)) pkg_desc$RemoteRef else "NOT_RECORDED"),
  paste0("Expected audited commit: ", expected_commit),
  paste0("Installed commit matches: ", commit_match),
  paste0("Require exact commit: ", require_exact_commit),
  paste0("License: ", if (!is.null(pkg_desc$License)) pkg_desc$License else "NA"),
  paste0("R: ", R.version.string),
  paste0("Seurat: ", if (requireNamespace("Seurat", quietly = TRUE)) as.character(utils::packageVersion("Seurat")) else "NOT_INSTALLED"),
  paste0("SeuratObject: ", if (requireNamespace("SeuratObject", quietly = TRUE)) as.character(utils::packageVersion("SeuratObject")) else "NOT_INSTALLED"),
  paste0("Matrix: ", if (requireNamespace("Matrix", quietly = TRUE)) as.character(utils::packageVersion("Matrix")) else "NOT_INSTALLED"),
  paste0("preprocessCore: ", if (requireNamespace("preprocessCore", quietly = TRUE)) as.character(utils::packageVersion("preprocessCore")) else "NOT_INSTALLED"),
  paste0("Core exports missing: ", if (length(missing_core)) paste(missing_core, collapse = ", ") else "none"),
  "", "FUNCTION FORMALS"
)

for (name in names(expected_formals)) {
  if (name %in% exports) {
    fun <- getExportedValue("Scissor", name)
    actual <- names(formals(fun))
    formals_ok[[name]] <- identical(actual, expected_formals[[name]])
    lines <- c(lines, paste0("\n### Scissor::", name), capture.output(print(formals(fun))),
               paste0("Expected formal names exact match: ", formals_ok[[name]]))
    body_text <- paste(deparse(body(fun)), collapse = "\n")
    function_bodies[[name]] <- body_text
    writeLines(body_text, file.path(out_dir, paste0(gsub("[^A-Za-z0-9_.-]", "_", name), "_body.R")), useBytes = TRUE)
  } else {
    formals_ok[[name]] <- FALSE
    lines <- c(lines, paste0("\n### Scissor::", name, " — NOT EXPORTED"))
  }
}

# Check algorithm-defining code paths. These checks intentionally fail closed when the
# installed source no longer resembles the audited implementation; review before use.
source_checks <- c()
if ("Scissor" %in% names(function_bodies)) {
  flat <- gsub("[[:space:]]+", "", function_bodies[["Scissor"]])
  source_checks <- c(
    common_gene_intersection = grepl("common<-intersect(rownames(bulk_dataset),rownames(sc_dataset))", flat, fixed = TRUE),
    concatenated_bulk_and_cells = grepl("dataset0<-cbind(bulk_dataset[common,],sc_exprs[common,])", flat, fixed = TRUE),
    one_joint_quantile_normalization = grepl("dataset1<-normalize.quantiles(dataset0)", flat, fixed = TRUE),
    split_normalized_blocks = grepl("Expression_bulk<-dataset1[,1:ncol(bulk_dataset)]", flat, fixed = TRUE) && grepl("Expression_cell<-dataset1[,(ncol(bulk_dataset)+1):ncol(dataset1)]", flat, fixed = TRUE),
    pearson_cell_bulk_correlation = grepl("X<-cor(Expression_bulk,Expression_cell)", flat, fixed = TRUE),
    legacy_RNA_data_slot = grepl("sc_dataset@assays$RNA@data", flat, fixed = TRUE),
    legacy_RNA_snn_graph = grepl("sc_dataset@graphs$RNA_snn", flat, fixed = TRUE),
    matrix_branch_fixed_dims_1_to_10 = grepl("FindNeighbors(Seurat_tmp,dims=1:10,verbose=F)", flat, fixed = TRUE),
    graph_binarization = grepl("network[which(network!=0)]<-1", flat, fixed = TRUE),
    per_alpha_internal_seed = grepl("set.seed(123)", flat, fixed = TRUE),
    selected_fraction_cutoff = grepl("percentage<cutoff", flat, fixed = TRUE),
    expected_default_alpha_grid = grepl("0.005,0.01,0.05,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9", flat, fixed = TRUE),
    required_result_components = grepl("Scissor_pos=Cell1", flat, fixed = TRUE) && grepl("Scissor_neg=Cell2", flat, fixed = TRUE) && grepl("Coefs=Coefs", flat, fixed = TRUE)
  )
}

if ("Seurat_preprocessing" %in% names(function_bodies)) {
  pp <- formals(getExportedValue("Scissor", "Seurat_preprocessing"))
  defaults <- c("min.cells", "min.features", "normalization.method", "scale.factor", "selection.method", "resolution", "dims_Neighbors", "dims_TSNE", "dims_UMAP")
  lines <- c(lines, "", "SEURAT_PREPROCESSING DEFAULTS")
  for (nm in defaults) {
    value <- if (nm %in% names(pp)) paste(deparse(pp[[nm]]), collapse = "") else "MISSING"
    lines <- c(lines, paste0(nm, " = ", value))
  }
  pp_body <- gsub("[[:space:]]+", "", function_bodies[["Seurat_preprocessing"]])
  source_checks <- c(source_checks,
    preprocessing_min_cells_default_400 = grepl("min.cells=400", paste0("min.cells=", deparse(pp[["min.cells"]])), fixed = TRUE),
    creates_seurat_object_using_min_cells = grepl("CreateSeuratObject(counts=counts,project=project,min.cells=min.cells,min.features=min.features)", pp_body, fixed = TRUE))
}

if ("reliability.test" %in% names(function_bodies)) {
  rel <- function_bodies[["reliability.test"]]
  if (exists("test_lm", envir = asNamespace("Scissor"), inherits = FALSE)) {
    helper <- get("test_lm", envir = asNamespace("Scissor"))
    helper_text <- paste(deparse(body(helper)), collapse = "\n")
    writeLines(helper_text, file.path(out_dir, "test_lm_body.R"), useBytes = TRUE)
    lines <- c(lines, "", "test_lm helper body saved for empirical-p inspection")
  }
  for (nm in c("test_lm", "test_logit", "test_cox")) {
    if (exists(nm, envir = asNamespace("Scissor"), inherits = FALSE)) {
      helper <- get(nm, envir = asNamespace("Scissor"))
      helper_text <- paste(deparse(body(helper)), collapse = "\n")
      helper_flat <- gsub("[[:space:]]+", "", helper_text)
      writeLines(helper_text, file.path(out_dir, paste0(nm, "_body.R")), useBytes = TRUE)
      if (nm == "test_lm") {
        source_checks <- c(
          source_checks,
          reliability_gaussian_p_is_k_over_n = grepl("p<-sum(background<statistic)/n", helper_flat, fixed = TRUE)
        )
      }
      if (nm == "test_logit") {
        source_checks <- c(
          source_checks,
          reliability_binomial_p_is_k_over_n = grepl("p<-sum(background>statistic)/n", helper_flat, fixed = TRUE)
        )
      }
      if (nm == "test_cox") {
        source_checks <- c(
          source_checks,
          reliability_cox_p_is_k_over_n = grepl("p<-sum(background>statistic)/n", helper_flat, fixed = TRUE)
        )
      }
    }
  }
  lines <- c(lines, paste0("reliability.test body captured: ", nzchar(rel)))
}

if ("evaluate.cell" %in% names(function_bodies)) {
  ev_formals <- names(formals(getExportedValue("Scissor", "evaluate.cell")))
  ev_body <- gsub("[[:space:]]+", "", function_bodies[["evaluate.cell"]])
  source_checks <- c(source_checks,
    evaluate_cell_uses_FDR_cutoff = "FDR_cutoff" %in% ev_formals,
    evaluate_cell_uses_bootstrap_n = "bootstrap_n" %in% ev_formals,
    evaluate_cell_returns_named_11_column_summary = grepl('"Mean correlation"', ev_body, fixed = TRUE) && grepl('"Probability of zero"', ev_body, fixed = TRUE)
  )
}

lines <- c(lines, "", "SOURCE CONTRACT CHECKS", if (length(source_checks)) paste(names(source_checks), ifelse(source_checks, "PASS", "NOT_CONFIRMED"), sep = ": ") else "No source checks available.")
lines <- c(lines, "", "SESSION INFO", capture.output(utils::sessionInfo()))
writeLines(lines, file.path(out_dir, "scissor_api_audit.txt"), useBytes = TRUE)
cat(paste(lines, collapse = "\n"), "\n")

failed_checks <- names(source_checks)[!source_checks]
required_formal_checks <- c("Scissor", "Seurat_preprocessing", "reliability.test")
failed_formals <- required_formal_checks[!vapply(required_formal_checks, function(nm) isTRUE(formals_ok[[nm]]), logical(1))]
if ("evaluate.cell" %in% exports && !isTRUE(formals_ok[["evaluate.cell"]])) {
  failed_formals <- c(failed_formals, "evaluate.cell")
}
if (length(missing_core)) stop("Required core exports are missing: ", paste(missing_core, collapse = ", "))
if (require_exact_commit && !commit_match) stop("Installed Scissor commit does not match audited commit.")
if (length(failed_formals)) stop("Installed function signatures differ from audited API: ", paste(failed_formals, collapse = ", "), ". Review source/API before analysis.")
if (length(failed_checks)) stop("Installed source failed audited contract checks: ", paste(failed_checks, collapse = ", "), ". Review source/API before analysis.")
if (!commit_match) warning("Installed package commit could not be confirmed as the audited commit. Behavior checks passed; manually review source and retain this audit.")
cat("\nAPI AUDIT PASSED THE IMPLEMENTATION CHECKS. This is not a biological validation.\n")
