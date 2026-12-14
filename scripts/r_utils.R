suppressPackageStartupMessages(library(jsonlite))

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

fail <- function(...) stop(paste0(...), call. = FALSE)

arg_value <- function(args, flag) {
  index <- match(flag, args)
  if (is.na(index) || index == length(args)) fail("missing value for ", flag)
  args[[index + 1L]]
}

read_config <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (!"--config" %in% args) fail("usage: <script> --config <analysis.json>")
  path <- normalizePath(arg_value(args, "--config"), mustWork = TRUE)
  config <- fromJSON(path, simplifyVector = TRUE)
  attr(config, "config_path") <- path
  config
}

require_packages <- function(packages) {
  missing <- packages[!vapply(
    packages,
    function(pkg) requireNamespace(pkg, quietly = TRUE),
    logical(1)
  )]
  if (length(missing)) {
    fail("missing R packages: ", paste(missing, collapse = ", "))
  }
}

package_versions <- function(packages) {
  setNames(
    lapply(packages, function(pkg) {
      if (identical(pkg, "R")) return(R.version.string)
      if (requireNamespace(pkg, quietly = TRUE)) {
        as.character(utils::packageVersion(pkg))
      } else {
        NA_character_
      }
    }),
    packages
  )
}

delimiter_for <- function(path, configured = "auto") {
  if (identical(configured, "csv")) return(",")
  if (identical(configured, "tsv")) return("\t")
  suffixes <- tolower(tools::file_ext(path))
  if (suffixes %in% c("tsv", "tab")) "\t" else ","
}

read_delimited <- function(path, delimiter = "auto") {
  read.csv(
    path,
    sep = delimiter_for(path, delimiter),
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    na.strings = c("", "NA", "NaN")
  )
}

read_genes_by_samples <- function(path, delimiter = "auto") {
  data <- read_delimited(path, delimiter)
  if (ncol(data) < 2L) fail("bulk table needs at least two columns: ", path)
  genes <- trimws(as.character(data[[1]]))
  if (any(is.na(genes) | genes == "")) fail("blank gene ID in ", path)
  if (anyDuplicated(genes)) fail("duplicate gene IDs in ", path)
  matrix <- as.matrix(data[, -1, drop = FALSE])
  storage.mode(matrix) <- "numeric"
  rownames(matrix) <- genes
  samples <- trimws(colnames(matrix))
  if (any(is.na(samples) | samples == "")) fail("blank sample ID in ", path)
  if (anyDuplicated(samples)) fail("duplicate sample IDs in ", path)
  if (any(!is.finite(matrix))) fail("non-finite bulk value in ", path)
  matrix
}

assert_new_output <- function(path) {
  if (file.exists(path)) fail("refusing to overwrite existing output: ", path)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
}

save_rds_atomic <- function(object, path) {
  assert_new_output(path)
  temporary <- paste0(path, ".tmp")
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  saveRDS(object, temporary)
  if (!file.rename(temporary, path)) fail("could not finalize RDS output: ", path)
  invisible(path)
}

write_tsv_noquote <- function(data, path) {
  assert_new_output(path)
  utils::write.table(
    data,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE,
    na = "NA"
  )
}

write_stage_metadata <- function(path, payload) {
  assert_new_output(path)
  payload$status <- if (is.null(payload$status)) "complete" else payload$status
  writeLines(
    jsonlite::toJSON(payload, pretty = TRUE, auto_unbox = TRUE, digits = NA),
    con = path,
    useBytes = TRUE
  )
}

as_character_vector <- function(value) {
  if (is.null(value) || length(value) == 0L) return(character())
  trimws(as.character(unlist(value, use.names = FALSE)))
}

as_numeric_vector <- function(value) {
  if (is.null(value) || length(value) == 0L) return(numeric())
  suppressWarnings(as.numeric(unlist(value, use.names = FALSE)))
}

assert_finite_numeric <- function(value, label) {
  if (any(!is.finite(value))) fail(label, " must contain only finite numbers")
  value
}

clock_seconds <- function() as.numeric(Sys.time())

pairwise_ari <- function(a, b) {
  if (length(a) != length(b)) stop("ARI vectors must have equal length")
  keep <- !is.na(a) & !is.na(b)
  a <- as.character(a[keep])
  b <- as.character(b[keep])
  n <- length(a)
  if (n < 2L) return(NA_real_)
  tab <- table(a, b)
  choose2 <- function(x) x * (x - 1) / 2
  sum_ij <- sum(choose2(tab))
  sum_a <- sum(choose2(rowSums(tab)))
  sum_b <- sum(choose2(colSums(tab)))
  total <- choose2(n)
  expected <- sum_a * sum_b / total
  maximum <- (sum_a + sum_b) / 2
  if (maximum == expected) return(1)
  (sum_ij - expected) / (maximum - expected)
}

pairwise_nmi <- function(a, b) {
  if (length(a) != length(b)) stop("NMI vectors must have equal length")
  keep <- !is.na(a) & !is.na(b)
  a <- as.character(a[keep])
  b <- as.character(b[keep])
  tab <- table(a, b)
  n <- sum(tab)
  if (n == 0L) return(NA_real_)
  pij <- tab / n
  pi <- rowSums(pij)
  pj <- colSums(pij)
  nz <- pij > 0
  mi <- sum(pij[nz] * log(pij[nz] / outer(pi, pj)[nz]))
  ha <- -sum(pi[pi > 0] * log(pi[pi > 0]))
  hb <- -sum(pj[pj > 0] * log(pj[pj > 0]))
  denominator <- (ha + hb) / 2
  if (denominator == 0) return(1)
  mi / denominator
}

cluster_jaccard <- function(baseline, comparison) {
  baseline_levels <- unique(as.character(baseline))
  comparison_levels <- unique(as.character(comparison))
  result <- data.frame(
    baseline_state = character(),
    comparison_state = character(),
    jaccard = numeric(),
    stringsAsFactors = FALSE
  )
  for (a in baseline_levels) {
    a_cells <- names(baseline)[as.character(baseline) == a]
    for (b in comparison_levels) {
      b_cells <- names(comparison)[as.character(comparison) == b]
      union_n <- length(union(a_cells, b_cells))
      jaccard <- if (union_n) length(intersect(a_cells, b_cells)) / union_n else NA_real_
      result <- rbind(
        result,
        data.frame(
          baseline_state = a,
          comparison_state = b,
          jaccard = jaccard,
          stringsAsFactors = FALSE
        )
      )
    }
  }
  result
}

one_to_one_jaccard <- function(baseline, comparison) {
  baseline_levels <- unique(as.character(baseline))
  comparison_levels <- unique(as.character(comparison))
  if (!length(baseline_levels) || !length(comparison_levels)) {
    return(data.frame(
      baseline_state = character(),
      comparison_state = character(),
      jaccard = numeric(),
      stringsAsFactors = FALSE
    ))
  }
  pairs <- cluster_jaccard(baseline, comparison)
  weights <- matrix(
    0,
    nrow = length(baseline_levels),
    ncol = length(comparison_levels),
    dimnames = list(baseline_levels, comparison_levels)
  )
  for (i in seq_len(nrow(pairs))) {
    if (is.finite(pairs$jaccard[[i]])) {
      weights[pairs$baseline_state[[i]], pairs$comparison_state[[i]]] <-
        pairs$jaccard[[i]]
    }
  }
  assignment <- max_weight_assignment(weights)
  matched <- assignment[assignment$match_status == "matched", , drop = FALSE]
  data.frame(
    baseline_state = matched$row_name,
    comparison_state = matched$column_name,
    jaccard = matched$weight,
    stringsAsFactors = FALSE
  )
}

# Hungarian minimum-cost assignment for a square matrix. The public matching
# helper converts Jaccard weights to costs and adds dummy rows/columns so that
# either state universe may contain unmatched labels.
hungarian_linear_assignment <- function(cost) {
  cost <- as.matrix(cost)
  n <- nrow(cost)
  if (n == 0L) return(integer())
  if (ncol(cost) != n) stop("Hungarian assignment requires a square matrix")
  u <- rep(0, n + 1L)
  v <- rep(0, n + 1L)
  p <- rep(0L, n + 1L)
  way <- rep(0L, n + 1L)
  for (i in seq_len(n)) {
    p[[1L]] <- i
    j0 <- 0L
    minv <- rep(Inf, n + 1L)
    used <- rep(FALSE, n + 1L)
    repeat {
      used[[j0 + 1L]] <- TRUE
      i0 <- p[[j0 + 1L]]
      delta <- Inf
      j1 <- 0L
      for (j in seq_len(n)) {
        if (!used[[j + 1L]]) {
          cur <- cost[i0, j] - u[[i0 + 1L]] - v[[j + 1L]]
          if (cur < minv[[j + 1L]]) {
            minv[[j + 1L]] <- cur
            way[[j + 1L]] <- j0
          }
          if (minv[[j + 1L]] < delta) {
            delta <- minv[[j + 1L]]
            j1 <- j
          }
        }
      }
      for (j in 0:n) {
        if (used[[j + 1L]]) {
          u[[p[[j + 1L]] + 1L]] <- u[[p[[j + 1L]] + 1L]] + delta
          v[[j + 1L]] <- v[[j + 1L]] - delta
        } else {
          minv[[j + 1L]] <- minv[[j + 1L]] - delta
        }
      }
      j0 <- j1
      if (p[[j0 + 1L]] == 0L) break
    }
    repeat {
      j1 <- way[[j0 + 1L]]
      p[[j0 + 1L]] <- p[[j1 + 1L]]
      j0 <- j1
      if (j0 == 0L) break
    }
  }
  assignment <- integer(n)
  for (j in seq_len(n)) {
    if (p[[j + 1L]] != 0L) assignment[[p[[j + 1L]]]] <- j
  }
  assignment
}

max_weight_assignment <- function(weights) {
  weights <- as.matrix(weights)
  if (!length(weights)) {
    return(data.frame(
      row_name = character(),
      column_name = character(),
      weight = numeric(),
      match_status = character(),
      stringsAsFactors = FALSE
    ))
  }
  row_names <- rownames(weights)
  column_names <- colnames(weights)
  if (is.null(row_names)) row_names <- as.character(seq_len(nrow(weights)))
  if (is.null(column_names)) column_names <- as.character(seq_len(ncol(weights)))
  n_row <- nrow(weights)
  n_col <- ncol(weights)
  max_weight <- max(weights, na.rm = TRUE)
  if (!is.finite(max_weight)) {
    fail("matching weights must contain a finite value")
  }
  max_weight <- max(max_weight, 0)
  unmatched_cost <- max_weight + 1
  size <- n_row + n_col
  cost <- matrix(unmatched_cost, nrow = size, ncol = size)
  cost[(n_row + 1L):size, (n_col + 1L):size] <- 0
  for (i in seq_len(n_row)) {
    for (j in seq_len(n_col)) {
      value <- weights[i, j]
      if (is.finite(value)) cost[i, j] <- max_weight - value
    }
    cost[i, n_col + i] <- unmatched_cost
  }
  for (j in seq_len(n_col)) {
    cost[n_row + j, j] <- unmatched_cost
  }
  assignment <- hungarian_linear_assignment(cost)
  rows <- vector("list", n_row)
  for (i in seq_len(n_row)) {
    col <- assignment[[i]]
    if (col >= 1L && col <= n_col) {
      value <- weights[i, col]
      if (is.finite(value) && value > 0) {
        rows[[i]] <- data.frame(
          row_name = row_names[[i]],
          column_name = column_names[[col]],
          weight = as.numeric(value),
          match_status = "matched",
          stringsAsFactors = FALSE
        )
      } else {
        rows[[i]] <- data.frame(
          row_name = row_names[[i]],
          column_name = NA_character_,
          weight = 0,
          match_status = "unmatched",
          stringsAsFactors = FALSE
        )
      }
    } else {
      rows[[i]] <- data.frame(
        row_name = row_names[[i]],
        column_name = NA_character_,
        weight = 0,
        match_status = "unmatched",
        stringsAsFactors = FALSE
      )
    }
  }
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

coerce_seurat_v3_compatible <- function(
    object,
    assay = "RNA",
    counts_layer = "counts",
    n_hvg = 3000L,
    n_cores = 1L,
    preprocessing = list()) {
  major <- as.integer(strsplit(as.character(utils::packageVersion("Seurat")), "\\.")[[1]][1])
  normalize_method <- as.character(
    preprocessing$normalize_method %||% "LogNormalize"
  )
  scale_factor <- as.numeric(preprocessing$scale_factor %||% 10000)
  hvg_method <- as.character(preprocessing$hvg_selection_method %||% "vst")
  n_hvg <- as.integer(preprocessing$n_hvg %||% n_hvg)
  pca_request <- preprocessing$pca_npcs %||% "auto"
  neighbor_request <- preprocessing$neighbor_dims %||% "auto"
  if (!normalize_method %in% c("LogNormalize", "CLR", "RC") ||
      !is.finite(scale_factor) || scale_factor <= 0 ||
      !hvg_method %in% c("vst", "mean.var.plot", "dispersion") ||
      !is.finite(n_hvg) || n_hvg < 1L) {
    fail("invalid Seurat compatibility preprocessing parameters")
  }
  if (!identical(as.character(pca_request), "auto") &&
      (!is.finite(as.numeric(pca_request)) || as.numeric(pca_request) < 2)) {
    fail("compatibility.pca_npcs must be auto or an integer >= 2")
  }
  if (!identical(as.character(neighbor_request), "auto") &&
      (!is.finite(as.numeric(neighbor_request)) ||
       as.numeric(neighbor_request) < 2)) {
    fail("compatibility.neighbor_dims must be auto or an integer >= 2")
  }
  requested_preprocessing <- list(
    normalize_method = normalize_method,
    scale_factor = scale_factor,
    hvg_selection_method = hvg_method,
    n_hvg = n_hvg,
    pca_npcs = pca_request,
    neighbor_dims = neighbor_request
  )
  if (major < 5L) {
    return(list(
      object = object,
      rebuilt = FALSE,
      adapter = "native_legacy_seurat",
      preprocessing = requested_preprocessing
    ))
  }
  if (assay %in% names(object@assays) && !inherits(object@assays[[assay]], "Assay5")) {
    return(list(
      object = object,
      rebuilt = FALSE,
      adapter = "native_legacy_assay",
      preprocessing = requested_preprocessing
    ))
  }
  counts <- tryCatch(
    Seurat::GetAssayData(object, assay = assay, layer = counts_layer),
    error = function(e) Seurat::GetAssayData(object, assay = assay, slot = counts_layer)
  )
  metadata <- object@meta.data
  old_option <- getOption("Seurat.object.assay.version")
  options(Seurat.object.assay.version = "v3")
  on.exit(options(Seurat.object.assay.version = old_option), add = TRUE)
  rebuilt <- Seurat::CreateSeuratObject(counts = counts)
  rebuilt <- Seurat::AddMetaData(rebuilt, metadata = metadata)
  rebuilt <- Seurat::NormalizeData(
    rebuilt,
    normalization.method = normalize_method,
    scale.factor = scale_factor,
    verbose = FALSE
  )
  rebuilt <- Seurat::FindVariableFeatures(
    rebuilt,
    selection.method = hvg_method,
    nfeatures = as.integer(n_hvg),
    verbose = FALSE
  )
  rebuilt <- Seurat::ScaleData(rebuilt, verbose = FALSE)
  max_pcs <- min(50L, ncol(rebuilt) - 1L, nrow(rebuilt) - 1L)
  if (max_pcs < 2L) stop("at least three cells and three genes are required for PCA", call. = FALSE)
  pca_npcs <- if (identical(as.character(pca_request), "auto")) {
    max_pcs
  } else {
    min(max_pcs, max(2L, as.integer(pca_request)))
  }
  neighbor_dims <- if (identical(as.character(neighbor_request), "auto")) {
    pca_npcs
  } else {
    min(pca_npcs, max(2L, as.integer(neighbor_request)))
  }
  rebuilt <- Seurat::RunPCA(rebuilt, npcs = pca_npcs, verbose = FALSE)
  rebuilt <- Seurat::FindNeighbors(
    rebuilt,
    dims = seq_len(neighbor_dims),
    verbose = FALSE
  )
  list(
    object = rebuilt,
    rebuilt = TRUE,
    adapter = "custom_seurat_v5_rebuild",
    preprocessing = list(
      normalize_method = normalize_method,
      scale_factor = scale_factor,
      hvg_selection_method = hvg_method,
      n_hvg = n_hvg,
      pca_npcs = pca_npcs,
      neighbor_dims = neighbor_dims
    )
  )
}
