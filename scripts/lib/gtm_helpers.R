# gtm_helpers.R
# =============================================================================
# Helpers shared across train_gtm_cv.R, train_gtm_full.R, infer_bulk_decon.R,
# and plot_cv_diagnostics.R.
#
# Functions:
#   stratified_kfold_split(cells, n_folds, seed)
#       → vector of fold labels (1..K), preserving cell-type proportions
#   build_natural_pseudobulk(counts, cells)
#       → list(counts=feat-vector, props=named numeric vector)
#       sums all counts, computes empirical proportions from cell_type
#   build_random_pseudobulks(counts, cells, n_pseudobulks, n_cells, alpha, seed)
#       → list(counts=mat[features × n_pb], props=mat[n_pb × n_celltypes])
#       Dirichlet-sampled mixing
#   aggregate_subtopics(theta_or_phi, topic_names)
#       → matrix collapsing K_total topic columns to n_celltypes columns by
#         summing over `_t1`, `_t2`, ... suffixes
#   compute_pseudobulk_metrics(estimated, true) → tibble
#   compute_per_celltype_metrics(estimated, true) → tibble
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})


# -----------------------------------------------------------------------------
# K-fold stratified split
# -----------------------------------------------------------------------------
stratified_kfold_split <- function(cells, n_folds = 5, seed = 42) {
  set.seed(seed)
  folds <- integer(nrow(cells))
  for (ct in unique(cells$cell_type)) {
    idx <- which(cells$cell_type == ct)
    shuffled <- sample(idx)
    fold_assn <- ((seq_along(shuffled) - 1L) %% n_folds) + 1L
    folds[shuffled] <- fold_assn
  }
  folds
}


# -----------------------------------------------------------------------------
# Natural pseudobulk: sum all held-out cells, compute empirical proportions
# -----------------------------------------------------------------------------
build_natural_pseudobulk <- function(counts, cells) {
  pb_counts <- as.numeric(Matrix::rowSums(counts))
  type_counts <- table(cells$cell_type)
  props <- as.numeric(type_counts) / sum(type_counts)
  names(props) <- names(type_counts)
  list(counts = pb_counts, props = props)
}


# -----------------------------------------------------------------------------
# Random pseudobulks with Dirichlet-sampled mixing
# -----------------------------------------------------------------------------
build_random_pseudobulks <- function(counts, cells, n_pseudobulks = 20,
                                     n_cells = 500, alpha = 1.0, seed = 42) {
  set.seed(seed)
  cell_types <- sort(unique(cells$cell_type))
  K <- length(cell_types)
  feat <- nrow(counts)

  pb_counts <- matrix(0, nrow = feat, ncol = n_pseudobulks)
  pb_props  <- matrix(0, nrow = n_pseudobulks, ncol = K)
  colnames(pb_props) <- cell_types

  per_type_idx <- lapply(cell_types, function(ct) which(cells$cell_type == ct))
  names(per_type_idx) <- cell_types

  for (i in seq_len(n_pseudobulks)) {
    # Dirichlet sample
    g <- rgamma(K, shape = alpha, rate = 1)
    p <- g / sum(g)
    n_per_type <- pmax(round(p * n_cells), 1L)
    pb_props[i, ] <- n_per_type / sum(n_per_type)

    sampled_cell_idx <- integer(0)
    for (k in seq_along(cell_types)) {
      pool <- per_type_idx[[k]]
      take <- min(n_per_type[k], length(pool))
      sampled_cell_idx <- c(sampled_cell_idx,
                            sample(pool, size = take, replace = (take > length(pool))))
    }
    pb_counts[, i] <- as.numeric(Matrix::rowSums(counts[, sampled_cell_idx, drop = FALSE]))
  }
  list(counts = pb_counts, props = pb_props)
}


# -----------------------------------------------------------------------------
# Sub-topic aggregation: collapse "_t1", "_t2", ... suffixes
# -----------------------------------------------------------------------------
aggregate_subtopics <- function(mat, topic_names) {
  # If columns are like "Exc_t1", "Exc_t2", "Inh_t1", strip "_tN" and sum
  base_names <- sub("_t[0-9]+$", "", topic_names)
  uniq <- sort(unique(base_names))
  out <- matrix(0, nrow = nrow(mat), ncol = length(uniq))
  colnames(out) <- uniq
  rownames(out) <- rownames(mat)
  for (k in seq_along(uniq)) {
    cols <- which(base_names == uniq[k])
    out[, k] <- if (length(cols) == 1) mat[, cols] else rowSums(mat[, cols, drop = FALSE])
  }
  # Renormalize rows to sum to 1
  rs <- rowSums(out)
  out / ifelse(rs > 0, rs, 1)
}


# -----------------------------------------------------------------------------
# Pseudobulk-level metrics
# -----------------------------------------------------------------------------
compute_pseudobulk_metrics <- function(estimated, true) {
  # estimated, true: matrices of (n_pb × n_celltypes), columns aligned by name
  stopifnot(identical(dim(estimated), dim(true)))
  n_pb <- nrow(estimated)
  out <- tibble(
    pb_idx       = seq_len(n_pb),
    pearson      = sapply(seq_len(n_pb), function(i) {
      a <- as.numeric(estimated[i, ]); b <- as.numeric(true[i, ])
      if (sd(a) == 0 || sd(b) == 0) NA_real_ else cor(a, b)
    }),
    rmse         = sapply(seq_len(n_pb), function(i) {
      sqrt(mean((as.numeric(estimated[i, ]) - as.numeric(true[i, ]))^2))
    })
  )
  out
}


# -----------------------------------------------------------------------------
# Per-cell-type metrics across pseudobulks
# -----------------------------------------------------------------------------
compute_per_celltype_metrics <- function(estimated, true) {
  ctypes <- intersect(colnames(estimated), colnames(true))
  do.call(rbind, lapply(ctypes, function(ct) {
    a <- as.numeric(estimated[, ct]); b <- as.numeric(true[, ct])
    tibble(
      cell_type        = ct,
      pearson_across_pb = if (sd(a) == 0 || sd(b) == 0) NA_real_ else cor(a, b),
      rmse_across_pb   = sqrt(mean((a - b)^2)),
      mean_estimated   = mean(a),
      mean_true        = mean(b),
      bias             = mean(a) - mean(b)
    )
  }))
}


# -----------------------------------------------------------------------------
# Load scipy CSC sparse matrix from .npz (handles f, i, u dtypes)
# -----------------------------------------------------------------------------
load_scipy_csc_npz <- function(path) {
  td <- tempfile(); dir.create(td)
  unzip(path, exdir = td)
  read_npy <- function(f) {
    con <- file(f, "rb"); on.exit(close(con))
    magic <- readBin(con, "raw", n = 6)
    stopifnot(identical(magic[2:6], charToRaw("NUMPY")))
    ver_major <- as.integer(readBin(con, "raw", n = 1)[[1]])
    invisible(readBin(con, "raw", n = 1))
    hlen <- if (ver_major >= 2) {
      sum(as.integer(readBin(con, "raw", n = 4)) * c(1L, 256L, 65536L, 16777216L))
    } else {
      sum(as.integer(readBin(con, "raw", n = 2)) * c(1L, 256L))
    }
    header <- rawToChar(readBin(con, "raw", n = hlen))
    descr <- regmatches(header, regexpr("'descr':\\s*'[^']+'", header))
    descr <- sub(".*'descr':\\s*'", "", sub("'$", "", descr))
    shape_str <- regmatches(header, regexpr("'shape':\\s*\\([^)]*\\)", header))
    shape_str <- gsub("[^0-9,]", "", shape_str)
    shape <- as.integer(strsplit(shape_str, ",")[[1]])
    shape <- shape[!is.na(shape)]
    if (length(shape) == 0) shape <- 0L
    n <- prod(shape)
    type_char <- substr(descr, 2, 2)
    size <- as.integer(substr(descr, 3, nchar(descr)))
    endian <- if (substr(descr, 1, 1) %in% c("<", "|")) "little" else "big"
    if (type_char == "f") {
      vals <- readBin(con, "double", n = n, size = size, endian = endian)
    } else if (type_char == "i") {
      vals <- readBin(con, "integer", n = n, size = size, endian = endian)
    } else if (type_char == "u") {
      raw_bytes <- readBin(con, "raw", n = n * size)
      if (size == 4L) {
        m <- matrix(as.integer(raw_bytes), nrow = 4)
        vals <- m[1, ] + m[2, ] * 256 + m[3, ] * 65536 + m[4, ] * 16777216
      } else if (size == 8L) {
        m <- matrix(as.integer(raw_bytes), nrow = 8)
        vals <- m[1, ] + m[2, ] * 256 + m[3, ] * 65536 + m[4, ] * 16777216 +
                m[5, ] * 4294967296 + m[6, ] * 1099511627776 +
                m[7, ] * 281474976710656 + m[8, ] * 72057594037927936
      } else stop("unsupported uint size: ", size)
    } else stop("unsupported numpy dtype: ", descr)
    if (length(shape) > 1) array(vals, rev(shape)) else vals
  }
  shape <- read_npy(file.path(td, "shape.npy"))
  data    <- read_npy(file.path(td, "data.npy"))
  indices <- read_npy(file.path(td, "indices.npy"))
  indptr  <- read_npy(file.path(td, "indptr.npy"))
  unlink(td, recursive = TRUE)
  Matrix::sparseMatrix(
    i = as.integer(indices), p = as.integer(indptr),
    x = as.numeric(data), dims = as.integer(shape), index1 = FALSE
  )
}
