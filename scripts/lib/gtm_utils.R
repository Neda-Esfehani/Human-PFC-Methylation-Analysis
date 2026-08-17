suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(yaml)
})

`%||%` <- function(value, fallback) {
  if (is.null(value)) fallback else value
}

# Shared cell-type colors used for consistent result tables and downstream use.
CELL_TYPE_DISPLAY_ORDER <- c("Exc", "Inh", "Oligo", "Astro", "Micro")
CELL_TYPE_PALETTE <- c(
  Exc = "#4C72B0",
  Inh = "#DD8452",
  Oligo = "#55A868",
  Astro = "#C44E52",
  Micro = "#8172B3"
)

read_pipeline_config <- function(path) {
  config <- yaml::read_yaml(path)
  required <- c(
    "project", "reference", "training", "external_validation",
    "validation", "bulk", "developmental_proportions", "reconstruction",
    "mdd", "hormone"
  )
  missing <- setdiff(required, names(config))
  if (length(missing)) stop("Missing configuration sections: ", paste(missing, collapse = ", "))
  config
}

result_path <- function(config, ...) {
  file.path(config$project$results_dir, ...)
}

ensure_dir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  normalizePath(path, mustWork = TRUE)
}

message_time <- function(format, ...) {
  text <- if (length(list(...))) sprintf(format, ...) else format
  message(sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), text))
}

parse_config_argument <- function(description) {
  suppressPackageStartupMessages(library(optparse))
  parser <- OptionParser(
    description = description,
    option_list = list(make_option("--config", type = "character"))
  )
  arguments <- parse_args(parser)
  if (is.null(arguments$config)) stop("--config is required")
  arguments$config
}

stratified_folds <- function(cell_types, n_folds, seed) {
  set.seed(seed)
  assignments <- integer(length(cell_types))
  for (cell_type in sort(unique(as.character(cell_types)))) {
    positions <- which(cell_types == cell_type)
    shuffled <- sample(positions)
    assignments[shuffled] <- ((seq_along(shuffled) - 1L) %% n_folds) + 1L
  }
  assignments
}

sample_mixture_counts <- function(
    counts, cell_types, n_mixtures, cells_per_mixture, dirichlet_alpha,
    minimum_per_type, seed
) {
  set.seed(seed)
  levels <- sort(unique(as.character(cell_types)))
  pools <- lapply(levels, function(level) which(cell_types == level))
  names(pools) <- levels
  mixture_counts <- matrix(0, nrow(counts), n_mixtures)
  proportions <- matrix(
    0, n_mixtures, length(levels),
    dimnames = list(paste0("mixture_", seq_len(n_mixtures)), levels)
  )
  sample_weights <- matrix(0L, nrow = ncol(counts), ncol = n_mixtures)

  for (mixture in seq_len(n_mixtures)) {
    gamma <- rgamma(length(levels), shape = dirichlet_alpha)
    target <- gamma / sum(gamma)
    number <- pmax(minimum_per_type, as.integer(round(target * cells_per_mixture)))
    while (sum(number) > cells_per_mixture) {
      eligible <- which(number > minimum_per_type)
      if (!length(eligible)) stop("minimum_per_type exceeds mixture size")
      index <- eligible[which.max(number[eligible] - target[eligible] * cells_per_mixture)]
      number[index] <- number[index] - 1L
    }
    while (sum(number) < cells_per_mixture) {
      index <- which.max(target - number / sum(number))
      number[index] <- number[index] + 1L
    }
    names(number) <- levels
    proportions[mixture, ] <- number / sum(number)

    weights <- integer(ncol(counts))
    for (level in levels) {
      selected <- sample(pools[[level]], number[[level]], replace = TRUE)
      weights <- weights + tabulate(selected, nbins = ncol(counts))
    }
    sample_weights[, mixture] <- weights
    mixture_counts[, mixture] <- as.numeric(counts %*% weights)
  }
  rownames(mixture_counts) <- rownames(counts)
  colnames(mixture_counts) <- rownames(proportions)
  list(counts = mixture_counts, proportions = proportions, weights = sample_weights)
}

aggregate_topics <- function(theta_matrix, topic_names) {
  base_names <- sub("_t[0-9]+$", "", topic_names)
  cell_types <- sort(unique(base_names))
  output <- vapply(cell_types, function(cell_type) {
    rowSums(theta_matrix[, base_names == cell_type, drop = FALSE])
  }, numeric(nrow(theta_matrix)))
  output <- as.matrix(output)
  rownames(output) <- rownames(theta_matrix)
  output / pmax(rowSums(output), 1e-15)
}

expand_guided_topics <- function(experiment, topics_per_cell_type) {
  if (topics_per_cell_type <= 1L) return(experiment)
  original <- alphaPrior(experiment)
  original_topics <- ncol(original)
  expanded <- original[, rep(seq_len(original_topics), each = topics_per_cell_type)]
  rownames(expanded) <- rownames(original)
  colnames(expanded) <- paste0(
    rep(colnames(original), each = topics_per_cell_type),
    "_t", rep(seq_len(topics_per_cell_type), original_topics)
  )
  expanded[expanded == 0] <- 0.01
  alphaPrior(experiment) <- expanded
  total_topics <- ncol(expanded)
  betaPrior(experiment) <- matrix(0.001, nrow(experiment), total_topics)
  ndk(experiment) <- matrix(0, ncol(experiment), total_topics)
  nwk(experiment) <- matrix(0, nrow(experiment), total_topics)
  theta(experiment) <- matrix(0, ncol(experiment), total_topics)
  phi(experiment) <- matrix(0, nrow(experiment), total_topics)
  experiment
}

fit_guided_gtm <- function(counts_matrix, cells, features, config, verbose = FALSE) {
  suppressPackageStartupMessages({
    library(SpaTM)
    library(SingleCellExperiment)
    library(S4Vectors)
  })
  cell_type_levels <- sort(unique(as.character(cells$cell_type)))
  labels <- factor(as.character(cells$cell_type), levels = cell_type_levels)
  sce <- SingleCellExperiment(
    assays = list(counts = counts_matrix),
    colData = DataFrame(cell_type = labels),
    rowData = DataFrame(feature_id = features$feature_id)
  )
  experiment <- SingleCellTopicExperiment(
    sce, guided = TRUE, labels = "cell_type",
    balanced = isTRUE(config$training$balanced_guidance), verbal = verbose
  )
  experiment <- expand_guided_topics(
    experiment, as.integer(config$training$topics_per_cell_type)
  )
  experiment <- GTM(
    experiment,
    K = ncol(alphaPrior(experiment)),
    D = ncol(experiment),
    num_threads = as.integer(config$training$threads),
    maxiter = as.integer(config$training$max_iterations),
    burnin = as.integer(config$training$burnin),
    thresh = as.numeric(config$training$convergence_threshold),
    rand_gamma = isTRUE(config$training$random_gamma),
    zero_gamma = isTRUE(config$training$zero_gamma),
    verbal = verbose
  )
  experiment <- buildPhi(experiment)
  buildTheta(experiment)
}

infer_topic_proportions <- function(counts_matrix, phi_matrix, config, verbose = FALSE) {
  suppressPackageStartupMessages({
    library(SpaTM)
    library(SingleCellExperiment)
    library(S4Vectors)
  })
  sce <- SingleCellExperiment(
    assays = list(counts = counts_matrix),
    colData = DataFrame(sample_id = colnames(counts_matrix)),
    rowData = DataFrame(feature_id = rownames(counts_matrix))
  )
  experiment <- SingleCellTopicExperiment(
    sce, guided = FALSE, K = ncol(phi_matrix), verbal = FALSE
  )
  experiment <- inferTopics(
    experiment,
    phi = phi_matrix,
    num_threads = as.integer(config$training$threads),
    maxiter = as.integer(config$validation$inference_iterations),
    burnin = as.integer(config$training$burnin),
    verbal = verbose
  )
  experiment <- buildTheta(experiment)
  raw_theta <- theta(experiment)
  colnames(raw_theta) <- colnames(phi_matrix)
  aggregate_topics(raw_theta, colnames(phi_matrix))
}

load_scipy_csc_npz <- function(path) {
  temporary <- tempfile()
  dir.create(temporary)
  on.exit(unlink(temporary, recursive = TRUE), add = TRUE)
  unzip(path, exdir = temporary)

  read_npy <- function(file_path) {
    connection <- file(file_path, "rb")
    on.exit(close(connection), add = TRUE)
    magic <- readBin(connection, "raw", n = 6)
    stopifnot(identical(magic[2:6], charToRaw("NUMPY")))
    major <- as.integer(readBin(connection, "raw", n = 1)[[1]])
    invisible(readBin(connection, "raw", n = 1))
    header_length <- if (major >= 2) {
      sum(as.integer(readBin(connection, "raw", n = 4)) * c(1, 256, 65536, 16777216))
    } else {
      sum(as.integer(readBin(connection, "raw", n = 2)) * c(1, 256))
    }
    header <- rawToChar(readBin(connection, "raw", n = header_length))
    descriptor <- regmatches(header, regexpr("'descr':\\s*'[^']+'", header))
    descriptor <- sub(".*'descr':\\s*'", "", sub("'$", "", descriptor))
    shape_text <- regmatches(header, regexpr("'shape':\\s*\\([^)]*\\)", header))
    shape <- as.integer(strsplit(gsub("[^0-9,]", "", shape_text), ",")[[1]])
    shape <- shape[!is.na(shape)]
    count <- prod(shape)
    kind <- substr(descriptor, 2, 2)
    size <- as.integer(substr(descriptor, 3, nchar(descriptor)))
    endian <- if (substr(descriptor, 1, 1) %in% c("<", "|")) "little" else "big"
    values <- if (kind == "f") {
      readBin(connection, "double", n = count, size = size, endian = endian)
    } else if (kind == "i") {
      readBin(connection, "integer", n = count, size = size, endian = endian)
    } else if (kind == "u" && size == 4L) {
      bytes <- matrix(as.integer(readBin(connection, "raw", n = count * size)), nrow = 4)
      bytes[1, ] + 256 * bytes[2, ] + 65536 * bytes[3, ] + 16777216 * bytes[4, ]
    } else {
      stop("Unsupported NumPy dtype: ", descriptor)
    }
    if (length(shape) > 1) array(values, rev(shape)) else values
  }

  shape <- read_npy(file.path(temporary, "shape.npy"))
  data <- read_npy(file.path(temporary, "data.npy"))
  indices <- read_npy(file.path(temporary, "indices.npy"))
  indptr <- read_npy(file.path(temporary, "indptr.npy"))
  sparseMatrix(
    i = as.integer(indices), p = as.integer(indptr), x = as.numeric(data),
    dims = as.integer(shape), index1 = FALSE
  )
}

infer_gex <- function(experiment, phi_matrix, alpha, threads, iterations) {
  SpaTM:::infer_gex_cpp(
    counts(experiment),
    celltypes = experiment$int_cell,
    genes = rowData(experiment)$gene_ints,
    alpha = alpha,
    ncol(phi_matrix),
    ncol(experiment),
    nrow(experiment),
    ndk(experiment),
    phi_matrix,
    threads,
    iterations,
    FALSE
  )
}

reconstruct_infergex_sample <- function(
    raw_result, bulk_counts, feature_names, topic_names, theta_floor = 1e-15
) {
  gamma <- as.matrix(raw_result$cell_gamma)
  assignment <- as.matrix(raw_result$cell_mtx)
  if (nrow(gamma) != nrow(assignment)) stop("inferGEx gamma and assignment rows differ")
  feature_index <- as.integer(assignment[, 3])
  if (min(feature_index, na.rm = TRUE) == 0L) feature_index <- feature_index + 1L
  if (any(feature_index < 1L | feature_index > length(feature_names))) {
    stop("inferGEx returned out-of-range feature indices")
  }
  contribution <- matrix(
    0, length(feature_names), length(topic_names),
    dimnames = list(feature_names, topic_names)
  )
  values <- bulk_counts[feature_index]
  values[!is.finite(values)] <- 0
  for (row in seq_len(nrow(assignment))) {
    feature <- feature_index[row]
    contribution[feature, ] <- contribution[feature, ] + gamma[row, ] * values[row]
  }
  topic_signal <- colSums(contribution)
  theta_hat <- topic_signal / pmax(sum(topic_signal), 1e-15)
  profile <- matrix(
    NA_real_, nrow(contribution), ncol(contribution), dimnames = dimnames(contribution)
  )
  valid <- is.finite(theta_hat) & theta_hat > theta_floor
  profile[, valid] <- sweep(contribution[, valid, drop = FALSE], 2, theta_hat[valid], "/")
  normalized <- sweep(profile, 2, pmax(colSums(profile, na.rm = TRUE), 1e-15), "/")
  list(
    contribution = contribution,
    theta = theta_hat,
    profile = profile,
    profile_normalized = normalized
  )
}
