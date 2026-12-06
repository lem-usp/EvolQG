#' Generic Comparison Map functions for creating parallel list methods
#' Internal functions for making eficient comparisons.
#' @param matrix.list list of matrices being compared
#' @param MatrixCompFunc Function used to compare pair of matrices, must output a vector: comparisons and probabilities
#' @param ... Aditional arguments to MatrixCompFunc
#' @param repeat.vector Vector of repeatabilities for correlation correction.
#' @param parallel if TRUE computations are done in parallel. Some foreach backend must be registered, like doParallel or doMC.
#' @return Matrix of comparisons, matrix of probabilities.
#' @details Unnamed lists get the names 1, 2, ...; empty names are filled
#' with their position and duplicated names are made unique with
#' \code{\link{make.unique}}. A list with a single matrix returns 1x1 matrices.
#' @author Diogo Melo
#' @seealso \code{\link{MantelCor}}, \code{\link{KrzCor}},\code{\link{RandomSkewers}}
ComparisonMap <- function (matrix.list, MatrixCompFunc, ..., repeat.vector = NULL, parallel = FALSE){
  n.matrix <- length(matrix.list)
  if (n.matrix < 1) stop("matrix.list must contain at least one matrix")
  matrix.names <- .fix_names(names(matrix.list), n.matrix)
  names(matrix.list) <- matrix.names
  pair.values <- .pairwise_values(matrix.list, MatrixCompFunc, ..., parallel = parallel)
  values <- do.call(rbind, lapply(pair.values$values, function(v) v[1:2]))
  probabilities <- array (0, c(n.matrix, n.matrix))
  correlations <- probabilities
  if (n.matrix > 1) {
    correlations[pair.values$pairs] <- values[, 1]
    probabilities[pair.values$pairs] <- values[, 2]
  }
  .assemble_comparison(correlations, probabilities, matrix.names, repeat.vector)
}

# Names for a list of matrices: NULL becomes 1, 2, ..., empty names are filled
# with their position, and duplicates are made unique.
.fix_names <- function(nms, n) {
  if (is.null(nms)) nms <- rep("", n)
  nms <- as.character(nms)
  empty <- is.na(nms) | nms == ""
  nms[empty] <- seq_len(n)[empty]
  make.unique(nms, sep = ".")
}

# Applies f(matrix.list[[j]], matrix.list[[i]]) to every pair i < j, one
# reference matrix i at a time (so random numbers are drawn in the same order
# as in earlier versions), and returns the list of
# results with the row/column indices (i, j) of each pair. Only the pairs are
# distributed to the parallel workers.
.pairwise_values <- function(matrix.list, f, ..., parallel = FALSE) {
  n.matrix <- length(matrix.list)
  pairs <- which(upper.tri(matrix(0, n.matrix, n.matrix)), arr.ind = TRUE)
  pairs <- pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]
  dots <- list(...)
  one.pair <- function(p) {
    do.call(f, c(list(matrix.list[[pairs[p, 2]]], matrix.list[[pairs[p, 1]]]), dots))
  }
  values <- .evq_lapply(seq_len(nrow(pairs)), one.pair, parallel = parallel)
  list(pairs = pairs, values = values)
}

# Repeatability correction and final layout of ComparisonMap. `correlations`
# and `probabilities` hold the comparisons in their upper triangles.
.assemble_comparison <- function(correlations, probabilities, matrix.names,
                                 repeat.vector = NULL) {
  if (!is.null (repeat.vector)) {
    repeat.matrix <- sqrt(outer(repeat.vector, repeat.vector))
    correlations[lower.tri(correlations)] <- t(correlations/repeat.matrix)[lower.tri(correlations)]
    diag (correlations) <- repeat.vector
  }
  rownames (correlations) <- matrix.names
  colnames (correlations) <- matrix.names
  dimnames (probabilities) <- dimnames (correlations)
  list ('correlations' = t(correlations), 'probabilities' = t(probabilities))
}

# Posterior samples in the comparison functions ---------------------------------
# Private helpers for KrzCor, MantelCor, MatrixCor, PCAsimilarity and
# RandomSkewers. The .default methods use .sample_compare() to send a sample
# (of either layout) to the .mcmc_sample method, and the .list methods use
# .sample_list_compare() for a plain list of samples.

# Redirects a comparison with a sample in either position to the .mcmc_sample
# method of `generic`. A single matrix first and a sample second is the same
# comparison with the arguments swapped (all of these comparisons are symmetric).
.sample_compare <- function(generic, x, y, ..., args = c("cov.x", "cov.y")) {
  .check_not_fit(x, args[1])
  .check_not_fit(y, args[2])
  if (is.null(y))
    stop("`", args[1], "` is a sample of matrices: supply `", args[2],
         "` (a matrix, or a sample with the same number of draws).", call. = FALSE)
  if (.is_sample(x)) {
    x <- .as_mcmc_sample(x, args[1])
    if (.is_sample(y)) y <- .as_mcmc_sample(y, args[2])
    return(generic(x, y, ...))
  }
  if (!is.matrix(x))
    stop("`", args[1], "` must be a matrix or a sample of matrices.", call. = FALSE)
  generic(.as_mcmc_sample(y, args[2]), x, ...)
}

# Evaluates `expr`, passing on each distinct warning only once, so a warning
# raised for every draw reaches the user a single time.
.warn_once <- function(expr) {
  seen <- character(0)
  withCallingHandlers(expr, warning = function(w) {
    msg <- conditionMessage(w)
    if (!msg %in% seen) {
      seen <<- c(seen, msg)
      return(invisible(NULL))
    }
    invokeRestart("muffleWarning")
  })
}

# A plain list of samples (one per population) compared draw by draw with the
# list method of a comparison function.
#   cov.x: list of m samples, same number of draws n.
#   cov.y: NULL, a matrix or a sample of n draws.
#   per.draw(matrices, y): the list method for one draw (`y` is NULL, a matrix).
#   f: applied to every matrix first (cov2cor for the correlation methods).
# Returns an m x m x n array of the comparison matrices (with cov.y = NULL),
# the lower triangle of each holding the comparisons as in the list method,
# or an n x m matrix (draws in rows, populations in columns) when cov.y is given.
#   within(sample): the comparison of a sample with its own draws in another
#     order, one value per draw. If given (and cov.y is NULL) it fills the
#     diagonal of every comparison matrix, as a baseline for the lower triangle.
.sample_list_compare <- function(cov.x, cov.y, per.draw, f = identity, parallel = FALSE,
                                 args = c("cov.x", "cov.y"), within = NULL) {
  .check_not_fit(cov.y, args[2])
  .warn_once(.sample_list_compare_(cov.x, cov.y, per.draw, f, parallel, args, within))
}

.sample_list_compare_ <- function(cov.x, cov.y, per.draw, f, parallel, args, within = NULL) {
  by.draw <- .sample_list_by_draw(cov.x, f)
  n <- length(by.draw)
  pops <- .fix_names(names(cov.x), length(cov.x))
  if (is.null(cov.y)) {
    y.draws <- NULL
  } else if (.is_sample(cov.y)) {
    y.draws <- .sample_list(cov.y, f, arg = args[2])
    if (length(y.draws) != n)
      stop("`", args[1], "` and `", args[2], "` must have the same number of draws (",
           n, " and ", length(y.draws), "): they are compared draw by draw.", call. = FALSE)
  } else if (is.matrix(cov.y)) {
    cov.y <- f(cov.y)
    y.draws <- rep(list(cov.y), n)
  } else {
    stop("`", args[2], "` must be NULL, a matrix or a sample of matrices.", call. = FALSE)
  }
  one.draw <- function(i) {
    m <- by.draw[[i]]
    names(m) <- pops
    per.draw(m, if (is.null(y.draws)) NULL else y.draws[[i]])
  }
  results <- .evq_lapply(seq_len(n), one.draw, parallel = parallel)
  if (is.null(cov.y)) {
    mats <- lapply(results, function(r) if (is.list(r) && !is.data.frame(r)) r[[1]] else r)
    out <- array(unlist(mats, use.names = FALSE), c(length(pops), length(pops), n),
                 dimnames = list(pops, pops, NULL))
    if (!is.null(within) && n > 1L)
      for (j in seq_along(pops)) out[j, j, ] <- as.numeric(within(cov.x[[j]]))
    return(out)
  }
  out <- do.call(rbind, lapply(results, function(r) r[[2]]))
  dimnames(out) <- list(NULL, pops)
  out
}
