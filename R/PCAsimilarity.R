#' Compare matrices using PCA similarity factor
#'
#' @param cov.x Single covariance matrix or list of covariance matrices.
#' If cov.x is a single matrix, it is compared to cov.y.
#' If cov.x is a list and no cov.y is supplied, all matrices
#' are compared to each other.
#' If cov.x is a list and cov.y is supplied, all matrices in cov.x are compared to cov.y.
#' @param ... additional arguments passed to other methods
#' @param cov.y First argument is compared to cov.y.
#' @param ret.dim number of retained dimensions in the comparison. Defaults to all.
#' @param repeat.vector Vector of repeatabilities for correlation correction.
#' @param parallel if TRUE computations are done in parallel. Some foreach back-end must be registered, like doParallel or doMC.
#' @details
#' \strong{Posterior samples.} \code{cov.x} and \code{cov.y} can also be a
#' posterior sample of covariance matrices: an \code{mcmc_sample} (draws x traits
#' x traits) or a numeric traits x traits x draws array, as returned by
#' \code{stanimal::fit_draws(fit)$G}. Both layouts give the same numbers and can
#' be mixed. Two samples are compared draw by draw and must have the same number
#' of draws. A sample and a single matrix (in either order) compare every draw
#' with the matrix. A plain list of samples (one per population) is compared draw
#' by draw with the list method. Passing a whole fit instead of one of its
#' matrix samples is an error.
#' @return Ratio of projected variance to total variance
#'
#' For two samples, a numeric vector with one value per draw, of class
#' \code{\link{posterior_comparison}}. For a sample and
#' a single matrix, a data frame with one row per draw. For a list of m samples
#' and no cov.y, an m x m x draws array of the comparison matrices of the list
#' method (comparisons in the lower triangle, repeatabilities on the diagonal
#' if repeat.vector is given), with the list names as dimnames. For a list of
#' samples and a matrix or sample cov.y, a draws x m matrix, columns named
#' after the list.
#' @references Singhal, A. and Seborg, D. E. (2005), Clustering multivariate time-series data. J. Chemometrics, 19: 427-438. doi: 10.1002/cem.945
#' @author Edgar Zanella Alvarenga
#' @seealso \code{\link{KrzProjection}},\code{\link{KrzCor}},\code{\link{RandomSkewers}},\code{\link{MantelCor}}
#' @rdname PCAsimilarity
#' @param baseline Only used when both arguments are posterior samples. If TRUE (the default) the
#' same comparison is also done within each sample, every draw against another draw of its own
#' sample, and the result is a \code{\link{posterior_comparison}} that holds this baseline. If FALSE
#' a plain numeric vector is returned. For a list of samples the baseline of each sample fills the diagonal of every
#' comparison matrix, unless \code{repeat.vector} is given.
#' @section Reading the posterior of a comparison:
#' Each draw of a posterior carries estimation error, so the similarity between two draws is lower than
#' the similarity between the matrices they estimate. Two samples from the same posterior do not give 1.
#' For two samples the result therefore includes a baseline: the same comparison within each sample,
#' every draw against another draw of its own sample, which shows the values expected when the two
#' matrices are the same. Printing the result shows the between-sample values, the two baselines and
#' their difference, see \code{\link{posterior_comparison}}. A sample compared with a single matrix
#' has no baseline.
#' @export
#' @examples
#' c1 <- RandomMatrix(10)
#' c2 <- RandomMatrix(10)
#' PCAsimilarity(c1, c2)
#'
#' m.list <- RandomMatrix(10, 3)
#' PCAsimilarity(m.list)
#'
#' PCAsimilarity(m.list, c1)
#'
#' # posterior samples: traits x traits x draws arrays, like stanimal::fit_draws(fit)$G
#' G1 <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
#' G2 <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
#' PCAsimilarity(G1, G2)
#' PCAsimilarity(list(pop1 = G1, pop2 = G2))
#' @keywords matrixcomparison
#' @keywords matrixcorrelation
#' @keywords Krzanowski
#' @keywords PCA

PCAsimilarity <- function(cov.x, cov.y, ...) UseMethod("PCAsimilarity")

#' @rdname PCAsimilarity
#' @method PCAsimilarity default
#' @export
PCAsimilarity.default <- function(cov.x, cov.y, ret.dim = NULL, ...) {
  if (missing(cov.y)) cov.y <- NULL
  .check_not_fit(cov.x, "cov.x")
  .check_not_fit(cov.y, "cov.y")
  if (.is_sample(cov.x) || .is_sample(cov.y))
    return(.sample_compare(PCAsimilarity, cov.x, cov.y, ret.dim = ret.dim, ...))
  if (is.null(ret.dim))
    ret.dim <- nrow(cov.x)
  c(PCAsimilarity = .pca_sim_from_eigen(.eigen_trimmed(cov.x, ret.dim),
                                        .eigen_trimmed(cov.y, ret.dim)))
}

# Eigenvalues and eigenvectors of the first ret.dim components.
.eigen_trimmed <- function(m, ret.dim) {
  eg <- eigen(m, symmetric = TRUE)
  keep <- seq_len(ret.dim)
  list(values = eg$values[keep], vectors = eg$vectors[, keep, drop = FALSE])
}

.pca_sim_from_eigen <- function(eg.x, eg.y)
  sum((eg.x$values %o% eg.y$values) * crossprod(eg.x$vectors, eg.y$vectors)^2) /
    sum(eg.x$values * eg.y$values)

#' @rdname PCAsimilarity
#' @method PCAsimilarity list
#' @export
PCAsimilarity.list <- function (cov.x, cov.y = NULL, ...,
                         repeat.vector = NULL, parallel = FALSE, baseline = TRUE) {
  .check_not_fit(cov.x, "cov.x")
  .check_not_fit(cov.y, "cov.y")
  ret.dim <- list(...)[["ret.dim"]]
  if (.is_sample_list(cov.x)) {
    return(.sample_list_compare(cov.x, cov.y, parallel = parallel,
                                within = if (isTRUE(baseline) && is.null(repeat.vector)) function(s)
                                  PCAsimilarity(s, .rotate_sample(s), ret.dim = ret.dim, baseline = FALSE),
                                per.draw = function(m, y)
                                  PCAsimilarity.list(m, y, ret.dim = ret.dim,
                                                     repeat.vector = repeat.vector)))
  }
  # eigen decompositions are computed once per matrix, not once per pair
  eigen.list <- function(matrices)
    lapply(matrices, function(m)
      .eigen_trimmed(m, if (is.null(ret.dim)) nrow(m) else ret.dim))
  pca.sim <- function(x, y) c(PCAsimilarity = .pca_sim_from_eigen(x, y), NA)
  if (is.null (cov.y)) {
    output <- ComparisonMap(eigen.list(cov.x), pca.sim,
                         repeat.vector = repeat.vector,
                         parallel = parallel)
    output <- output[[1]]
  } else{
    .check_same_dim(cov.x, cov.y)
    output <- SingleComparisonMap(eigen.list(cov.x), eigen.list(list(cov.y))[[1]],
                                  pca.sim, parallel = parallel, check.dim = FALSE)
    output <- output[,-length(output)]
  }
  return(output)
}

#' @rdname PCAsimilarity
#' @method PCAsimilarity mcmc_sample
#' @export
PCAsimilarity.mcmc_sample <- function (cov.x, cov.y, ..., parallel = FALSE, baseline = TRUE)
{
  if (missing(cov.y) || is.null(cov.y))
    stop("`cov.x` is a sample of matrices: supply `cov.y` (a matrix, or a sample with the same number of draws).",
         call. = FALSE)
  .check_not_fit(cov.y, "cov.y")
  if (.is_sample(cov.y)) cov.y <- .as_mcmc_sample(cov.y, "cov.y")
  if (inherits(cov.y, "mcmc_sample")) {
    n <- dim(cov.x)[1]
    if(dim(cov.y)[1] != n) stop("samples must be of same size")
    output <- .evq_lapply(seq_len(n), function(i) PCAsimilarity(cov.x[i,,],
                                                                cov.y[i,,], ...)[["PCAsimilarity"]],
                          parallel = parallel)
    output <- as.numeric(unlist(output))
    if (isTRUE(baseline))
      output <- .with_baseline(output, cov.x, cov.y, function(a, b)
        PCAsimilarity(a, b, ..., parallel = parallel, baseline = FALSE), "PCAsimilarity")
  } else{
    output <- SingleComparisonMap(.mcmc_to_list(cov.x), cov.y,
                                  function(x, y) PCAsimilarity(x, y, ...),
                                  parallel = parallel)
  }
  return(output)
}
