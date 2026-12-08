#' Compare matrices via Krzanowski Correlation
#'
#' Calculates covariance matrix correlation via Krzanowski Correlation
#'
#' @param cov.x Single covariance matrix or list of covariance matrices.
#' If single matrix is supplied, it is compared to cov.y.
#' If list is supplied and no cov.y is suplied, all matrices
#' are compared to each other.
#' If cov.y is supplied, all matrices in list are compared to it.
#' @param cov.y First argument is compared to cov.y.
#' Optional if cov.x is a list.
#' @param ret.dim number of retained dimensions in the comparison,
#' default for nxn matrix is n/2-1 (rounded, and at least 1)
#' @param repeat.vector Vector of repeatabilities for correlation correction.
#' @param parallel if TRUE and a list is passed, computations are done in parallel. Some foreach back-end must be registered, like doParallel or doMC.
#' @param ... additional arguments passed to other methods
#' @details
#' \strong{Posterior samples.} \code{cov.x} and \code{cov.y} can also be a
#' posterior sample of covariance matrices: an \code{mcmc_sample} (draws x traits
#' x traits, from \code{\link{BayesianCalculateMatrix}}) or a numeric traits x
#' traits x draws array, as returned by \code{stanimal::fit_draws(fit)$G}. Both
#' layouts give the same numbers, and they can be mixed. Two samples are compared
#' draw by draw and must have the same number of draws. A sample and a single
#' matrix (in either order, the comparison is symmetric) compare every draw with
#' the matrix. A plain list of samples (one per population, same number of draws)
#' is compared draw by draw with the list method. Passing a whole fit
#' (\code{fit_draws(fit)} instead of \code{fit_draws(fit)$G}) is an error.
#' @return If cov.x and cov.y are passed, returns Krzanowski correlation
#'
#' If cov.x is a list and cov.y is passed, same as above, but for all matrices in cov.x.
#'
#' If cov.x and cov.y are samples, a numeric vector with one correlation per draw,
#' of class \code{\link{posterior_comparison}}.
#' If one is a sample and the other a single matrix, a data frame with one row per
#' draw (a \code{.id} column and the correlation).
#' If cov.x is a list of m samples and cov.y is NULL, an m x m x draws array
#' whose slice i is the matrix the list method returns for draw i (comparisons
#' in the lower triangle, zeros above it, and on the diagonal the baseline, or the
#' repeatabilities if repeat.vector is given), with the names of the list as dimnames.
#' If cov.y is a matrix or a sample, a draws x m matrix of the correlation of
#' each population with cov.y (draw i with draw i of a sample), columns named
#' after the list.
#'
#' If only a list is passed to cov.x, a matrix of Krzanowski correlation
#' values.
#' If repeat.vector is passed, comparison matrix is corrected above
#' diagonal and repeatabilities returned in diagonal.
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
#' @rdname KrzCor
#' @references Krzanowski, W. J. (1979). Between-Groups Comparison of Principal
#' Components. Journal of the American Statistical Association, 74(367),
#' 703. doi:10.2307/2286995
#' @author Diogo Melo, Guilherme Garcia
#' @seealso \code{\link{RandomSkewers}},\code{\link{KrzProjection}},\code{\link{MantelCor}}
#' @examples
#' c1 <- RandomMatrix(10, 1, 1, 10)
#' c2 <- RandomMatrix(10, 1, 1, 10)
#' c3 <- RandomMatrix(10, 1, 1, 10)
#' KrzCor(c1, c2)
#'
#' KrzCor(list(c1, c2, c3))
#'\donttest{
#' reps <- unlist(lapply(list(c1, c2, c3), MonteCarloRep, 10, KrzCor, iterations = 10))
#' KrzCor(list(c1, c2, c3), repeat.vector = reps)
#'
#' c4 <- RandomMatrix(10)
#' KrzCor(list(c1, c2, c3), c4)
#' }
#'
#' \dontrun{
#' #Multiple threads can be used with some foreach backend library, like doParallel or doMC
#' library(doParallel)
#' registerDoParallel(cores = 2)
#' KrzCor(list(c1, c2, c3), parallel = TRUE)
#' }
#'
#' # posterior samples: traits x traits x draws arrays, like stanimal::fit_draws(fit)$G
#' G1 <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
#' G2 <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
#' KrzCor(G1, G2)                        # one value per draw
#' KrzCor(list(pop1 = G1, pop2 = G2))    # 2 x 2 x 5 array
#' @keywords matrixcomparison
#' @keywords matrixcorrelation
#' @keywords Krzanowski
KrzCor <- function (cov.x, cov.y, ...) UseMethod("KrzCor")

#' @rdname KrzCor
#' @method KrzCor default
#' @export
KrzCor.default <- function (cov.x, cov.y, ret.dim = NULL, ...) {
  if (missing(cov.y)) cov.y <- NULL
  .check_not_fit(cov.x, "cov.x")
  .check_not_fit(cov.y, "cov.y")
  if (.is_sample(cov.x) || .is_sample(cov.y))
    return(.sample_compare(KrzCor, cov.x, cov.y, ret.dim = ret.dim, ...))
  if (is.null(ret.dim))
    ret.dim <- .default_ret_dim(nrow(cov.x))
  eVec.x <- eigen(cov.x, symmetric = TRUE)$vectors[, seq_len(ret.dim), drop = FALSE]
  eVec.y <- eigen(cov.y, symmetric = TRUE)$vectors[, seq_len(ret.dim), drop = FALSE]
  c("krz" = .krz_from_vectors(eVec.x, eVec.y))
}

# Default number of retained dimensions: n/2 - 1 rounded, but at least 1
# (the plain rule gives 0 for 2 and 3 traits).
.default_ret_dim <- function(n) max(1, round(n/2 - 1))

# Krzanowski correlation from matrices of retained eigenvectors (one per column).
.krz_from_vectors <- function(vec.x, vec.y)
  sum(crossprod(vec.x, vec.y)^2)/ncol(vec.x)

# First ret.dim eigenvectors of every matrix in a list, computed once.
.eigenvector_list <- function(matrices, ret.dim) {
  lapply(matrices, function(m) {
    if (is.null(ret.dim)) ret.dim <- .default_ret_dim(nrow(m))
    eigen(m, symmetric = TRUE)$vectors[, seq_len(ret.dim), drop = FALSE]
  })
}

#' @rdname KrzCor
#' @method KrzCor list
#' @export
KrzCor.list <- function (cov.x, cov.y = NULL,
                         ret.dim = NULL, repeat.vector = NULL,
                         parallel = FALSE, baseline = TRUE, ...) {
  .check_not_fit(cov.x, "cov.x")
  .check_not_fit(cov.y, "cov.y")
  if (.is_sample_list(cov.x)) {
    # one list comparison per draw; the eigenvectors of every matrix of every draw are needed anyway
    return(.sample_list_compare(cov.x, cov.y, parallel = parallel,
                                within = if (isTRUE(baseline) && is.null(repeat.vector)) function(s)
                                  KrzCor(s, .rotate_sample(s), ret.dim = ret.dim, baseline = FALSE),
                                per.draw = function(m, y)
                                  KrzCor.list(m, y, ret.dim = ret.dim, repeat.vector = repeat.vector)))
  }
  krz <- function(x, y) c("krz" = .krz_from_vectors(x, y), NA)
  if (is.null (cov.y)) {
    # eigenvectors are computed once per matrix, not once per pair
    output <- ComparisonMap(.eigenvector_list(cov.x, ret.dim), krz,
                            repeat.vector = repeat.vector,
                            parallel = parallel)
    output <- output[[1]]
  } else{
    .check_same_dim(cov.x, cov.y)
    output <- SingleComparisonMap(.eigenvector_list(cov.x, ret.dim),
                                  .eigenvector_list(list(cov.y), ret.dim)[[1]],
                                  krz, parallel = parallel, check.dim = FALSE)
    output <- output[,-length(output)]
  }
  return(output)
}

#' @rdname KrzCor
#' @method KrzCor mcmc_sample
#' @export
KrzCor.mcmc_sample <- function (cov.x, cov.y, ret.dim = NULL, parallel = FALSE, baseline = TRUE, ...)
{
  if (missing(cov.y) || is.null(cov.y))
    stop("`cov.x` is a sample of matrices: supply `cov.y` (a matrix, or a sample with the same number of draws).",
         call. = FALSE)
  .check_not_fit(cov.y, "cov.y")
  if (.is_sample(cov.y)) cov.y <- .as_mcmc_sample(cov.y, "cov.y")
  if (inherits(cov.y, "mcmc_sample")) {
    n <- dim(cov.x)[1]
    if(dim(cov.y)[1] != n) stop("samples must be of same size")
    output <- .evq_lapply(seq_len(n), function(i) KrzCor(cov.x[i,,],
                                                         cov.y[i,,],
                                                         ret.dim = ret.dim)[["krz"]],
                          parallel = parallel)
    output <- as.numeric(unlist(output))
    if (isTRUE(baseline))
      output <- .with_baseline(output, cov.x, cov.y, function(a, b)
        KrzCor(a, b, ret.dim = ret.dim, parallel = parallel, baseline = FALSE), "KrzCor")
  } else{
    output <- SingleComparisonMap(.mcmc_to_list(cov.x), cov.y,
                                  function(x, y) KrzCor(x, y, ret.dim),
                                  parallel = parallel)
  }
  return(output)
}

# The samples of an mcmc_sample array as a list of matrices named "1", "2", ...
# (like plyr::alply(x, 1) did).
.mcmc_to_list <- function(x, f = identity) {
  out <- lapply(seq_len(dim(x)[1]), function(i) f(x[i,,]))
  names(out) <- as.character(seq_along(out))
  out
}
