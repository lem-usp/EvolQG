#' Matrix distance
#' 
#' Calculates Distances between covariance matrices.
#' 
#' @param cov.x Single covariance matrix or list of covariance matrices.
#' If single matrix is supplied, it is compared to cov.y.
#' If list is supplied and no cov.y is supplied, all matrices
#' are compared.
#' If cov.y is supplied, all matrices in list are compared to it.
#' @param cov.y First argument is compared to cov.y.
#' Optional if cov.x is a list.
#' @param distance distance function for use in calculation. Currently supports "Riemann" and "Overlap".
#' @param ... additional arguments passed to other methods
#' @param parallel if TRUE and a list is passed, computations are done in parallel. Some foreach back-end must be registered, like doParallel or doMC.
#' For posterior samples the draws are distributed.
#' @return
#' If cov.x and cov.y are passed, returns distance between them.
#'
#' Posterior samples (a traits x traits x draws array from \code{stanimal::fit_draws()}, or an
#' \code{mcmc_sample}) give one distance per draw, as a numeric vector. Two samples are paired
#' draw by draw and need the same number of draws, a sample and a single matrix reuse the matrix
#' for every draw. For \code{"OverlapDist"} the random vectors are drawn once and shared by all
#' draws, so differences between draws come from the matrices. The result then depends on the RNG
#' state only through that single set of vectors (use \code{set.seed()} for reproducibility).
#'
#' For a plain list of samples (one per population, same number of draws) the list method is run
#' once per draw and a list with one element per draw is returned, each element being what the list
#' method returns for that draw (a matrix of distances, or a data frame if \code{cov.y} is given).
#'
#' If is a list cov.x and cov.y are passed, same as above, but for all matrices in cov.x.
#'
#' If only a list is passed to cov.x, a matrix of Distances is returned
#' @section Reading the posterior of a distance:
#' Each draw of a posterior carries estimation error, so the distance between two draws is larger than
#' the distance between the matrices they estimate. Two samples from the same posterior do not give 0.
#' For two samples the result therefore includes a baseline: the same comparison within each sample,
#' every draw against another draw of its own sample, which shows the values expected when the two
#' matrices are the same. Printing the result shows the between-sample values, the two baselines and
#' their difference, see \code{\link{posterior_comparison}}. A sample compared with a single matrix
#' has no baseline. Pass \code{baseline = FALSE} to skip it and get a plain numeric vector.
#' @export
#' @rdname MatrixDistance
#' @author Diogo Melo
#' @seealso \code{\link{RiemannDist}},\code{\link{OverlapDist}}
#' @examples
#' c1 <- RandomMatrix(10)
#' c2 <- RandomMatrix(10)
#' c3 <- RandomMatrix(10)
#' MatrixDistance(c1, c2, "OverlapDist")
#' MatrixDistance(c1, c2, "RiemannDist")
#'
#' # Compare multiple matrices
#' MatrixDistance(list(c1, c2, c3), distance = "OverlapDist")
#' 
#' # Compare multiple matrices to a target matrix
#' c4 <- RandomMatrix(10)
#' MatrixDistance(list(c1, c2, c3), c4)
#'
#' # posterior samples: traits x traits x draws arrays, as from stanimal::fit_draws(fit)$G
#' sims <- array(replicate(20, RandomMatrix(5, 1, 1, 5)), c(5, 5, 20))
#' sims2 <- array(replicate(20, RandomMatrix(5, 1, 1, 5)), c(5, 5, 20))
#' MatrixDistance(sims, sims2, "RiemannDist")
#' MatrixDistance(sims, c1[1:5, 1:5], "OverlapDist", iterations = 1000)
#' 
#' @keywords matrixcomparison
#' @keywords matrixDistance
MatrixDistance <- function(cov.x, cov.y, distance, ...) 
  UseMethod("MatrixDistance")

#' @rdname MatrixDistance
#' @method MatrixDistance default
#' @export
MatrixDistance.default <- function (cov.x, cov.y, distance = c('OverlapDist', 'RiemannDist'), ...) {
  distance <- match.arg(distance)
  .check_not_fit(cov.x, "cov.x")
  if (!missing(cov.y)) .check_not_fit(cov.y, "cov.y")
  if (.is_sample(cov.x) || (!missing(cov.y) && .is_sample(cov.y)))
    return(.distance_sample(cov.x, cov.y, distance, ...))
  distance <- match.fun(distance)
  output <- distance(cov.x, cov.y, ...)
  return(output)
}

#' @rdname MatrixDistance
#' @method MatrixDistance list
#' @export
MatrixDistance.list <- function (cov.x, cov.y = NULL, distance = c('OverlapDist', 'RiemannDist'), ...,  parallel = FALSE)
{
  .check_not_fit(cov.x, "cov.x")
  .check_not_fit(cov.y, "cov.y")
  distance <- match.arg(distance)
  if (.is_sample_list(cov.x) || (!is.null(cov.y) && .is_sample(cov.y))) {
    dots <- list(...)
    if (distance == "OverlapDist" && is.null(dots$z))
      dots$z <- .draw_overlap_z(dots$iterations, .list_sample_traits(cov.x, cov.y))
    return(.per_draw_list_method(cov.x, cov.y, parallel, function(x, y)
      do.call(MatrixDistance.list, c(list(x, y, distance = distance), dots))))
  }
  distance <- match.fun(distance)
  if (is.null (cov.y)) {
    output <- ComparisonMap(cov.x,
                         function(x, y) return(c(distance(x, y,...), NA)),
                         parallel = parallel)
    output <- output[[1]]
  } else{
    output <- SingleComparisonMap(cov.x, cov.y,
                               function(x, y) return(c(distance(x, y,...), NA)),
                               parallel = parallel)
    output <- output[-length(output)]
  }
  return(output)
}


# The traits of the first sample found among the arguments of a list method.
.list_sample_traits <- function(cov.x, cov.y) {
  if (.is_sample_list(cov.x)) .n_sample_traits(cov.x[[1]])
  else if (.is_sample(cov.y)) .n_sample_traits(cov.y)
  else stop("no sample found", call. = FALSE)
}

# Standard normal draws shared by all posterior draws in OverlapDist, laid out
# as .rmvnorm() lays them out so that seeded results match.
.draw_overlap_z <- function(iterations, k) {
  if (is.null(iterations)) iterations <- formals(OverlapDist)$iterations
  matrix(rnorm(iterations * k), nrow = iterations, byrow = TRUE)
}

.distance_sample <- function(cov.x, cov.y, distance, ...) {
  .check_not_fit(cov.x, "cov.x")
  .check_not_fit(cov.y, "cov.y")
  dots <- list(...)
  baseline <- !isFALSE(dots$baseline)
  dots$baseline <- NULL
  if (distance == "OverlapDist" && is.null(dots$z))
    dots$z <- .draw_overlap_z(dots$iterations,
                              .n_sample_traits(if (.is_sample(cov.x)) cov.x else cov.y))
  out <- do.call(.sample_pair_stat, c(list(cov.x, cov.y, match.fun(distance),
                                           args = c("cov.x", "cov.y")), dots))
  if (baseline && .is_sample(cov.x) && .is_sample(cov.y))
    out <- .with_baseline(out, cov.x, cov.y, function(a, b)
      do.call(.distance_sample, c(list(a, b, distance, baseline = FALSE), dots)),
      distance, "distance")
  out
}

# Runs a list method once per draw. `cov.x` is a list of samples (one per
# population) or a plain list of matrices, and `cov.y` is NULL, a matrix or a
# sample. `FUN(matrix.list, cov.y.draw)` is the list method on one draw. Returns
# the list of per-draw results (or a draws x statistics matrix when each result
# is a plain numeric vector).
.per_draw_list_method <- function(cov.x, cov.y, parallel, FUN) {
  x.sample <- .is_sample_list(cov.x)
  y.sample <- !is.null(cov.y) && .is_sample(cov.y)
  xs <- if (x.sample) .sample_list_by_draw(cov.x) else NULL
  ys <- if (y.sample) .sample_list(cov.y, arg = "cov.y") else NULL
  if (x.sample && y.sample && length(xs) != length(ys))
    stop("`cov.x` and `cov.y` must have the same number of draws (", length(xs),
         " and ", length(ys), "): they are compared draw by draw.", call. = FALSE)
  n <- if (x.sample) length(xs) else length(ys)
  results <- .evq_lapply(seq_len(n), function(i)
    FUN(if (x.sample) xs[[i]] else cov.x, if (y.sample) ys[[i]] else cov.y),
    parallel = parallel)
  names(results) <- as.character(seq_len(n))
  .simplify_draws(results)
}

#' Matrix Riemann distance
#'
#' Return distance between two covariance matrices
#'
#' @param cov.x covariance or correlation matrix
#' @param cov.y covariance or correlation matrix
#' @return Riemann distance between cov.x and cov.y. If either argument is a posterior sample
#' (a traits x traits x draws array or an \code{mcmc_sample}), a numeric vector with one distance per
#' draw. Two samples are paired draw by draw and need the same number of draws.
#' @author Edgar Zanella
#' @param baseline Only used when both arguments are posterior samples. If TRUE (the default) the
#' same comparison is also done within each sample, every draw against another draw of its own
#' sample, and the result is a \code{\link{posterior_comparison}} that holds this baseline. If FALSE
#' a plain numeric vector is returned.
#' @section Reading the posterior of a distance:
#' Each draw of a posterior carries estimation error, so the distance between two draws is larger than
#' the distance between the matrices they estimate. Two samples from the same posterior do not give 0.
#' For two samples the result therefore includes a baseline: the same comparison within each sample,
#' every draw against another draw of its own sample, which shows the values expected when the two
#' matrices are the same. Printing the result shows the between-sample values, the two baselines and
#' their difference, see \code{\link{posterior_comparison}}. A sample compared with a single matrix
#' has no baseline.
#' @export
#' @references Mitteroecker, P., & Bookstein, F. (2009). The ontogenetic trajectory of the phenotypic covariance matrix, with examples from craniofacial shape in rats and humans. Evolution, 63(3), 727-737. doi:10.1111/j.1558-5646.2008.00587.x
#' @keywords matrixDistance
#' @keywords matrixcomparison

RiemannDist <- function(cov.x, cov.y, baseline = TRUE) {
  .check_not_fit(cov.x, "cov.x")
  .check_not_fit(cov.y, "cov.y")
  if (.is_sample(cov.x) || .is_sample(cov.y))
    return(.distance_sample(cov.x, cov.y, "RiemannDist", baseline = baseline))
  # eigenvalues of solve(cov.x, cov.y), computed through the Cholesky
  # factor of cov.x so that the matrix is symmetric and the values are real
  upper <- chol(cov.x)
  whitened <- t(backsolve(upper, t(backsolve(upper, cov.y, transpose = TRUE)), transpose = TRUE))
  values <- eigen((whitened + t(whitened))/2, symmetric = TRUE, only.values = TRUE)$values
  return (sqrt(sum(log(values)^2)))
}

#'Distribution overlap distance
#'
#'Calculates the overlap between two normal distributions, 
#'defined as the probability that a draw from one distribution 
#'comes from the other
#'
#' @param cov.x covariance or correlation matrix
#' @param cov.y covariance or correlation matrix
#' @param iterations number of drows
#' @param z optional iterations x traits matrix of standard normal draws used in place of fresh
#' random draws. For posterior samples one such matrix is drawn once and shared by all draws,
#' so that differences between draws come from the matrices and the computation is faster.
#' @return Overlap distance between cov.x and cov.y. If either argument is a posterior sample
#' (a traits x traits x draws array or an \code{mcmc_sample}), a numeric vector with one distance
#' per draw, using the same random vectors for every draw. Two samples are paired draw by draw.
#' @references Ovaskainen, O. (2008). A Bayesian framework for comparative quantitative genetics. Proceedings of the Royal Society B, 669-678. doi:10.1098/rspb.2007.0949
#' @param baseline Only used when both arguments are posterior samples. If TRUE (the default) the
#' same comparison is also done within each sample, every draw against another draw of its own
#' sample, and the result is a \code{\link{posterior_comparison}} that holds this baseline. If FALSE
#' a plain numeric vector is returned.
#' @section Reading the posterior of a distance:
#' Each draw of a posterior carries estimation error, so the distance between two draws is larger than
#' the distance between the matrices they estimate. Two samples from the same posterior do not give 0.
#' For two samples the result therefore includes a baseline: the same comparison within each sample,
#' every draw against another draw of its own sample, which shows the values expected when the two
#' matrices are the same. Printing the result shows the between-sample values, the two baselines and
#' their difference, see \code{\link{posterior_comparison}}. A sample compared with a single matrix
#' has no baseline.
#' @export
OverlapDist <- function(cov.x, cov.y, iterations = 10000, z = NULL, baseline = TRUE){
  .check_not_fit(cov.x, "cov.x")
  .check_not_fit(cov.y, "cov.y")
  if (.is_sample(cov.x) || .is_sample(cov.y))
    return(.distance_sample(cov.x, cov.y, "OverlapDist", iterations = iterations, z = z,
                            baseline = baseline))
  x_samples <- if (is.null(z)) .rmvnorm(iterations, sigma = cov.x)
               else z %*% .mvn_root(cov.x, "eigen")
  y_density <- .dmvnorm(x_samples, sigma = cov.y)
  x_density <- .dmvnorm(x_samples, sigma = cov.x)
  overlap <- mean(y_density/(x_density + y_density))
  # rounding error can push the overlap slightly above 0.5
  return(sqrt(max(0, 1 - overlap*2)))
}
