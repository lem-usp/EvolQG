#' Compare matrices via RandomSkewers
#'
#' Calculates covariance matrix correlation via random skewers
#'
#' @param cov.x Single covariance matrix or list of covariance matrices.
#' If single matrix is supplied, it is compared to cov.y.
#' If list is supplied and no cov.y is supplied, all matrices
#' are compared.
#' If cov.y is supplied, all matrices in list are compared to it.
#' @param cov.y First argument is compared to cov.y.
#' Optional if cov.x is a list.
#' @param num.vectors Number of random vectors used in comparison.
#' @param repeat.vector Vector of repeatabilities for correlation correction.
#' @param parallel if TRUE computations are done in parallel. Some foreach back-end must be registered, like doParallel or doMC.
#' @param shared.vectors Only used when \code{cov.x} is an \code{mcmc_sample} (or a
#' stanimal array). If FALSE (default) every draw gets its own random vectors, as
#' \code{RandomSkewers} on single matrices does. If TRUE one set of vectors is drawn
#' and used for all draws, which is much faster and makes the differences between
#' draws reflect the matrices only. It changes the random stream, so seeded results differ from
#' the default.
#' @param ... additional arguments passed to other methods.
#' @details
#' \strong{Posterior samples.} \code{cov.x} and \code{cov.y} can also be a
#' posterior sample of covariance matrices: an \code{mcmc_sample} (draws x traits
#' x traits) or a numeric traits x traits x draws array, as returned by
#' \code{stanimal::fit_draws(fit)$G}. Both layouts give the same numbers and can
#' be mixed. Two samples are compared draw by draw and must have the same number
#' of draws. A sample and a single matrix (in either order) compare every draw
#' with the matrix. Passing a whole fit instead of one of its matrix samples is
#' an error.
#'
#' Random vectors: for one sample against another sample or a matrix, each draw
#' calls \code{RandomSkewers} on a pair of matrices and so draws its own random
#' vectors (default, \code{shared.vectors = FALSE}, this is how the method always
#' behaved, and with 10000 vectors it takes about 8 ms per draw for 10 traits).
#' Use \code{shared.vectors = TRUE} to draw them once. For a plain list of samples
#' (one per population) one set of random vectors is drawn per call and shared by
#' all draws and all populations, so differences between draws reflect only the
#' matrices.
#' @return
#' If cov.x and cov.y are passed, returns average value
#' of response vectors correlation ('correlation'), significance ('probability') and standard deviation
#' of response vectors correlation ('correlation_sd')
#'
#' If cov.x and cov.y are passed, same as above, but for all matrices in cov.x.
#'
#' If only a list is passed to cov.x, a matrix of RandomSkewers average
#' values and probabilities of all comparisons. All pairwise comparisons in a
#' list share the same random vectors, which are drawn once per call.
#' If repeat.vector is passed, comparison matrix is corrected above
#' diagonal and repeatabilities returned in diagonal.
#'
#' For two samples, a numeric vector with the correlation of each draw (the
#' probability and standard deviation are not returned). For a sample and a
#' single matrix, a data frame with one row per draw (a \code{.id} column,
#' correlation, probability and correlation_sd). That probability is the test of
#' one draw against the null distribution of random vectors, not a posterior
#' probability. For a list of m samples and no
#' cov.y, an m x m x draws array of the correlations (comparisons in the lower
#' triangle, repeatabilities on the diagonal if repeat.vector is given, list
#' names as dimnames). The probabilities are dropped: they compare each pair
#' with a null distribution and have no meaning as a posterior summary. For
#' a list of samples and a matrix or sample cov.y, a draws x m matrix of
#' correlations, columns named after the list.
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
#' @useDynLib evolqg, .registration = TRUE
#' @rdname RandomSkewers
#' @references Cheverud, J. M., and Marroig, G. (2007). Comparing covariance matrices:
#' Random skewers method compared to the common principal components model.
#' Genetics and Molecular Biology, 30, 461-469.
#' @author Diogo Melo, Guilherme Garcia
#' @seealso \code{\link{KrzCor}},\code{\link{MantelCor}},\code{\link{DeltaZCorr}}
#' @examples
#' c1 <- RandomMatrix(10, 1, 1, 10)
#' c2 <- RandomMatrix(10, 1, 1, 10)
#' c3 <- RandomMatrix(10, 1, 1, 10)
#' RandomSkewers(c1, c2)
#'
#' RandomSkewers(list(c1, c2, c3))
#'
#' # posterior samples: traits x traits x draws arrays, like stanimal::fit_draws(fit)$G
#' G1 <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
#' G2 <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
#' RandomSkewers(G1, G2, num.vectors = 100)
#' RandomSkewers(list(pop1 = G1, pop2 = G2), num.vectors = 100)
#'\donttest{
#' reps <- unlist(lapply(list(c1, c2, c3), MonteCarloRep, sample.size = 10,
#'                                         RandomSkewers, num.vectors = 100,
#'                                         iterations = 10))
#' RandomSkewers(list(c1, c2, c3), repeat.vector = reps)
#'
#' c4 <- RandomMatrix(10)
#' RandomSkewers(list(c1, c2, c3), c4)
#' }
#' \dontrun{
#' #Multiple threads can be used with some foreach backend library, like doParallel or doMC
#' library(doParallel)
#' registerDoParallel(cores = 2)
#' RandomSkewers(list(c1, c2, c3), parallel = TRUE)
#' }
#'
#' @keywords matrixcomparison
#' @keywords matrixcorrelation
#' @keywords randomskewers
RandomSkewers <- function(cov.x, cov.y, ...) UseMethod("RandomSkewers")

#' @rdname RandomSkewers
#' @export
RandomSkewers.default <- function (cov.x, cov.y, num.vectors = 10000, ...) {
  if (missing(cov.y)) cov.y <- NULL
  .check_not_fit(cov.x, "cov.x")
  .check_not_fit(cov.y, "cov.y")
  if (.is_sample(cov.x) || .is_sample(cov.y))
    return(.sample_compare(RandomSkewers, cov.x, cov.y, num.vectors = num.vectors, ...))
  output <- as.numeric(RS(cov.x, cov.y, num.vectors))
  names(output) <- c("correlation","probability","correlation_sd")
  return(output)
}

#' @rdname RandomSkewers
#' @method RandomSkewers list
#' @export
RandomSkewers.list <- function (cov.x, cov.y = NULL, num.vectors = 10000, repeat.vector = NULL, parallel = FALSE, baseline = TRUE, ...)
{
  .check_not_fit(cov.x, "cov.x")
  .check_not_fit(cov.y, "cov.y")
  if (.is_sample_list(cov.x)) {
    if (num.vectors < 1) stop("num.vectors must be positive")
    # one set of random vectors for every draw and every population
    setup <- .rs_setup(.n_sample_traits(cov.x[[1]]), num.vectors)
    return(.sample_list_compare(cov.x, cov.y, parallel = parallel,
                                within = if (isTRUE(baseline) && is.null(repeat.vector)) function(s)
                                  RandomSkewers(s, .rotate_sample(s), num.vectors = num.vectors,
                                                shared.vectors = TRUE, baseline = FALSE),
                                per.draw = function(m, y) {
                                  if (is.null(y)) .check_same_dim(m, m[[1]]) else .check_same_dim(m, y)
                                  .rs_list(m, y, setup, repeat.vector)
                                }))
  }
  if (length(cov.x) < 1) stop("cov.x must contain at least one matrix")
  if (num.vectors < 1) stop("num.vectors must be positive")
  traits <- nrow(cov.x[[1]])
  if (is.null(cov.y)) {
    .check_same_dim(cov.x, cov.x[[1]])
  } else {
    .check_same_dim(cov.x, cov.y)
  }
  # The random vectors (and the null distribution of their correlations) are
  # drawn once and shared by all comparisons; the response of each matrix to
  # them is computed once, with columns normalised to unit length.
  setup <- .rs_setup(traits, num.vectors)
  .rs_list(cov.x, cov.y, setup, repeat.vector, parallel = parallel)
}

# Random vectors, and the null distribution of the correlation of a random
# vector with a fixed one, to be shared by many comparisons.
.rs_setup <- function(traits, num.vectors) {
  skewers <- matrix(rnorm(traits * num.vectors), traits, num.vectors)
  base.vector <- rnorm(traits)
  null.dist <- .unit_columns(skewers)
  null.dist <- as.numeric(crossprod(base.vector/sqrt(sum(base.vector^2)), null.dist))
  list(skewers = skewers, null.dist = null.dist)
}

# Statistics of one pair, from the unit-length responses to the shared vectors.
.rs_pair <- function(x, y, null.dist) {
  cosines <- colSums(x * y)
  avg <- mean(cosines)
  c(correlation = avg, probability = mean(null.dist > avg), correlation_sd = sd(cosines))
}

# The list method for given shared random vectors.
.rs_list <- function(cov.x, cov.y, setup, repeat.vector = NULL, parallel = FALSE) {
  responses <- function(matrices)
    lapply(matrices, function(m) .unit_columns(m %*% setup$skewers))
  rs.pair <- function(x, y) .rs_pair(x, y, setup$null.dist)
  if (is.null (cov.y)) {
    ComparisonMap(responses(cov.x), rs.pair,
                  repeat.vector = repeat.vector,
                  parallel = parallel)
  } else{
    SingleComparisonMap(responses(cov.x), responses(list(cov.y))[[1]], rs.pair,
                        parallel = parallel, check.dim = FALSE)
  }
}

# Scales each column to unit length.
.unit_columns <- function(x) x / rep(sqrt(colSums(x^2)), each = nrow(x))

#' @rdname RandomSkewers
#' @method RandomSkewers mcmc_sample
#' @export
RandomSkewers.mcmc_sample <- function (cov.x, cov.y, num.vectors = 10000, parallel = FALSE,
                                       shared.vectors = FALSE, baseline = TRUE, ...)
{
  within <- function(output) {
    if (!isTRUE(baseline)) return(output)
    .with_baseline(output, cov.x, cov.y, function(a, b)
      RandomSkewers(a, b, num.vectors = num.vectors, parallel = parallel,
                    shared.vectors = shared.vectors, baseline = FALSE), "RandomSkewers")
  }
  if (missing(cov.y) || is.null(cov.y))
    stop("`cov.x` is a sample of matrices: supply `cov.y` (a matrix, or a sample with the same number of draws).",
         call. = FALSE)
  .check_not_fit(cov.y, "cov.y")
  if (.is_sample(cov.y)) cov.y <- .as_mcmc_sample(cov.y, "cov.y")
  if (isTRUE(shared.vectors)) {
    if (num.vectors < 1) stop("num.vectors must be positive")
    setup <- .rs_setup(dim(cov.x)[2], num.vectors)
    rs.pair <- function(x, y) .rs_pair(x, y, setup$null.dist)
    responses <- function(m) .unit_columns(m %*% setup$skewers)
    if (inherits(cov.y, "mcmc_sample")) {
      n <- dim(cov.x)[1]
      if(dim(cov.y)[1] != n) stop("samples must be of same size")
      output <- .evq_lapply(seq_len(n), function(i)
        rs.pair(responses(cov.x[i,,]), responses(cov.y[i,,]))[["correlation"]],
        parallel = parallel)
      return(within(as.numeric(unlist(output))))
    }
    .check_same_dim(.mcmc_to_list(cov.x[1, , , drop = FALSE]), cov.y)
    return(SingleComparisonMap(.mcmc_to_list(cov.x, responses), responses(cov.y), rs.pair,
                               parallel = parallel, check.dim = FALSE))
  }
  if (inherits(cov.y, "mcmc_sample")) {
    n <- dim(cov.x)[1]
    if(dim(cov.y)[1] != n) stop("samples must be of same size")
    output <- .evq_lapply(seq_len(n), function(i) RandomSkewers(cov.x[i,,],
                                                                cov.y[i,,],
                                                                num.vectors = num.vectors)[["correlation"]],
                          parallel = parallel)
    output <- within(as.numeric(unlist(output)))
  } else{
    output <- SingleComparisonMap(.mcmc_to_list(cov.x), cov.y,
                                  function(x, y) RandomSkewers(x, y, num.vectors),
                                  parallel = parallel)
  }
  return(output)
}
