#' Compare matrices via Mantel Correlation
#'
#' Calculates correlation matrix correlation and significance via Mantel test.
#'
#' @param cor.x Single correlation matrix or list of correlation matrices.
#'
#' If single matrix is supplied, it is compared to cor.y.
#'
#' If list is supplied and no cor.y is supplied, all matrices
#' are compared.
#'
#' If cor.y is supplied, all matrices in list are compared to it.
#' @param cor.y First argument is compared to cor.y.
#' Optional if cor.x is a list.
#' @param permutations Number of permutations used in significance calculation.
#' @param repeat.vector Vector of repeatabilities for correlation correction.
#' @param parallel if TRUE computations are done in parallel. Some foreach back-end must be registered, like doParallel or doMC.
#' @param ... additional arguments passed to other methods
#' @param landmark.dim Used if permutations should be performed maintaining landmark structure in geometric morphometric data. Either 2 for 2d data or 3 for 3d data. Default is NULL for non geometric morphomotric data.
#' @param withinLandmark Logical. If TRUE within-landmark correlations are also used in the calculation of matrix correlation (all lower triangle elements are used). Only used if landmark.dim is passed, default is FALSE.
#' @param mod Set TRUE to use mantel in testing modularity hypothesis. Should only be used in MantelModTest.
#' @return If cor.x and cor.y are passed, returns matrix Pearson
#' correlation coefficient and significance via Mantel permutations.
#'
#' If cor.x is a list of matrices and cor.y is passed, same as above, but for all matrices in cor.x.
#'
#' If only cor.x is passed, a matrix of MantelCor average
#' values and probabilities of all comparisons.
#' If repeat.vector is passed, comparison matrix is corrected above
#' diagonal and repeatabilities returned in diagonal.
#'
#' For two samples, a numeric vector with one correlation per draw, of class
#' \code{\link{posterior_comparison}}. For a sample
#' and a single matrix, a data frame with one row per draw (a \code{.id} column
#' and \code{correlations}). For a list of m samples and no cor.y, an m x m x draws
#' array of the matrix correlations (comparisons in the lower triangle,
#' repeatabilities on the diagonal if repeat.vector is given, list names as
#' dimnames). The probabilities are dropped because no permutation test is run.
#' For a list of samples and a matrix or sample cor.y, a draws x m matrix,
#' columns named after the list.
#' @details MantelCor computes the Pearson correlation between the elements
#' of the lower triangles (excluding the diagonal) of the two matrices. Its
#' significance comes from a permutation test: the rows and columns of
#' \code{cor.x} are permuted together, the correlation with \code{cor.y} is
#' recomputed for each permutation, and these correlations form the null
#' distribution. The p-value (reported as \code{Probability}) is
#' (sum(null >= observed) + 1)/(permutations + 1), so it is never 0.
#' Values equal to the observed correlation up to floating point error count as
#' equal. If there are fewer than 5040 distinct permutations (7 traits or fewer),
#' or more permutations are requested than exist, all distinct permutations
#' (without the identity) are enumerated instead of sampled; if there are more of
#' them than \code{permutations}, a random subset of that size is used, and the
#' number of permutations in the formula above is the number actually used.
#'
#' If \code{landmark.dim} is given, the traits are grouped in landmarks of 2 or 3
#' consecutive coordinates, and the permutations shuffle whole landmarks
#' (keeping the coordinates of a landmark together); these permutations are
#' always sampled at random. By default (\code{withinLandmark = FALSE}) only
#' correlations between traits of different landmarks are used, both for the
#' observed correlation and for the null distribution. With
#' \code{withinLandmark = TRUE} all elements of the lower triangle are used,
#' including those between coordinates of the same landmark (the diagonal is
#' always excluded).
#'
#' \strong{Posterior samples.} \code{cor.x} and \code{cor.y} can also be a
#' posterior sample: an \code{mcmc_sample} (draws x traits x traits) or a numeric
#' traits x traits x draws array, as returned by \code{stanimal::fit_draws(fit)$corrG}.
#' Both layouts give the same numbers and can be mixed. Two samples are compared
#' draw by draw (the i-th draw of each) and must have the same number of draws.
#' A sample and a single matrix, in either order, compare every draw with the
#' matrix. A plain list of samples (one per population) is compared draw by draw.
#' Passing a whole fit instead of one of its matrix samples is an error.
#'
#' For a sample, \code{MantelCor} does \emph{not} run the permutation test: it
#' returns the same matrix correlation as \code{MatrixCor}, one per draw, with no
#' probability, and \code{permutations}, \code{landmark.dim}, \code{withinLandmark}
#' and \code{mod} are ignored. Every draw is converted to a correlation matrix
#' with \code{cov2cor} first, so covariance samples are accepted, and the warning
#' about matrices that are not correlation matrices does not apply to samples.
#' A permutation p-value per draw would need \code{permutations} correlations for
#' each of thousands of draws and has no natural summary across the posterior.
#' @note If the significance is not needed, MatrixCor provides the
#' correlation and skips the permutations, so it is much faster.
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
#' @rdname MantelCor
#' @references Mantel, N. (1967). The detection of disease clustering and a generalized regression approach. Cancer Research 27(2): 209-220.
#' @author Diogo Melo, Guilherme Garcia
#' @seealso \code{\link{KrzCor}},\code{\link{RandomSkewers}},\code{\link{RandomSkewers}},\code{\link{TestModularity}}, \code{\link{MantelModTest}}
#' @examples
#' c1 <- RandomMatrix(10, 1, 1, 10)
#' c2 <- RandomMatrix(10, 1, 1, 10)
#' c3 <- RandomMatrix(10, 1, 1, 10)
#' MantelCor(cov2cor(c1), cov2cor(c2))
#'
#' cov.list <- list(c1, c2, c3)
#' cor.list <- lapply(list(c1, c2, c3), cov2cor)
#'
#' MantelCor(cor.list)
#'
#'# For repeatabilities we can use MatrixCor, which skips the significance calculation
#' reps <- unlist(lapply(cov.list, MonteCarloRep, 10, MatrixCor, correlation = TRUE))
#' MantelCor(cor.list, repeat.vector = reps)
#'
#' c4 <- RandomMatrix(10)
#' MantelCor(cor.list, c4)
#'
#' # posterior samples: traits x traits x draws arrays, like stanimal::fit_draws(fit)$corrG
#' S1 <- array(replicate(5, cov2cor(RandomMatrix(4, 1, 1, 5))), c(4, 4, 5))
#' S2 <- array(replicate(5, cov2cor(RandomMatrix(4, 1, 1, 5))), c(4, 4, 5))
#' MantelCor(S1, S2)     # matrix correlation per draw, no permutation test
#' MatrixCor(list(pop1 = S1, pop2 = S2))
#'
#' \dontrun{
#' #Multiple threads can be used with some foreach backend library, like doParallel or doMC
#' library(doParallel)
#' registerDoParallel(cores = 2)
#' MantelCor(cor.list, parallel = TRUE)
#' }
#' @keywords matrixcomparison
#' @keywords matrixcorrelation
#' @keywords randomskewers
MantelCor <- function (cor.x, cor.y, ...) UseMethod("MantelCor")

#' @rdname MantelCor
#' @method MantelCor default
#' @export
MantelCor.default <- function (cor.x, cor.y, permutations = 1000, ...,
                               landmark.dim = NULL, withinLandmark = FALSE, mod = FALSE) {
  if (missing(cor.y)) cor.y <- NULL
  .check_not_fit(cor.x, "cor.x")
  .check_not_fit(cor.y, "cor.y")
  if (.is_sample(cor.x) || .is_sample(cor.y))
    return(.sample_compare(MantelCor, cor.x, cor.y, ..., args = c("cor.x", "cor.y")))
  if(!mod && !(.is_cor_matrix(cor.x) && .is_cor_matrix(cor.y)))
    warning("Matrices do not appear to be correlation matrices. Use with caution.")
  if(!is.null(landmark.dim)){
    if(!any(landmark.dim == c(2, 3))) stop("landmark.dim should be either 2 or 3 dimensions")
    if(withinLandmark) cor.mask <- lower.tri(cor.x)
    else cor.mask <- lower.tri.land(cor.x, landmark.dim)
    correlation <- cor(cor.x [cor.mask],
                       cor.y [cor.mask])
    num.traits <- dim(cor.x)[1]
    n.land <- num.traits/landmark.dim
    # permute whole landmarks: drawn here, one permutation per row, in the
    # order the old per-permutation loop drew them
    perm.matrix <- t(vapply(seq_len(permutations), function(i)
      as.integer(rep(sample.int(n.land) * landmark.dim, each = landmark.dim) - (landmark.dim-1):0),
      integer(num.traits)))
    null_vector <- .mantel_perm_cor(cor.y, cor.x[cor.mask], cor.mask, perm.matrix)
    prob <- (sum(null_vector >= correlation - sqrt(.Machine$double.eps)) + 1)/(permutations + 1)
  } else{
    mantel.output <- .mantel_test(cor.x, cor.y, permutations = permutations)
    correlation <- mantel.output$statistic
    prob <- mantel.output$signif
  }
  output <- c(correlation, prob)
  names(output) <- c("rho", "Probability")
  return (output)
}

# Logical matrix, TRUE for pairs of traits that belong to the same landmark.
CreateWithinLandMat <- function(num.land, land.dim){
  kronecker(diag(num.land), matrix(1, land.dim, land.dim)) == 1
}

lower.tri.land <- function(x, landmark.dim = NULL){
  num.land <- dim(x)[1] / landmark.dim
  !CreateWithinLandMat(num.land, landmark.dim) & lower.tri(x)
}

#' @rdname MantelCor
#' @method MantelCor list
#' @export
MantelCor.list <- function (cor.x, cor.y = NULL,
                            permutations = 1000, repeat.vector = NULL,
                            parallel = FALSE, baseline = TRUE, ...)
{
  .check_not_fit(cor.x, "cor.x")
  .check_not_fit(cor.y, "cor.y")
  if (.is_sample_list(cor.x))
    return(.matrixcor_sample_list(cor.x, cor.y, repeat.vector, parallel, baseline))
  if (is.null (cor.y)) {
    output <- ComparisonMap(cor.x,
                         function(x, cor.y) MantelCor(x, cor.y, permutations, ...),
                         repeat.vector = repeat.vector,
                         parallel = parallel)
  } else{
    output <- SingleComparisonMap(cor.x, cor.y,
                               function(x, y) MantelCor(y,
                                                        x,
                                                        permutations, ...),
                               parallel = parallel)
  }
  return(output)
}

#' @rdname MantelCor
#' @method MantelCor mcmc_sample
#' @export
MantelCor.mcmc_sample <- function (cor.x, cor.y, ..., parallel = FALSE, baseline = TRUE)
{
  # no permutation test for a sample: the matrix correlation of every draw
  MatrixCor(cor.x, cor.y, parallel = parallel, baseline = baseline)
}

# A list of samples: MatrixCor.list for every draw, after cov2cor like the
# .mcmc_sample method. The correlations of the lists methods are returned
# as an array (see .sample_list_compare).
.matrixcor_sample_list <- function(cor.x, cor.y, repeat.vector, parallel, baseline = TRUE) {
  .sample_list_compare(cor.x, cor.y, f = cov2cor, parallel = parallel,
                       args = c("cor.x", "cor.y"),
                       within = if (isTRUE(baseline) && is.null(repeat.vector)) function(s)
                         MatrixCor(s, .rotate_sample(s), baseline = FALSE),
                       per.draw = function(m, y)
                         MatrixCor.list(m, y, repeat.vector = repeat.vector))
}

#' @export
#' @rdname MantelCor
MatrixCor <- function (cor.x, cor.y, ...) UseMethod("MatrixCor")

#' @rdname MantelCor
#' @method MatrixCor default
#' @export
MatrixCor.default <- function (cor.x, cor.y, ...)
{
  if (missing(cor.y)) cor.y <- NULL
  .check_not_fit(cor.x, "cor.x")
  .check_not_fit(cor.y, "cor.y")
  if (.is_sample(cor.x) || .is_sample(cor.y))
    return(.sample_compare(MatrixCor, cor.x, cor.y, ..., args = c("cor.x", "cor.y")))
  if(!(.is_cor_matrix(cor.x) && .is_cor_matrix(cor.y)))
    warning("Matrices do not appear to be correlation matrices. Use with caution.")
  c("correlations" = cor(cor.x[lower.tri(cor.x)], cor.y[lower.tri(cor.y)], ...))
}

#' @rdname MantelCor
#' @method MatrixCor list
#' @export
MatrixCor.list <- function (cor.x, cor.y = NULL,
                            permutations = 1000, repeat.vector = NULL,
                            parallel = FALSE, baseline = TRUE, ...)
{
  .check_not_fit(cor.x, "cor.x")
  .check_not_fit(cor.y, "cor.y")
  if (.is_sample_list(cor.x))
    return(.matrixcor_sample_list(cor.x, cor.y, repeat.vector, parallel, baseline))
  if (length(cor.x) < 1) stop("cor.x must contain at least one matrix")
  if (!all(vapply(cor.x, .is_cor_matrix, logical(1))) ||
      (!is.null(cor.y) && !.is_cor_matrix(cor.y)))
    warning("Matrices do not appear to be correlation matrices. Use with caution.")
  # lower triangles stacked in columns: all correlations in a single call to cor()
  lower.triangles <- function(matrices)
    vapply(matrices, function(m) m[lower.tri(m)], numeric(nrow(matrices[[1]]) * (nrow(matrices[[1]]) - 1) / 2))
  if (is.null (cor.y)) {
    .check_same_dim(cor.x, cor.x[[1]])
    n.matrix <- length(cor.x)
    matrix.names <- .fix_names(names(cor.x), n.matrix)
    all.cors <- matrix(cor(matrix(lower.triangles(cor.x), ncol = n.matrix)), n.matrix, n.matrix)
    correlations <- matrix(0, n.matrix, n.matrix)
    correlations[upper.tri(correlations)] <- t(all.cors)[upper.tri(all.cors)]
    output <- .assemble_comparison(correlations, matrix(0, n.matrix, n.matrix),
                                   matrix.names, repeat.vector)[[1]]
  } else{
    .check_same_dim(cor.x, cor.y)
    cors <- cor(matrix(lower.triangles(cor.x), ncol = length(cor.x)),
                cor.y[lower.tri(cor.y)])
    output <- .list_to_df(lapply(cors, function(r) c(correlations = r)), names(cor.x))
  }
  return(output)
}

#' @rdname MantelCor
#' @method MatrixCor mcmc_sample
#' @export
MatrixCor.mcmc_sample <- function (cor.x, cor.y, ..., parallel = FALSE, baseline = TRUE)
{
  if (missing(cor.y) || is.null(cor.y))
    stop("`cor.x` is a sample of matrices: supply `cor.y` (a matrix, or a sample with the same number of draws).",
         call. = FALSE)
  .check_not_fit(cor.y, "cor.y")
  if (.is_sample(cor.y)) cor.y <- .as_mcmc_sample(cor.y, "cor.y")
  if (inherits(cor.y, "mcmc_sample")) {
    n <- dim(cor.x)[1]
    if(dim(cor.y)[1] != n) stop("samples must be of same size")
    # cov2cor gives unit diagonals, so the "not a correlation matrix" check of
    # the default method is skipped (it would otherwise run once per draw)
    cor.lower <- function(m) { m <- cov2cor(m); m[lower.tri(m)] }
    output <- .warn_once(.evq_lapply(seq_len(n), function(i) cor(cor.lower(cor.x[i,,]),
                                                                 cor.lower(cor.y[i,,])),
                                     parallel = parallel))
    output <- as.numeric(unlist(output))
    if (isTRUE(baseline))
      output <- .with_baseline(output, cor.x, cor.y, function(a, b)
        MatrixCor(a, b, parallel = parallel, baseline = FALSE), "MatrixCor")
  } else{
    output <- .warn_once(SingleComparisonMap(.mcmc_to_list(cor.x, cov2cor), cov2cor(cor.y),
                                             function(x, y) MatrixCor(x, y),
                                             parallel = parallel))
  }
  return(output)
}
