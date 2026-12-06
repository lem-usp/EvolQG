#' Compare matrices via Modified Krzanowski Correlation
#'
#' Calculates the modified Krzanowski correlation between matrices,
#' projecting the variance in each principal  components of the first
#' matrix in to the ret.dim.2 components of the second matrix.
#'
#' @param cov.x Single covariance matrix ou list of covariance matrices.
#' If cov.x is a single matrix is supplied, it is compared to cov.y.
#' If cov.x is a list of matrices is supplied and no cov.y is supplied, all matrices
#' are compared between each other.
#' If cov.x is a list of matrices and a single cov.y matrix is supplied, all matrices in list are compared to it.
#' @param ... additional arguments passed to other methods
#' @param cov.y First argument is compared to cov.y.
#' If cov.x is a list, every element in cov.x is projected in cov.y.
#' Either argument can be a posterior sample.
#' @param ret.dim.1 number of retained dimensions for first matrix in comparison, default for nxn matrix is n/2-1 (rounded, and at least 1)
#' @param ret.dim.2 number of retained dimensions for second matrix in comparison, default for nxn matrix is n/2-1 (rounded, and at least 1)
#' @param parallel if TRUE computations are done in parallel. Some foreach back-end must be registered, like doParallel or doMC.
#' @param full.results if FALSE returns only total variance, if TRUE also per PC variance.
#' Ignored for posterior samples, which always return both.
#' @return Ratio of projected variance to total variance, and ratio of projected total in each PC.
#'
#' Posterior samples (a traits x traits x draws array from \code{stanimal::fit_draws()}, or an
#' \code{mcmc_sample}) are projected draw by draw. A sample and a sample are paired draw by draw
#' and need the same number of draws, a sample and a single matrix reuse the matrix for every draw.
#' The projection is not symmetric, so \code{KrzProjection(sample, matrix)} projects each draw of
#' the sample onto the matrix and \code{KrzProjection(matrix, sample)} projects the matrix onto each
#' draw. The result is a list with \code{total.variation}, a numeric vector with one value per draw,
#' and \code{per.PC}, a draws x \code{ret.dim.1} matrix with the projected variance of each PC of
#' the first argument (columns named by PC), so both stack. The eigen decomposition of a single
#' matrix is done once.
#'
#' A plain list of samples (one per population, same number of draws) is passed to the list method
#' once per draw, and a list with one element per draw is returned, each element being what the
#' list method returns for that draw (a single sample or matrix \code{cov.y} is reused or paired).
#' @references Krzanowski, W. J. (1979). Between-Groups Comparison of Principal
#' Components. Journal of the American Statistical Association, 74(367),
#' 703. doi:10.2307/2286995
#' @author Diogo Melo, Guilherme Garcia
#' @seealso \code{\link{RandomSkewers}},\code{\link{MantelCor}}
#' @rdname KrzProjection
#' @param baseline Only used when both arguments are posterior samples. If TRUE (the default) the
#' same comparison is also done within each sample, every draw against another draw of its own
#' sample, and the result is a \code{\link{posterior_comparison}} that holds this baseline. If FALSE
#' a plain numeric vector is returned.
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
#' KrzProjection(c1, c2)
#'
#'\donttest{
#' m.list <- RandomMatrix(10, 3)
#' KrzProjection(m.list)
#' KrzProjection(m.list, full.results = TRUE)
#' KrzProjection(m.list, ret.dim.1 = 5, ret.dim.2 = 4)
#' KrzProjection(m.list, ret.dim.1 = 4, ret.dim.2 = 5)
#'
#' KrzProjection(m.list, c1)
#' KrzProjection(m.list, c1, full.results = TRUE)
#'
#' # posterior samples: traits x traits x draws arrays, as from stanimal::fit_draws(fit)$G
#' sims <- array(replicate(20, RandomMatrix(6, 1, 1, 5)), c(6, 6, 20))
#' sims2 <- array(replicate(20, RandomMatrix(6, 1, 1, 5)), c(6, 6, 20))
#' proj <- KrzProjection(sims, sims2)
#' head(proj$total.variation)
#' dim(proj$per.PC)
#' KrzProjection(sims, RandomMatrix(6))$total.variation
#' }
#' \dontrun{
#' #Multiple threads can be used with some foreach backend library, like doParallel or doMC
#' library(doParallel)
#' registerDoParallel(cores = 2)
#' KrzProjection(m.list, parallel = TRUE)
#' }
#' @keywords matrixcomparison
#' @keywords matrixcorrelation
#' @keywords Krzanowski

KrzProjection <- function(cov.x, cov.y, ...) UseMethod("KrzProjection")

#' @rdname KrzProjection
#' @method KrzProjection default
#' @export
KrzProjection.default <- function (cov.x, cov.y, ret.dim.1 = NULL, ret.dim.2 = NULL,
                                   parallel = FALSE, baseline = TRUE, ...) {
  .check_not_fit(cov.x, "cov.x")
  if (!missing(cov.y)) .check_not_fit(cov.y, "cov.y")
  if (.is_sample(cov.x) || (!missing(cov.y) && .is_sample(cov.y))) {
    out <- .krz_projection_sample(cov.x, cov.y, ret.dim.1, ret.dim.2, parallel)
    if (isTRUE(baseline) && .is_sample(cov.x) && .is_sample(cov.y))
      out$total.variation <- .with_baseline(out$total.variation, cov.x, cov.y, function(a, b)
        .krz_projection_sample(a, b, ret.dim.1, ret.dim.2, parallel)$total.variation,
        "KrzProjection")
    return(out)
  }
  num.traits <- dim(cov.x)[1]
  if (is.null(ret.dim.1))
    ret.dim.1 <- .default_ret_dim(num.traits)
  if (is.null(ret.dim.2))
    ret.dim.2 <- .default_ret_dim(num.traits)
  .krz_projection(eigen(cov.x, symmetric = TRUE), eigen(cov.y, symmetric = TRUE),
                  ret.dim.1, ret.dim.2)
}

# Projection of the variance in the first ret.dim.1 PCs of the first matrix onto
# the first ret.dim.2 PCs of the second one, from their eigen decompositions.
.krz_projection <- function(eigen.1, eigen.2, ret.dim.1, ret.dim.2) {
  keep.1 <- seq_len(ret.dim.1)
  eVal.1 <- eigen.1$values
  eVar.1 <- sweep(eigen.1$vectors[, keep.1, drop = FALSE], 2, sqrt(eVal.1[keep.1]), "*")
  ProjectionNorms <- colSums(crossprod(eigen.2$vectors[, seq_len(ret.dim.2), drop = FALSE],
                                       eVar.1)^2)
  names(ProjectionNorms) <- keep.1
  list(total.variation = sum(ProjectionNorms)/sum(eVal.1),
       per.PC = ProjectionNorms/eVal.1[keep.1])
}

# Posterior samples: eigen decompositions are done once per draw (and once for
# a single matrix). Returns the total variation per draw and the per-PC values
# of the first argument as a draws x ret.dim.1 matrix.
.krz_projection_sample <- function(cov.x, cov.y, ret.dim.1, ret.dim.2, parallel = FALSE) {
  .check_not_fit(cov.x, "cov.x")
  .check_not_fit(cov.y, "cov.y")
  x.sample <- .is_sample(cov.x)
  y.sample <- .is_sample(cov.y)
  if (x.sample && y.sample && .n_draws(cov.x) != .n_draws(cov.y))
    stop("`cov.x` and `cov.y` must have the same number of draws (", .n_draws(cov.x),
         " and ", .n_draws(cov.y), "): they are compared draw by draw.", call. = FALSE)
  eig <- function(x, is.sample, arg) {
    if (is.sample) .sample_list(x, f = function(m) eigen(m, symmetric = TRUE), arg = arg)
    else eigen(x, symmetric = TRUE)
  }
  eigen.x <- eig(cov.x, x.sample, "cov.x")
  eigen.y <- eig(cov.y, y.sample, "cov.y")
  n <- if (x.sample) length(eigen.x) else length(eigen.y)
  num.traits <- if (x.sample) .n_sample_traits(cov.x) else .n_sample_traits(cov.y)
  if (is.null(ret.dim.1)) ret.dim.1 <- .default_ret_dim(num.traits)
  if (is.null(ret.dim.2)) ret.dim.2 <- .default_ret_dim(num.traits)
  results <- .evq_lapply(seq_len(n), function(i)
    .krz_projection(if (x.sample) eigen.x[[i]] else eigen.x,
                    if (y.sample) eigen.y[[i]] else eigen.y, ret.dim.1, ret.dim.2),
    parallel = parallel)
  list(total.variation = vapply(results, function(r) r$total.variation, numeric(1), USE.NAMES = FALSE),
       per.PC = matrix(unlist(lapply(results, function(r) unname(r$per.PC)), use.names = FALSE),
                       nrow = n, byrow = TRUE, dimnames = list(NULL, seq_len(ret.dim.1))))
}

#' @rdname KrzProjection
#' @method KrzProjection list
#' @export
KrzProjection.list <- function(cov.x, cov.y = NULL,
                               ret.dim.1 = NULL, ret.dim.2 = NULL,
                               parallel = FALSE, full.results = FALSE, ...){
  .check_not_fit(cov.x, "cov.x")
  .check_not_fit(cov.y, "cov.y")
  if (.is_sample_list(cov.x) || (!is.null(cov.y) && .is_sample(cov.y)))
    return(.per_draw_list_method(cov.x, cov.y, parallel, function(x, y)
      KrzProjection.list(x, y, ret.dim.1, ret.dim.2, parallel = FALSE,
                         full.results = full.results)))
  n.matrix <- length(cov.x)
  if (n.matrix < 1) stop("cov.x must contain at least one matrix")
  dims <- function(m) {
    n <- nrow(m)
    c(if (is.null(ret.dim.1)) .default_ret_dim(n) else ret.dim.1,
      if (is.null(ret.dim.2)) .default_ret_dim(n) else ret.dim.2)
  }
  # one eigen decomposition per matrix
  eigen.x <- lapply(cov.x, eigen, symmetric = TRUE)
  if(is.null(cov.y)){
    matrix.names <- .fix_names(names(cov.x), n.matrix)
    names(eigen.x) <- matrix.names
    # only the outer loop (one reference matrix at a time) is parallel
    CompareToNProj <- function(n) {
      k <- dims(cov.x[[n]])
      res <- lapply(eigen.x, function(x) .krz_projection(x, eigen.x[[n]], k[1], k[2]))
      if (full.results) res else vapply(res, function(r) r$total.variation, numeric(1))
    }
    comparisons.proj <- .evq_lapply(seq_len(n.matrix), CompareToNProj, parallel = parallel)
    if(full.results){
      names(comparisons.proj) <- matrix.names
      return(comparisons.proj)
    }
    # rows are the projected matrices, columns the matrices projected onto
    out <- do.call(cbind, comparisons.proj)
    dimnames(out) <- list(matrix.names, matrix.names)
    return(out)
  } else{
    .check_same_dim(cov.x, cov.y)
    eigen.y <- eigen(cov.y, symmetric = TRUE)
    k <- dims(cov.y)
    comparisons.proj <- .evq_lapply(eigen.x, function(x) .krz_projection(x, eigen.y, k[1], k[2]),
                                    parallel = parallel)
    if(full.results){
      return(comparisons.proj)
    } else{
      return(data.frame(V1 = vapply(comparisons.proj, function(r) r$total.variation, numeric(1)),
                        row.names = NULL))
    }
  }
}
