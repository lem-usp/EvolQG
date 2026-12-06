#' Remove Size Variation
#'
#' Removes first principal component effect in a covariance matrix.
#'
#' @param cov.matrix Covariance matrix, or a posterior sample of covariance matrices: a
#' traits x traits x draws array (as returned by \code{stanimal::fit_draws}) or an \code{mcmc_sample}.
#' @details Function sets the first eigenvalue to zero.
#' For a sample, every draw is treated separately.
#' @return Altered covariance matrix with no variation on former first principal component.
#' For a sample, a sample of size-removed matrices in the layout and class of the input.
#' @author Diogo Melo, Guilherme Garcia
#' @export
#' @examples
#' cov.matrix <- RandomMatrix(10, 1, 1, 10)
#' no.size.cov.matrix <- RemoveSize(cov.matrix)
#' eigen(cov.matrix)
#' eigen(no.size.cov.matrix)
#'
#' # a posterior sample (traits x traits x draws)
#' sample <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
#' dim(RemoveSize(sample))
#' @keywords size
RemoveSize <- function (cov.matrix) {
  .check_not_fit(cov.matrix, "cov.matrix")
  if (.is_sample(cov.matrix))
    return(.restore_sample(.sample_list(cov.matrix, .remove_size_one, arg = "cov.matrix"), cov.matrix))
  .remove_size_one(cov.matrix)
}

.remove_size_one <- function (cov.matrix) {
  cov.matrix.svd  <-  svd(cov.matrix)
  size.eigen.vector <- cov.matrix.svd$u[, 1]
  size.eigen.value <- cov.matrix.svd$d[1]
  size.factor <- size.eigen.vector * sqrt(size.eigen.value)
  cov.matrix.size.removed <- cov.matrix - size.factor %*% t(size.factor)
  return (cov.matrix.size.removed)
}
