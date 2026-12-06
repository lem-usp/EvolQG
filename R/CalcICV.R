#' Calculates the ICV of a covariance matrix.
#'
#' Calculates the coefficient of variation of the eigenvalues of a covariance matrix, a measure of
#' integration comparable to the R^2 in correlation matrices.
#'
#' Warning: CalcEigenVar is strongly preferred and should probably be used in place of this function.
#'
#' @param cov.matrix Covariance matrix, or a posterior sample of covariance matrices (a
#' traits x traits x draws array or an \code{mcmc_sample}). A sample returns a numeric
#' vector with one ICV per draw, and the deprecation warning (and any warning about
#' correlation matrices) is given once, not once per draw.
#' @return coefficient of variation of the eigenvalues of a covariance matrix
#' @export
#' @author Diogo Melo
#' @seealso \code{\link{CalcR2}}
#' @references Shirai, Leila T, and Gabriel Marroig. 2010. "Skull Modularity in Neotropical Marsupials and Monkeys: Size Variation and Evolutionary Constraint and Flexibility." Journal of Experimental Zoology Part B: Molecular and Developmental Evolution 314 B (8): 663-83. doi:10.1002/jez.b.21367.
#' @references Porto, Arthur, Leila Teruko Shirai, Felipe Bandoni de Oliveira, and Gabriel Marroig. 2013. "Size Variation, Growth Strategies, and the Evolution of Modularity in the Mammalian Skull." Evolution 67 (July): 3305-22. doi:10.1111/evo.12177.
#' @examples
#' cov.matrix <- RandomMatrix(10, 1, 1, 10)
#' CalcICV(cov.matrix)
#'
#' # a posterior sample, one value per draw
#' G <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
#' CalcICV(G)
#' @keywords covariance
#' @keywords integration

CalcICV <- function (cov.matrix){
  .Deprecated("CalcEigenVar", package=NULL, "CalcICV is deprecated. CalcEigenVar is strongly preferred and should be used instead.")
  .check_not_fit(cov.matrix, "cov.matrix")
  if (.is_sample(cov.matrix)) {
    mats <- .sample_list(cov.matrix, arg = "cov.matrix")
    return(.collapse_warnings(vapply(mats, .icv, numeric(1), USE.NAMES = FALSE), length(mats)))
  }
  .icv(cov.matrix)
}

# CalcICV without the deprecation warning.
.icv <- function (cov.matrix){
  if(!isSymmetric(cov.matrix)) stop("covariance matrix must be symmetric.")
  if(.is_cor_matrix(cov.matrix)) warning("Matrix appears to be a correlation matrix! Only covariance matrices should be used for ICV.")
  eVals <- eigen(cov.matrix, only.values = TRUE)$values
  ICV <- sd(eVals)/mean(eVals)
  return (ICV)
}
