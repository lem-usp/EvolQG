#' Mean Squared Correlations
#'
#' Calculates the mean squared correlation of a covariance or correlation matrix. Measures integration.
#'
#' Warning: CalcEigenVar is strongly preferred and should probably be used in place of this function.
#'
#' @param c.matrix Covariance or correlation matrix, or a posterior sample of them (a
#' traits x traits x draws array or an \code{mcmc_sample}). A sample returns a numeric
#' vector with one value per draw and the deprecation warning is given once.
#' @return Mean squared value of off diagonal elements of correlation matrix
#' @export
#' @author Diogo Melo, Guilherme Garcia
#' @seealso \code{\link{Flexibility}}
#' @references Porto, Arthur, Felipe B. de Oliveira, Leila T. Shirai, Valderes de Conto, and Gabriel Marroig. 2009. "The Evolution of Modularity in the Mammalian Skull I: Morphological Integration Patterns and Magnitudes." Evolutionary Biology 36 (1): 118-35. doi:10.1007/s11692-008-9038-3.
#' @references Porto, Arthur, Leila Teruko Shirai, Felipe Bandoni de Oliveira, and Gabriel Marroig. 2013. "Size Variation, Growth Strategies, and the Evolution of Modularity in the Mammalian Skull." Evolution 67 (July): 3305-22. doi:10.1111/evo.12177.
#' @examples
#' cov.matrix <- RandomMatrix(10, 1, 1, 10)
#'
#' # both of the following calls are equivalent,
#' # CalcR2 converts covariance matrices to correlation matrices internally
#' CalcR2(cov.matrix)
#' CalcR2(cov2cor(cov.matrix))
#'
#' # a posterior sample, one value per draw
#' G <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
#' CalcR2(G)
#' @keywords correlation
#' @keywords integration

CalcR2 <- function (c.matrix){
    .Deprecated("CalcEigenVar", package=NULL, "CalcR2 is deprecated. CalcEigenVar is strongly preferred and should be used instead.")
    .check_not_fit(c.matrix, "c.matrix")
    if (.is_sample(c.matrix)) return(.sample_stat(c.matrix, .r2, arg = "c.matrix"))
    .r2(c.matrix)
}

