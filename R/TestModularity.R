#' Test modularity hypothesis
#'
#' Tests modularity hypothesis using cor.matrix matrix and trait groupings
#' @param cor.matrix Correlation matrix, or a posterior sample of correlation matrices (a traits x traits x draws
#' array such as \code{stanimal::fit_draws(fit)$corrG}, or an \code{mcmc_sample}). The hypotheses are the same for
#' every draw.
#' @param modularity.hypot Matrix of hypothesis. Each line represents a trait and each column a module.
#' if modularity.hypot[i,j] == 1, trait i is in module j.
#' @param permutations Number of permutations, to be passed to MantelModTest. The default, \code{NULL},
#' means 1000 for a single matrix and 0 for a posterior sample, where no \code{Probability} column is returned
#' unless permutations are requested. See \code{\link{MantelModTest}} for what the column means.
#' @param MHI Indicates if test should use Modularity Hypothesis Index instead of AVG Ratio
#' @param ... additional arguments passed to MantelModTest
#' @param landmark.dim Used if permutations should be performed maintaining landmark structure in geometric morphometric data. Either 2 for 2d data or 3 for 3d data. Default is NULL for non geometric morphometric data.
#' @param withinLandmark Logical. If TRUE within-landmark correlations are used in the calculation of matrix correlation. Only used if landmark.dim is passed, default is FALSE.
#' @return Returns mantel correlation and associated probability for each modularity hypothesis, along with AVG+, AVG-, AVG Ratio for each module.
#' A total hypothesis combining all hypothesis is also tested.
#' For a posterior sample the result is a long data frame, one row per draw and hypothesis, with the columns
#' \code{draw} (1 to the number of draws), \code{hypothesis}, \code{rho}, (\code{Probability}, only if
#' \code{permutations > 0}) and the AVG statistics, ordered by draw and then by hypothesis. The long form keeps
#' the usual columns, has one row per posterior value so it summarises with \code{aggregate}, \code{dplyr} or
#' \code{ggplot2} directly, and is much smaller than the alternatives to print. If \code{modularity.hypot} is a
#' single partition vector, the result is instead a draws x statistics matrix, as for \code{\link{MantelModTest}}.
#' @author Diogo Melo, Guilherme Garcia
#' @seealso \code{\link{MantelModTest}}
#' @export
#' @rdname TestModularity
#' @references Porto, Arthur, Felipe B. Oliveira, Leila T. Shirai, Valderes Conto, and Gabriel Marroig. 2009. "The Evolution of Modularity in the Mammalian Skull I: Morphological Integration Patterns and Magnitudes." Evolutionary Biology 36 (1): 118-35. doi:10.1007/s11692-008-9038-3.
#' @examples
#' cor.matrix <- RandomMatrix(10)
#' rand.hypots <- matrix(sample(c(1, 0), 30, replace=TRUE), 10, 3)
#' mod.test <- TestModularity(cor.matrix, rand.hypots)
#' 
#' cov.matrix <- RandomMatrix(10, 1, 1, 10)
#' cov.mod.test <- TestModularity(cov.matrix, rand.hypots, MHI = TRUE)
#' nosize.cov.mod.test <- TestModularity(RemoveSize(cov.matrix), rand.hypots, MHI = TRUE)
#'
#' # A posterior sample (traits x traits x draws): one row per draw and hypothesis
#' sample.cor <- array(replicate(5, RandomMatrix(10)), c(10, 10, 5))
#' TestModularity(sample.cor, rand.hypots)
#' @keywords mantel
#' @keywords modularity
TestModularity <- function (cor.matrix, modularity.hypot, 
                            permutations = NULL, MHI = FALSE, ...,
                            landmark.dim = NULL, withinLandmark = FALSE) {
  .check_not_fit(cor.matrix, "cor.matrix")
  if(is.null(permutations) && !.is_sample(cor.matrix)) permutations <- 1000
  if(is.null(dim(modularity.hypot))){
    return(MantelModTest(CreateHypotMatrix(modularity.hypot), cor.matrix, 
           permutations = permutations, MHI = MHI, 
           landmark.dim = landmark.dim, withinLandmark = withinLandmark, ...))
  }
  else{
    m.hyp.list <- CreateHypotMatrix(as.matrix(modularity.hypot))
    if(is.null(colnames(modularity.hypot))) colnames(modularity.hypot) <- 1:dim (modularity.hypot) [2]
    names(m.hyp.list) <- c(colnames(modularity.hypot),"Full Integration")
  }
  output <- MantelModTest(m.hyp.list, cor.matrix, 
                          permutations = permutations, MHI = MHI, 
                          landmark.dim = landmark.dim, withinLandmark = withinLandmark, ...)
  if(.is_sample(cor.matrix)) {
    n.draws <- nrow(output[[1]])
    long <- do.call(rbind, lapply(names(output), function(h)
      data.frame(draw = seq_len(n.draws), hypothesis = h, output[[h]],
                 check.names = FALSE, stringsAsFactors = FALSE)))
    long <- long[order(long$draw, match(long$hypothesis, names(output))), ]
    rownames(long) <- NULL
    return(long)
  }
  names(output)[1] <- 'hypothesis'
  return (output)
}