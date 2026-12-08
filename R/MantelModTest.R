#' Test single modularity hypothesis using Mantel correlation
#'
#' Calculates the correlation and Mantel significance test between a hypothetical binary modularity
#' matrix and a correlation matrix. Also gives mean correlation within- and between-modules. 
#' This function is usually only called by TestModularity.
#' 
#' CalcAVG can be used when a significance test is not required.
#'
#' @param cor.hypothesis Hypothetical correlation matrix, with 1s within-modules and 0s between modules.
#' @param cor.matrix Observed empirical correlation matrix, or a posterior sample of correlation matrices
#' (a traits x traits x draws array such as \code{stanimal::fit_draws(fit)$corrG}, or an \code{mcmc_sample}).
#' The hypothesis stays a single matrix (or a list of them) and is used for every draw.
#' @param permutations Number of permutations used in significance calculation. The default, \code{NULL},
#' means 1000 for a single matrix and 0 for a posterior sample (see Details).
#' @param MHI Indicates if Modularity Hypothesis Index should be calculated instead of AVG Ratio.
#' @param parallel if TRUE computations are done in parallel. Some foreach back-end must be registered, like doParallel or doMC.
#' @param ... additional arguments passed to MantelCor
#' @param landmark.dim Used if permutations should be performed maintaining landmark structure in geometric morphometric data. Either 2 for 2d data or 3 for 3d data. Default is NULL for non geometric morphometric data.
#' @param withinLandmark Logical. If TRUE within-landmark correlation are used in calculation of correlation. Only used if landmark.dim is passed, default is FALSE.
#' @param perm.matrix Optional matrix of permutations (one per row, as built internally for the list method) used for the Mantel test instead of drawing new ones. Ignored if \code{landmark.dim} is given.
#' @return For a single matrix, a vector with the matrix correlation, significance via Mantel, within- and between module correlation.
#' For a posterior sample, a draws x statistics matrix with one row per draw and the columns \code{rho}, (\code{Probability} only
#' if \code{permutations > 0}) and the AVG statistics. For a list of hypotheses and a posterior sample, a named list
#' (one element per hypothesis) of such draws x statistics matrices.
#' @export
#' @importFrom Matrix bdiag
#' @rdname MantelModTest
#' @references Porto, Arthur, Felipe B. Oliveira, Leila T. Shirai, Valderes Conto, and Gabriel Marroig. 2009. "The Evolution of Modularity in the Mammalian Skull I: Morphological Integration Patterns and Magnitudes." Evolutionary Biology 36 (1): 118-35. doi:10.1007/s11692-008-9038-3.
#' 
#' Modularity and Morphometrics: Error Rates in Hypothesis Testing Guilherme Garcia, Felipe Bandoni de Oliveira, Gabriel Marroig bioRxiv 030874; doi: http://dx.doi.org/10.1101/030874
#' @author Diogo Melo, Guilherme Garcia
#' @seealso \code{\link{MantelCor}},\code{\link{CalcAVG}},\code{\link{TestModularity}}
#' @examples
#' # Create a single modularity hypothesis:
#' hypot = rep(c(1, 0), each = 6)
#' cor.hypot = CreateHypotMatrix(hypot)
#' 
#' # First with an unstructured matrix:
#' un.cor = RandomMatrix(12)
#' MantelModTest(cor.hypot, un.cor)
#' 
#' # Now with a modular matrix:
#' hypot.mask = matrix(as.logical(cor.hypot), 12, 12)
#' mod.cor = matrix(NA, 12, 12)
#' mod.cor[ hypot.mask] = runif(length(mod.cor[ hypot.mask]), 0.8, 0.9) # within-modules
#' mod.cor[!hypot.mask] = runif(length(mod.cor[!hypot.mask]), 0.3, 0.4) # between-modules
#' diag(mod.cor) = 1
#' mod.cor = (mod.cor + t(mod.cor))/2 # correlation matrices should be symmetric
#' 
#' MantelModTest(cor.hypot, mod.cor)
#'
#' # A posterior sample (traits x traits x draws): the posterior of rho and of the AVG statistics
#' sample.cor <- array(replicate(5, mod.cor), c(12, 12, 5))
#' MantelModTest(cor.hypot, sample.cor)
#' @details A posterior sample is analysed draw by draw, and the quantity of interest is the posterior of
#' the matrix correlation and of AVG+, AVG- and the ratio (or MHI), not a p-value per draw. So for a sample
#' \code{permutations} defaults to 0: no permutations are done and there is no \code{Probability} column.
#' If \code{permutations > 0} the column is added. It is, for each draw, the Mantel probability of that draw's
#' correlation against the same set of permutations, shared by all draws and by all hypotheses (this is fast, and
#' differences between draws reflect the matrices and not the permutations). It is the permutation
#' probability given that draw, not a posterior probability. Extra arguments in \code{...} are only used with
#' \code{landmark.dim} and a single matrix. Covariance matrices are not converted, as for a single matrix.
#' @details The list method uses the same set of permutations for every hypothesis (except when \code{landmark.dim} is given, where \code{\link{MantelCor}} is called for each one). Hypotheses with no within-module pairs (all-zero, or modules with a single trait) or with all trait pairs within modules give an undefined correlation, and a warning is issued.
#' @keywords matrixcomparison
#' @keywords matrixcorrelation
#' @keywords manteltest
MantelModTest <- function (cor.hypothesis, cor.matrix, ...) UseMethod("MantelModTest")

#' @rdname MantelModTest
#' @method MantelModTest default
#' @export
MantelModTest.default <- function (cor.hypothesis, cor.matrix,
                                   permutations = NULL, MHI = FALSE, ..., 
                                   landmark.dim = NULL, withinLandmark = FALSE,
                                   perm.matrix = NULL) {
  .check_not_fit(cor.matrix, "cor.matrix")
  if(.is_sample(cor.matrix)) {
    .check_hypothesis(cor.hypothesis)
    prep <- .mod_sample_prepare(cor.matrix, MHI)
    return(.mantel_mod_sample(cor.hypothesis, prep, if(is.null(permutations)) 0 else permutations,
                              MHI, landmark.dim, withinLandmark, perm.matrix))
  }
  if(is.null(permutations)) permutations <- 1000
  .check_hypothesis(cor.hypothesis)
  if(is.null(landmark.dim)){
    mantel.output <- suppressWarnings(
      .mantel_test(cor.matrix, cor.hypothesis, permutations, perm.matrix))
    mantel.output <- c("rho" = mantel.output$statistic, "Probability" = mantel.output$signif)
  } else{
    mantel.output <- MantelCor(cor.matrix, cor.hypothesis, permutations = permutations,
                               MHI, landmark.dim = landmark.dim, withinLandmark = withinLandmark, 
                               mod = TRUE, ...)
  }
  output = c(mantel.output, 
             CalcAVG(cor.hypothesis, cor.matrix, MHI, landmark.dim))
  return (output)
}

# Binary check and the warnings about hypotheses with an undefined correlation.
.check_hypothesis <- function(cor.hypothesis) {
  if(!all(cor.hypothesis == 0 | cor.hypothesis == 1)) stop("modularity hypothesis matrix should be binary")
  pairs <- cor.hypothesis[lower.tri(cor.hypothesis)]
  if(all(pairs == 0))
    warning("Hypothesis has no within-module trait pairs (all zeros or only single-trait modules); the correlation is undefined.")
  else if(all(pairs == 1))
    warning("Hypothesis places all traits in a single module (all ones); the correlation is undefined.")
  invisible(TRUE)
}

# MantelModTest for every draw of a prepared sample (see .mod_sample_prepare):
# a draws x statistics matrix. The permutations (one set, shared by all draws)
# are drawn here unless `perm.matrix` is given.
.mantel_mod_sample <- function(cor.hypothesis, prep, permutations, MHI = FALSE,
                               landmark.dim = NULL, withinLandmark = FALSE,
                               perm.matrix = NULL) {
  avg <- .avg_sample(cor.hypothesis, prep, MHI, landmark.dim)
  low <- lower.tri(cor.hypothesis)
  hyp.low <- cor.hypothesis[low]
  k <- prep$k
  if(is.null(landmark.dim)) {
    keep <- rep(TRUE, length(hyp.low))
    mask <- low
  } else {
    within <- CreateWithinLandMat(k/landmark.dim, landmark.dim)
    mask <- if(withinLandmark) low else (low & !within)
    keep <- mask[low]
  }
  rho <- suppressWarnings(as.vector(cor(t(prep$L[, keep, drop = FALSE]), hyp.low[keep])))
  out <- cbind(rho = rho, avg)
  if(permutations > 0) {
    if(is.null(landmark.dim)) {
      if(is.null(perm.matrix)) perm.matrix <- .mantel_permutations(k, permutations)
      prob <- vapply(seq_len(prep$n), function(i) {
        perm <- .mantel_perm_cor(prep$mats[[i]], hyp.low, low, perm.matrix)
        (sum(perm >= rho[i] - sqrt(.Machine$double.eps)) + 1)/(length(perm) + 1)
      }, numeric(1))
    } else {
      n.land <- k/landmark.dim
      perm.matrix <- t(vapply(seq_len(permutations), function(i)
        as.integer(rep(sample.int(n.land) * landmark.dim, each = landmark.dim) - (landmark.dim-1):0),
        integer(k)))
      prob <- vapply(seq_len(prep$n), function(i) {
        null.vector <- .mantel_perm_cor(cor.hypothesis, prep$mats[[i]][mask], mask, perm.matrix)
        (sum(null.vector >= rho[i] - sqrt(.Machine$double.eps)) + 1)/(permutations + 1)
      }, numeric(1))
    }
    out <- cbind(rho = rho, Probability = prob, avg)
  }
  rownames(out) <- NULL
  out
}

#' @rdname MantelModTest
#' @method MantelModTest list
#' @export
MantelModTest.list <- function (cor.hypothesis, cor.matrix,
                                permutations = NULL, MHI = FALSE, 
                                landmark.dim = NULL, withinLandmark = FALSE,
                                ..., 
                                parallel = FALSE){
  .check_not_fit(cor.matrix, "cor.matrix")
  if(.is_sample(cor.matrix)) {
    if(is.null(permutations)) permutations <- 0
    prep <- .mod_sample_prepare(cor.matrix, MHI)
    perm.matrix <- NULL
    if(is.null(landmark.dim) && permutations > 0) # shared by all hypotheses and draws
      perm.matrix <- .mantel_permutations(prep$k, permutations)
    return(lapply(cor.hypothesis, function(h) {
      .check_hypothesis(h)
      .mantel_mod_sample(h, prep, permutations, MHI, landmark.dim, withinLandmark, perm.matrix)
    }))
  }
  if(is.null(permutations)) permutations <- 1000
  perm.matrix <- NULL
  if(is.null(landmark.dim)) # one set of permutations shared by all hypotheses
    perm.matrix <- .mantel_permutations(nrow(cor.matrix), permutations)
  output <- SingleComparisonMap(cor.hypothesis, cor.matrix,
                                function(x, y) MantelModTest(x, y,
                                                             permutations, MHI, ...,
                                                             landmark.dim = landmark.dim,
                                                             withinLandmark = withinLandmark,
                                                             perm.matrix = perm.matrix),
                                parallel = parallel)
  return(output)
}
