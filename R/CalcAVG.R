#' Calculates mean correlations within- and between-modules
#'
#' Uses a binary correlation matrix as a mask to calculate average within- and between-module
#' correlations. Also calculates the ratio between them and the Modularity Hypothesis Index.
#' @param cor.hypothesis Hypothetical correlation matrix, with 1s within-modules and 0s between modules
#' @param cor.matrix Observed empirical correlation matrix, or a posterior sample of correlation matrices: a
#' traits x traits x draws array such as \code{stanimal::fit_draws(fit)$corrG}, or an \code{mcmc_sample}.
#' The hypothesis is always a single matrix and is used for every draw.
#' @param MHI Indicates if Modularity Hypothesis Index should be calculated instead of AVG Ratio.
#' @param landmark.dim Used if within-landmark correlations are to be excluded in geometric morphometric data. Either 2 for 2d data or 3 for 3d data. Default is NULL for non geometric morphomotric data.
#' @details The Modularity Hypothesis Index (MHI) is defined here as
#' \code{(AVG+ - AVG-)} divided by the standard deviation of the eigenvalues of
#' \code{cor.matrix} (\code{CalcEigenVar(cor.matrix, sd = TRUE, rel = FALSE)}), that is,
#' the difference between within- and between-module correlations scaled by the
#' overall integration of the matrix. With \code{MHI = FALSE} the AVG Ratio
#' \code{AVG+ / AVG-} is returned instead.
#' A covariance matrix is not converted, here or in a sample: the means are taken over the entries as given.
#' @return a named vector with the mean correlations and derived statistics. For a posterior sample, a
#' draws x statistics matrix with the same column names, one row per draw.
#' @export
#' @examples
#' # Module vectors
#' modules = matrix(c(rep(c(1, 0, 0), each = 5),
#'                    rep(c(0, 1, 0), each = 5),
#'                    rep(c(0, 0, 1), each = 5)), 15)
#'
#' # Binary modular matrix
#' cor.hypot = CreateHypotMatrix(modules)[[4]]
#'
#' # Modular correlation matrix
#' hypot.mask = matrix(as.logical(cor.hypot), 15, 15)
#' mod.cor = matrix(NA, 15, 15)
#' mod.cor[ hypot.mask] = runif(length(mod.cor[ hypot.mask]), 0.8, 0.9) # within-modules
#' mod.cor[!hypot.mask] = runif(length(mod.cor[!hypot.mask]), 0.3, 0.4) # between-modules
#' diag(mod.cor) = 1
#' mod.cor = (mod.cor + t(mod.cor))/2 # correlation matrices should be symmetric
#'
#' CalcAVG(cor.hypot, mod.cor)
#' CalcAVG(cor.hypot, mod.cor, MHI = TRUE)
#'
#' # A posterior sample (traits x traits x draws): one row per draw
#' sample.cor <- array(replicate(5, mod.cor), c(15, 15, 5))
#' CalcAVG(cor.hypot, sample.cor)
CalcAVG <- function(cor.hypothesis, cor.matrix, MHI = TRUE, landmark.dim = NULL){
  .check_not_fit(cor.matrix, "cor.matrix")
  if(.is_sample(cor.matrix))
    return(.avg_sample(cor.hypothesis, .mod_sample_prepare(cor.matrix, MHI), MHI, landmark.dim))
  if(!all(cor.hypothesis == 0 | cor.hypothesis == 1)) stop("modularity hypothesis matrix should be binary")
  if(!is.null(landmark.dim)){
    if(!any(landmark.dim == c(2, 3))) stop("landmark.dim should be either 2 or 3 dimensions")
    num.traits = dim(cor.matrix)[1]
    n.land = num.traits/landmark.dim
    withinLandMat = CreateWithinLandMat(n.land, landmark.dim)
    cor.hypothesis[withinLandMat] = 2
  }
  index <- cor.hypothesis[lower.tri(cor.hypothesis)]
  avg.plus  <- mean (cor.matrix [lower.tri(cor.matrix)] [index == 1])
  avg.minus <- mean (cor.matrix [lower.tri(cor.matrix)] [index == 0])
  if(MHI){
    avg.index <- (avg.plus - avg.minus)/CalcEigenVar(cor.matrix,sd = TRUE,rel=FALSE)
    output <- c(avg.plus, avg.minus, avg.index)
    names(output) <- c("AVG+", "AVG-", "MHI")
  } else{
    avg.ratio <- avg.plus / avg.minus
    output <- c(avg.plus, avg.minus, avg.ratio)
    names(output) <- c("AVG+", "AVG-", "AVG Ratio")
  }
  if(!is.null(landmark.dim)){
    output = c(output, mean (cor.matrix [lower.tri(cor.matrix)] [index == 2]))
    names(output)[length(output)] = "AVG within landmark"
  }
  return(output)
}

# The parts of a sample that every hypothesis needs, computed once: the lower
# triangle of every draw (draws x pairs), the standard deviation of the
# eigenvalues of every draw (only for MHI) and the draws themselves.
.mod_sample_prepare <- function(cor.matrix, MHI = FALSE) {
  mats <- .sample_list(cor.matrix, arg = "cor.matrix")
  low <- lower.tri(mats[[1]])
  list(mats = mats, k = nrow(mats[[1]]), n = length(mats),
       L = do.call(rbind, lapply(mats, function(m) m[low])),
       ev = if (MHI) vapply(mats, CalcEigenVar, numeric(1), sd = TRUE, rel = FALSE))
}

# CalcAVG for every draw at once: a draws x statistics matrix.
.avg_sample <- function(cor.hypothesis, prep, MHI = TRUE, landmark.dim = NULL) {
  if(!all(cor.hypothesis == 0 | cor.hypothesis == 1)) stop("modularity hypothesis matrix should be binary")
  if(!is.null(landmark.dim)){
    if(!any(landmark.dim == c(2, 3))) stop("landmark.dim should be either 2 or 3 dimensions")
    cor.hypothesis[CreateWithinLandMat(prep$k/landmark.dim, landmark.dim)] = 2
  }
  index <- cor.hypothesis[lower.tri(cor.hypothesis)]
  mean.of <- function(j) rowMeans(prep$L[, index == j, drop = FALSE])
  avg.plus <- mean.of(1)
  avg.minus <- mean.of(0)
  if(MHI) {
    if(is.null(prep$ev)) stop("internal error: eigenvalue summary was not prepared")
    out <- cbind(avg.plus, avg.minus, (avg.plus - avg.minus)/prep$ev)
    colnames(out) <- c("AVG+", "AVG-", "MHI")
  } else {
    out <- cbind(avg.plus, avg.minus, avg.plus/avg.minus)
    colnames(out) <- c("AVG+", "AVG-", "AVG Ratio")
  }
  if(!is.null(landmark.dim)) out <- cbind(out, "AVG within landmark" = mean.of(2))
  rownames(out) <- NULL
  out
}
