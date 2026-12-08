#' Matrix Compare
#'
#' Compare two matrices using all available methods. Currently RandomSkewers, MantelCor, KrzCor and PCASimilarity
#'
#' @param cov.x covariance or correlation matrix, or a posterior sample of them (a traits x traits x
#' draws array as returned by \code{stanimal::fit_draws}, or an \code{mcmc_sample})
#' @param cov.y covariance or correlation matrix, or a posterior sample. Two samples are paired draw by
#' draw and need the same number of draws. A single matrix is compared with every draw of a sample.
#' @param id name of the comparison column
#' @param baseline Only used when both arguments are posterior samples. If TRUE (the default) the
#' same correlations are also computed within each sample, every draw against another draw of its
#' own sample, and returned in the columns \code{within.x} and \code{within.y}.
#' @return data.frame of comparisons. For a sample, one data.frame with one row per draw and
#' method: a column \code{draw} (1, 2, ...), the column \code{correlation}, for two samples the
#' baseline columns \code{within.x} and \code{within.y}, and the method column named \code{id}.
#' @details For a posterior sample only the four correlations are returned. The probabilities of the
#' single matrix result come from a permutation test (Mantel) and from a null distribution of random
#' vectors (random skewers). They test one pair of matrices and are not posterior quantities, so they
#' are not computed for each draw. The Mantel row is the matrix correlation (\code{\link{MatrixCor}})
#' of the correlation matrices. The random skewers of all draws use the same 10000 random vectors,
#' drawn once per call, so differences between draws reflect the matrices and not the vectors.
#'
#' The similarity between two posterior draws is lower than the similarity between the matrices they
#' estimate. The columns \code{within.x} and \code{within.y} give the values expected when the two
#' matrices are the same, see \code{\link{posterior_comparison}}.
#' @export
#' @examples
#'
#' cov.x = RandomMatrix(10, 1, 1, 10)
#' cov.y = RandomMatrix(10, 1, 10, 20)
#' MatrixCompare(cov.x, cov.y)
#'
#' # posterior samples (traits x traits x draws)
#' x <- array(replicate(3, RandomMatrix(5, 1, 1, 5)), c(5, 5, 3))
#' y <- array(replicate(3, RandomMatrix(5, 1, 1, 5)), c(5, 5, 3))
#' MatrixCompare(x, y)

MatrixCompare <- function(cov.x, cov.y, id = '.id', baseline = TRUE){
  .check_not_fit(cov.x, "cov.x")
  .check_not_fit(cov.y, "cov.y")
  if(.is_sample(cov.x) || .is_sample(cov.y))
    return(.matrix_compare_sample(cov.x, cov.y, id, baseline))
  .matrix_compare_one(cov.x, cov.y, id)
}

# The four correlations for every draw. One set of random vectors is shared by
# all draws, and no probabilities are computed (see Details in ?MatrixCompare).
# For two samples the same correlations within each sample are added as a baseline.
.matrix_compare_sample <- function(cov.x, cov.y, id, baseline = TRUE, num.vectors = 10000){
  traits <- .n_sample_traits(if(.is_sample(cov.x)) cov.x else cov.y)
  setup <- .rs_setup(traits, num.vectors)
  response <- function(m) .unit_columns(m %*% setup$skewers)
  lower <- function(m) { m <- cov2cor(m); m[lower.tri(m)] }
  # draws x methods matrix of correlations
  correlations <- function(cov.x, cov.y){
    # a single matrix is the same for every draw: its response and correlations are computed once
    fixed <- function(m) if(.is_sample(m)) NULL else list(response = response(m), lower = lower(m))
    fixed.x <- fixed(cov.x)
    fixed.y <- fixed(cov.y)
    one <- function(x, y){
      rx <- if(is.null(fixed.x)) response(x) else fixed.x$response
      ry <- if(is.null(fixed.y)) response(y) else fixed.y$response
      lx <- if(is.null(fixed.x)) lower(x) else fixed.x$lower
      ly <- if(is.null(fixed.y)) lower(y) else fixed.y$lower
      c(RS = mean(colSums(rx * ry)), Mantel = cor(lx, ly),
        Krz = KrzCor(x, y)[[1]], PCA = PCAsimilarity(x, y)[[1]])
    }
    do.call(rbind, .sample_pair_stat(cov.x, cov.y, one, simplify = FALSE, args = c("cov.x", "cov.y")))
  }
  res <- correlations(cov.x, cov.y)
  out <- data.frame(draw = rep(seq_len(nrow(res)), each = ncol(res)),
                    correlation = as.vector(t(res)), stringsAsFactors = FALSE)
  if(isTRUE(baseline) && .is_sample(cov.x) && .is_sample(cov.y) && nrow(res) > 1L){
    out$within.x <- as.vector(t(correlations(cov.x, .rotate_sample(cov.x))))
    out$within.y <- as.vector(t(correlations(cov.y, .rotate_sample(cov.y))))
  }
  out[id] <- rep(colnames(res), nrow(res))
  out
}

.matrix_compare_one <- function(cov.x, cov.y, id){
  RS <- RandomSkewers(cov.x, cov.y)[1:2]
  Mantel <- MantelCor(cov2cor(cov.x), cov2cor(cov.y))
  Krz <- c(KrzCor(cov.x, cov.y), NA)
  PCA <- c(PCAsimilarity(cov.x, cov.y), NA)
  output <- data.frame(rbind(RS, Mantel, Krz, PCA))
  output[id] = rownames(output)
  return(output)
}
