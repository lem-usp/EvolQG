#' Krzanowski common subspaces analysis
#' 
#' Calculates the subspace most similar across a set of covariance matrices.
#' 
#' @param cov.matrices list of covariance matrices, or a list of posterior samples of
#' covariance matrices, one sample per population (see Details).
#' @param k number of dimensions to be retained in calculating the subspace.
#' Must be between 1 and the number of traits. Default is \code{max(1, round(p/2 - 1))}, where p is the number of traits.
#' @return H shared space matrix
#' @return k_eVals_H eigen values for shared space matrix, maximum value for each is the number of matrices, representing a fully shared direction
#' @return k_eVec_H eigen vectors of shared space matrix (a p x k matrix)
#' @return k_angles data frame with the angles (in degrees) between each population subspace and each eigen vector of shared space matrix
#' @details
#' \strong{Posterior samples.} \code{cov.matrices} can be a named list of
#' posterior samples, one per population, all with the same number of draws:
#' traits x traits x draws arrays as returned by \code{stanimal::fit_draws(fit)$G}, or
#' \code{mcmc_sample} objects (draws x traits x traits), or a mix of both layouts.
#' Draw i of every population is compared together, so the analysis is done once per
#' draw and the result is a posterior. The result is a list with
#' \itemize{
#'   \item \code{H}: the sample of H matrices, in the layout of the first population's sample.
#'   \item \code{k_eVals_H}: draws x k matrix with the eigenvalues of H, the posterior of the
#'   eigenvalues, one column (\code{e1}, \code{e2}, ...) per dimension.
#'   \item \code{k_eVec_H}: p x k x draws array with the eigenvectors of H. Eigenvectors have an
#'   arbitrary sign and can change order between draws, so they are not aligned. Summarise them with
#'   sign-invariant quantities such as \code{k_angles} or \code{H_val}.
#'   \item \code{k_angles}: draws x populations x k array of angles in degrees.
#'   \item \code{avgH}: the mean of the H matrices over draws.
#'   \item \code{H_val}: draws x p matrix with the variance of each draw's H along the
#'   eigenvectors of \code{avgH}, the quantity of Aguirre et al. 2014 for credible intervals
#'   on the shared directions. It is the same as the \code{observed} element of
#'   \code{\link{KrzSubspaceBootstrap}}.
#' }
#' Each draw gives exactly what \code{KrzSubspace} gives for that draw's list of matrices.
#' No random numbers are used.
#'
#' To plot the posterior with \code{\link{KrzSubspaceDataFrame}} and \code{\link{PlotKrzSubspace}},
#' which expect a list with \code{observed} and \code{random} matrices, use
#' \code{list(observed = res$H_val, random = null)}, where \code{null} is the \code{random}
#' element of a \code{KrzSubspaceBootstrap} run or any draws x p matrix of null values.
#' @note can be used to implement the Bayesian comparison from Aguirre et al. 2014
#' @references Aguirre, J. D., E. Hine, K. McGuigan, and M. W. Blows. "Comparing G: multivariate analysis of genetic variation in multiple populations." Heredity 112, no. 1 (2014): 21-29.
#' @export
#' @examples 
#' data(dentus)
#' dentus.matrices = dlply(dentus, .(species), function(x) cov(x[-5]))
#' KrzSubspace(dentus.matrices, k = 2)
#' 
#' # a posterior sample of covariance matrices for each of three populations
#' k <- 4; n <- 20
#' draws <- function() array(replicate(n, RandomMatrix(k, 1, 1, 5)), c(k, k, n))
#' post <- list(popA = draws(), popB = draws(), popC = draws())
#' krz <- KrzSubspace(post, k = 2)
#' apply(krz$k_eVals_H, 2, quantile, c(0.025, 0.975))
#'
#' \dontrun{
#' # The method in Aguirre et al. 2014 can de implemented using this function as follows:
#' 
#' #Random input data with dimensions traits x traits x populations x MCMCsamples:
#' cov.matrices = aperm(aaply(1:10, 1, function(x) laply(RandomMatrix(6, 40,                    
#'                                                       variance = runif(6,1, 10)), 
#'                            identity)), 
#'                      c(3, 4, 1, 2))
#'    
#' Hs = alply(cov.matrices, 4, function(x) alply(x, 3)) |> llply(function(x) KrzSubspace(x, 3)$H)
#' avgH = Reduce("+", Hs)/length(Hs)
#' avgH.vec <- eigen(avgH)$vectors
#' MCMC.H.val = laply(Hs, function(mat) diag(t(avgH.vec) %*% mat %*% avgH.vec))
#' 
#' # 95% intervals for variation in shared subspace directions
#' apply(MCMC.H.val, 2, quantile, c(0.025, 0.975))
#' }
KrzSubspace <- function(cov.matrices, k = NULL){
  .check_not_fit(cov.matrices, "cov.matrices")
  if (.is_sample(cov.matrices))
    stop("`cov.matrices` is a single sample of matrices. The subspace comparison needs several ",
         "populations: pass a list with one sample per population, e.g. list(popA = G_A, popB = G_B).",
         call. = FALSE)
  if (is.list(cov.matrices) && any(vapply(cov.matrices, .is_sample, logical(1)))) {
    if (!.is_sample_list(cov.matrices))
      stop("`cov.matrices` mixes samples and single matrices: every element must be a sample ",
           "of matrices with the same number of draws, or every element a single matrix.",
           call. = FALSE)
    return(.krz_subspace_sample(cov.matrices, k))
  }
  .krz_subspace_one(cov.matrices, k)
}

# Shared subspace analysis of one list of matrices. Returns the pieces as plain
# numbers, so that the single-set and the sample versions share the computation.
.krz_core <- function(cov.matrices, k) {
  AA_T <- lapply(cov.matrices, function(x) {
    A <- eigen(x, symmetric = TRUE)$vectors[, seq_len(k), drop = FALSE]
    tcrossprod(A)
  })
  H <- Reduce("+", AA_T)
  eigen_H <- eigen(H, symmetric = TRUE)
  b <- eigen_H$vectors[, seq_len(k), drop = FALSE]
  angles <- t(vapply(AA_T, function(AA_Ti) {
    # clamp: rounding can put the cosine slightly outside [0, 1]
    acos(sqrt(pmin(1, pmax(0, colSums(b * (AA_Ti %*% b)))))) * (180/pi)
  }, numeric(k)))
  list(H = H, values = eigen_H$values[seq_len(k)], vectors = b,
       angles = matrix(angles, nrow = length(AA_T), ncol = k))
}

.krz_default_k <- function(cov.matrices, k) {
  p <- nrow(cov.matrices[[1]])
  if (is.null(k))
    k <- max(1, round(p/2 - 1))
  .check_krz_k(k, p)
  k
}

.krz_subspace_one <- function(cov.matrices, k) {
  k <- .krz_default_k(cov.matrices, k)
  r <- .krz_core(cov.matrices, k)
  ids <- names(cov.matrices)
  if (is.null(ids)) ids <- paste0("m", seq_along(cov.matrices))
  angles <- data.frame(ids, r$angles, stringsAsFactors = FALSE)
  colnames(angles) <- c(".id", paste0("e", seq_len(k)))
  list(H = r$H,
       k_eVals_H = r$values,
       k_eVec_H = r$vectors,
       k_angles = angles)
}

# cov.matrices: list of samples, one per population.
.krz_subspace_sample <- function(cov.matrices, k) {
  by.draw <- .sample_list_by_draw(cov.matrices)
  k <- .krz_default_k(by.draw[[1]], k)
  n <- length(by.draw)
  p <- nrow(by.draw[[1]][[1]])
  traits <- rownames(by.draw[[1]][[1]])
  ids <- names(cov.matrices)
  if (is.null(ids)) ids <- paste0("m", seq_along(cov.matrices))
  edim <- paste0("e", seq_len(k))
  res <- lapply(by.draw, .krz_core, k = k)

  Hs <- lapply(res, `[[`, "H")
  H <- .restore_sample(lapply(Hs, function(h) { dimnames(h) <- list(traits, traits); h }),
                       cov.matrices[[1]])
  values <- matrix(unlist(lapply(res, `[[`, "values"), use.names = FALSE), n, k, byrow = TRUE,
                   dimnames = list(NULL, edim))
  vectors <- array(unlist(lapply(res, `[[`, "vectors"), use.names = FALSE), c(p, k, n),
                   dimnames = list(traits, edim, NULL))
  angles <- aperm(array(unlist(lapply(res, `[[`, "angles"), use.names = FALSE),
                        c(length(ids), k, n), dimnames = list(ids, edim, NULL)), c(3, 1, 2))
  avgH <- Reduce("+", Hs) / n
  dimnames(avgH) <- list(traits, traits)
  avgH.vec <- eigen(avgH, symmetric = TRUE)$vectors
  H_val <- t(vapply(Hs, function(h) colSums(avgH.vec * (h %*% avgH.vec)), numeric(p)))
  H_val <- matrix(H_val, n, p, dimnames = list(NULL, seq_len(p)))
  list(H = H, k_eVals_H = values, k_eVec_H = vectors, k_angles = angles,
       avgH = avgH, H_val = H_val)
}

.check_krz_k <- function(k, p) {
  if (!is.numeric(k) || length(k) != 1 || is.na(k) || k < 1 || k != round(k))
    stop("k must be a single positive integer.", call. = FALSE)
  if (k > p)
    stop("k (", k, ") cannot be larger than the number of traits (", p, ").", call. = FALSE)
  invisible(TRUE)
}

# Shared subspace matrix H only, without the angles computed by KrzSubspace().
.krz_H <- function(cov.matrices, k) {
  Reduce("+", lapply(cov.matrices, function(x)
    tcrossprod(eigen(x, symmetric = TRUE)$vectors[, seq_len(k), drop = FALSE])))
}
