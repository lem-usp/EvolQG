#' Krzanowski common subspaces analysis
#' 
#' Calculates the subspace most similar across a set of covariance matrices.
#' 
#' @param cov.matrices list of covariance matrices, or a list of posterior samples of
#' covariance matrices, one sample per population (see Details).
#' @param k number of dimensions to be retained in calculating the subspace.
#' Must be between 1 and the number of traits. Default is \code{max(1, round(p/2 - 1))}, where p is the number of traits.
#' @param parallel Only used for a list of posterior samples. If TRUE the draws are split into one block
#' per worker of the registered foreach back-end (like doParallel or doMC) and the blocks are run in
#' parallel. Worth using with many traits, where the eigen decompositions dominate the time.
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
KrzSubspace <- function(cov.matrices, k = NULL, parallel = FALSE){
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
    return(.krz_subspace_sample(cov.matrices, k, parallel))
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

# A sample as a bare traits x traits x draws array of doubles.
.sample_array <- function(x, arg = "x") {
  first <- .sample_layout(x, arg) == "draws_first"
  x <- unclass(x)
  if (first) x <- aperm(x, c(2, 3, 1))
  storage.mode(x) <- "double"
  x
}

# The shared subspace matrix H of every draw (traits x traits x draws), and with
# full = TRUE the eigenvalues, eigenvectors and squared cosines as well. `arrays`
# is a list of traits x traits x draws arrays, one per population. The work is
# done in C++ (.krz_sample_cpp). With parallel = TRUE the draws are split into
# one block per worker of the registered foreach backend.
.krz_draws <- function(arrays, k, full = TRUE, parallel = FALSE) {
  n <- dim(arrays[[1]])[3]
  workers <- if (isTRUE(parallel) && requireNamespace("foreach", quietly = TRUE))
    foreach::getDoParWorkers() else 1L
  if (!isTRUE(parallel) || workers < 2L || n < 2L * workers)
    return(.krz_sample_cpp(arrays, k, full))
  blocks <- split(seq_len(n), cut(seq_len(n), workers, labels = FALSE))
  parts <- .evq_lapply(blocks, function(index)
    .krz_sample_cpp(lapply(arrays, function(a) a[, , index, drop = FALSE]), k, full),
    parallel = TRUE)
  p <- dim(arrays[[1]])[1]
  m <- length(arrays)
  bind <- function(name, d) array(unlist(lapply(parts, `[[`, name), use.names = FALSE), d)
  out <- list(H = bind("H", c(p, p, n)))
  if (full) {
    out$values <- do.call(rbind, lapply(parts, `[[`, "values"))
    out$vectors <- bind("vectors", c(p, k, n))
    # draws are the first dimension of cos2: bind along it
    out$cos2 <- aperm(array(unlist(lapply(parts, function(x) aperm(x$cos2, c(2, 3, 1))),
                                   use.names = FALSE), c(m, k, n)), c(3, 1, 2))
  }
  out
}

# The variance of every H along the eigenvectors of the average H (Aguirre et al. 2014).
.krz_H_val_draws <- function(H) {
  avgH <- rowMeans(H, dims = 2)
  avgH.vec <- eigen(avgH, symmetric = TRUE)$vectors
  list(avgH = avgH, H_val = .krz_H_val_cpp(H, avgH.vec))
}

# cov.matrices: list of samples, one per population.
.krz_subspace_sample <- function(cov.matrices, k, parallel = FALSE) {
  n.draws <- vapply(cov.matrices, .n_draws, numeric(1))
  if (length(unique(n.draws)) != 1L)
    stop("all samples in the list must have the same number of draws (they have ",
         paste(n.draws, collapse = ", "), ").", call. = FALSE)
  arrays <- lapply(cov.matrices, .sample_array, arg = "cov.matrices")
  p <- dim(arrays[[1]])[1]
  if (any(vapply(arrays, function(a) dim(a)[1], numeric(1)) != p))
    stop("all samples in the list must have the same number of traits.", call. = FALSE)
  if (is.null(k))
    k <- max(1, round(p/2 - 1))
  .check_krz_k(k, p)
  n <- n.draws[[1]]
  traits <- dimnames(arrays[[1]])[[1]]
  ids <- names(cov.matrices)
  if (is.null(ids)) ids <- paste0("m", seq_along(cov.matrices))
  edim <- paste0("e", seq_len(k))

  res <- .krz_draws(arrays, k, full = TRUE, parallel = parallel)
  val <- .krz_H_val_draws(res$H)
  H <- res$H
  dimnames(H) <- list(traits, traits, NULL)
  if (inherits(cov.matrices[[1]], "mcmc_sample") ||
      .sample_layout(cov.matrices[[1]]) == "draws_first") {
    H <- aperm(H, c(3, 1, 2))
    if (inherits(cov.matrices[[1]], "mcmc_sample")) class(H) <- "mcmc_sample"
  }
  # clamp: rounding can put the squared cosine slightly outside [0, 1]
  angles <- array(acos(sqrt(pmin(1, pmax(0, res$cos2)))) * (180/pi),
                  c(n, length(arrays), k), dimnames = list(NULL, ids, edim))
  list(H = H,
       k_eVals_H = matrix(res$values, n, k, dimnames = list(NULL, edim)),
       k_eVec_H = array(res$vectors, c(p, k, n), dimnames = list(traits, edim, NULL)),
       k_angles = angles,
       avgH = matrix(val$avgH, p, p, dimnames = list(traits, traits)),
       H_val = matrix(val$H_val, n, p, dimnames = list(NULL, seq_len(p))))
}

.check_krz_k <- function(k, p) {
  if (!is.numeric(k) || length(k) != 1 || is.na(k) || k < 1 || k != round(k))
    stop("k must be a single positive integer.", call. = FALSE)
  if (k > p)
    stop("k (", k, ") cannot be larger than the number of traits (", p, ").", call. = FALSE)
  invisible(TRUE)
}
