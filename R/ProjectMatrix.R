#' Project Covariance Matrix
#'
#' This function projects a given covariance matrix into the basis provided by an eigentensor decomposition.
#'
#' @param matrix A symmetric covariance matrix for k traits, or a posterior sample of
#' covariance matrices (a traits x traits x draws array such as \code{stanimal::fit_draws(fit)$G},
#' or an \code{mcmc_sample}).
#' @param etd Eigentensor decomposition of m covariance matrices for k traits
#' (obtained from \code{\link{EigenTensorDecomposition}})
#' 
#' @return For a sample, a draws x eigentensors matrix with the scores of each draw, in draw order
#' and with the eigentensors as column names. Each row equals the vector returned for that draw's matrix.
#' Otherwise, vector of scores of given covariance matrix onto eigentensor basis. The scores are the
#' Frobenius products of the eigentensors with the log-centered matrix, as in the \code{projection}
#' of \code{\link{EigenTensorDecomposition}}, and \code{\link{RevertMatrix}} is its inverse.
#' 
#' @details The mean, its inverse square root and the eigentensors are prepared once and
#' reused for every draw. No random numbers are used.
#'
#' @references Basser P. J., Pajevic S. 2007. Spectral decomposition of a 4th-order 
#' covariance tensor: Applications to diffusion tensor MRI. Signal Processing. 87:220-236.
#' @references Hine E., Chenoweth S. F., Rundle H. D., Blows M. W. 2009. Characterizing 
#' the evolution of genetic variance using genetic covariance tensors. Philosophical 
#' transactions of the Royal Society of London. Series B, Biological sciences. 364:1567-78.
#' 
#' @author Guilherme Garcia, Diogo Melo
#' @seealso \code{\link{EigenTensorDecomposition}}, \code{\link{RevertMatrix}}
#' 
#' @examples
#' # a posterior sample projected onto the eigentensors of three populations
#' k <- 4; n <- 10
#' draws <- function() array(replicate(n, RandomMatrix(k, 1, 1, 5)), c(k, k, n))
#' pops <- list(popA = draws(), popB = draws(), popC = draws())
#' etd <- EigenTensorDecomposition(simplify2array(lapply(pops, function(x) MeanMatrix(x))))
#' dim(ProjectMatrix(pops$popA, etd))
#'
#' # this function is useful for projecting posterior samples for a set of 
#' # covariance matrices onto the eigentensor decomposition done 
#' # on their estimated means
#' \donttest{
#' data(dentus)
#' 
#' dentus.models <- dlply(dentus, .(species), lm, 
#'                        formula = cbind(humerus, ulna, femur, tibia) ~ 1)
#'
#' dentus.matrices <- llply(dentus.models, BayesianCalculateMatrix, samples = 100)
#'
#' dentus.post.vcv <- laply(dentus.matrices, function (L) L $ Ps)
#' dentus.post.vcv <- aperm(dentus.post.vcv, c(3, 4, 1, 2))
#' 
#' dentus.mean.vcv <- aaply(dentus.post.vcv, 3, MeanMatrix)
#' dentus.mean.vcv <- aperm(dentus.mean.vcv, c(2, 3, 1))
#' 
#' dentus.mean.etd <- EigenTensorDecomposition(dentus.mean.vcv)
#' dentus.mean.proj <- data.frame('species' = LETTERS [1:5], dentus.mean.etd $ projection)
#' 
#' dentus.post.proj <- adply(dentus.post.vcv, c(3, 4), ProjectMatrix, etd = dentus.mean.etd)
#' colnames(dentus.post.proj) [1:2] <- c('species', 'sample')
#' levels(dentus.post.proj $ species) <- LETTERS[1:5]
#'
#' require(ggplot2)
#' ggplot() +
#'   geom_point(aes(x = ET1, y = ET2, color = species), 
#'      data = dentus.mean.proj, shape = '+', size = 8) +
#'   geom_point(aes(x = ET1, y = ET2, color = species), 
#'      data = dentus.post.proj, shape = '+', size = 3) +
#'   theme_bw()
#' }
#'
#' @export
#' 
ProjectMatrix <-
  function (matrix, etd)
  {
    .check_not_fit(matrix, "matrix")
    .check_not_fit(etd, "etd")
    mean.is <- .sym_matfun (etd $ mean.sqrt, function (l) 1 / l)
    k <- dim(etd $ matrices)[1]
    et.mat <- matrix (etd $ matrices, k * k)
    one <- function (mat) {
      log.center.mat <- .sym_logm (mean.is %*% mat %*% mean.is)
      as.vector (crossprod (et.mat, as.vector (log.center.mat)))
    }
    if (.is_sample(matrix)) {
      scores <- vapply(.sample_list(matrix, arg = "matrix"), one, numeric(ncol(et.mat)))
      scores <- matrix(scores, ncol = length(scores) / ncol(et.mat))
      scores <- t(scores)
      dimnames(scores) <- list(NULL, dimnames (etd $ matrices) [[3]])
      return(scores)
    }
    projection <- one (matrix)
    names (projection) <- dimnames (etd $ matrices) [[3]]
    projection
  }
