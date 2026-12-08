#' Eigentensor Decomposition 
#' 
#' This function performs eigentensor decomposition on a set of covariance matrices.
#'
#' @param matrices k x k x m array of m covariance matrices with k traits, a list of
#' m matrices, an \code{mcmc_sample}, or a list of posterior samples (see Details);
#' @param return.projection Should we project covariance matrices into estimated eigentensors? Defaults to TRUE
#' @param ... additional arguments for methods, passed to \code{\link{MeanMatrix}}. For a list of
#' posterior samples, \code{parallel = TRUE} runs the draws in parallel (a foreach backend must be registered).
#' @return List with the following components:
#' @return mean mean covariance matrices used to center the sample (obtained from \code{\link{MeanMatrix}})
#' @return mean.sqrt square root of mean matrix (saved for use in other functions, 
#' such as \code{\link{ProjectMatrix}} and \code{\link{RevertMatrix}})
#' @return values vector of ordered eigenvalues associated with eigentensors;
#' @return matrices array of eigentensor in matrix form;
#' @return projection matrix of unstandardized projected covariance matrices over eigentensors.
#' @return For a list of posterior samples, a list with \code{draws}, a list with one decomposition
#' (the list above) per draw, and \code{values}, the draws x tensors matrix of their eigenvalues
#' (\code{NULL} if the number of tensors differs between draws).
#' 
#' @details The number of estimated eigentensors is the minimum between the number of data points (m) minus one and 
#' the number of independent variables (k(k + 1)/2), in a similar manner to the usual 
#' principal component analysis.
#'
#' All computations are done in the affine-invariant (log-Euclidean) space around the Riemannian mean
#' of the matrices: each matrix A is mapped to \eqn{\log(M^{-1/2} A M^{-1/2})}, with M the mean from
#' \code{\link{MeanMatrix}}, and the covariance tensor Sigma of these log-centered matrices
#' is decomposed. The eigentensors are therefore orthonormal (Frobenius norm) symmetric matrices in
#' this space, the eigenvalues are the variances of the projections, and the projections are
#' uncorrelated PCA-like scores (they have mean zero, since the mean is the Karcher mean).
#' \code{\link{ProjectMatrix}} and \code{\link{RevertMatrix}} move between matrices and scores in
#' this same space. (Versions before 1.0 built Sigma from the raw matrix elements, but projected
#' log-centered matrices, so values, tensors and scores did not correspond to each other.)
#' 
#' \strong{Posterior samples.} A k x k x m array is the layout of a posterior sample from
#' stanimal, and it always meant m matrices to decompose together. That is unchanged: a single
#' sample, such as \code{stanimal::fit_draws(fit)$G}, gives one decomposition of its draws, a
#' legitimate way to describe the variation of one posterior. An \code{mcmc_sample} (draws first) is
#' treated the same way, as its draws.
#'
#' To compare populations, pass a named list with one sample per population (arrays or
#' \code{mcmc_sample} objects, all with the same number of draws). Draw i of every population is
#' decomposed together, so each draw gives a decomposition of the populations. The result is a list
#' with \code{draws}, the decompositions in draw order, and \code{values}, the draws x tensors
#' matrix of eigenvalues. Eigentensors have an arbitrary sign and can swap order between draws
#' when eigenvalues are close, and they are not aligned across draws, so compare the eigenvalues,
#' or sign-invariant quantities, not individual eigentensors. Each decomposition equals the one
#' obtained by calling the function on the list of that draw's matrices. No random numbers are used.
#'
#' @references Basser P. J., Pajevic S. 2007. Spectral decomposition of a 4th-order 
#' covariance tensor: Applications to diffusion tensor MRI. Signal Processing. 87:220-236.
#' @references Hine E., Chenoweth S. F., Rundle H. D., Blows M. W. 2009. Characterizing 
#' the evolution of genetic variance using genetic covariance tensors. Philosophical 
#' transactions of the Royal Society of London. Series B, Biological sciences. 364:1567-78.
#' 
#' @author Guilherme Garcia, Diogo Melo
#' @seealso \code{\link{ProjectMatrix}}, \code{\link{RevertMatrix}}
#' 
#' @examples 
#' data(dentus)
#'
#' dentus.vcv <- daply (dentus, .(species), function(x) cov(x[,-5]))
#'
#' dentus.vcv <- aperm(dentus.vcv, c(2, 3, 1))
#'
#' dentus.etd <- EigenTensorDecomposition(dentus.vcv, TRUE)
#'
#' # Plot some results
#' oldpar <- par(mfrow = c(1,2))  
#' plot(dentus.etd $ values, pch = 20, type = 'b', ylab = 'Eigenvalue')
#' plot(dentus.etd $ projection [, 1:2], pch = 20, 
#'      xlab = 'Eigentensor 1', ylab = 'Eigentensor 2')
#' text(dentus.etd $ projection [, 1:2],
#'      labels = rownames (dentus.etd $ projection), pos = 2)
#' par(oldpar)  
#' 
#' # a posterior sample for each of three populations: one decomposition per draw
#' k <- 4; n <- 10
#' draws <- function() array(replicate(n, RandomMatrix(k, 1, 1, 5)), c(k, k, n))
#' post <- list(popA = draws(), popB = draws(), popC = draws())
#' etd.post <- EigenTensorDecomposition(post)
#' dim(etd.post$values)
#'
#' \donttest{
#' # we can also deal with posterior samples of covariance matrices using plyr
#' 
#' dentus.models <- dlply(dentus, .(species), 
#'                        lm, formula = cbind(humerus, ulna, femur, tibia) ~ 1)
#'
#' dentus.matrices <- llply(dentus.models, BayesianCalculateMatrix, samples = 100)
#'
#' dentus.post.vcv <- laply(dentus.matrices, function (L) L $ Ps)
#'
#' dentus.post.vcv <- aperm(dentus.post.vcv, c(3, 4, 1, 2))
#'
#' # this will perform one eigentensor decomposition for each set of posterior samples
#' dentus.post.etd <- alply(dentus.post.vcv, 4, EigenTensorDecomposition)
#' 
#' # which would allow us to observe the posterior 
#' # distribution of associated eigenvalues, for example
#' dentus.post.eval <- laply (dentus.post.etd, function (L) L $ values)
#' 
#' boxplot(dentus.post.eval, xlab = 'Index', ylab = 'Value', 
#'         main = 'Posterior Eigenvalue Distribution')
#' }
#'
#' @rdname EigenTensorDecomposition 
#' @export
#'
EigenTensorDecomposition <- function (matrices, return.projection = TRUE, ...) UseMethod('EigenTensorDecomposition')

#' @rdname EigenTensorDecomposition
#' @method EigenTensorDecomposition list
#' @export
EigenTensorDecomposition.list <- function (matrices, return.projection = TRUE, ...)
  {
    .check_not_fit(matrices, "matrices")
    if (any(vapply(matrices, .is_sample, logical(1)))) {
      if (!.is_sample_list(matrices))
        stop("`matrices` mixes samples and single matrices: every element must be a sample ",
             "of matrices with the same number of draws, or every element a single matrix.",
             call. = FALSE)
      dots <- list(...)
      parallel <- isTRUE(dots$parallel)
      dots$parallel <- NULL
      draws <- .evq_lapply(.sample_list_by_draw(matrices), function(m)
        do.call(EigenTensorDecomposition.list, c(list(m, return.projection), dots)),
        parallel = parallel)
      n.values <- unique(lengths(lapply(draws, `[[`, "values")))
      values <- if (length(n.values) == 1L)
        matrix(unlist(lapply(draws, `[[`, "values"), use.names = FALSE), length(draws),
               n.values, byrow = TRUE, dimnames = list(NULL, paste0("ET", seq_len(n.values))))
      else NULL
      return(list(draws = draws, values = values))
    }
    k <- nrow(matrices[[1]])
    list2array <- array(unlist(matrices, use.names = FALSE), c(k, k, length(matrices)),
                        dimnames = list(rownames(matrices[[1]]), colnames(matrices[[1]]),
                                        names(matrices)))
    EigenTensorDecomposition(list2array, return.projection, ...)
  }

#' @rdname EigenTensorDecomposition
#' @method EigenTensorDecomposition default
#' @export
EigenTensorDecomposition.default <- function (matrices, return.projection = TRUE, ...)
  {
    .check_not_fit(matrices, "matrices")
    if (inherits(matrices, "mcmc_sample"))
      return(EigenTensorDecomposition.list(unname(.sample_list(matrices)),
                                           return.projection, ...))
    n.traits <- dim(matrices) [1]
    n.matrix <- dim(matrices) [3]
    mean.matrix <- MeanMatrix(matrices, ...)
    mean.sqrt <- .sym_sqrtm(mean.matrix)
    mean.is <- .sym_inv_sqrtm(mean.matrix)

    ### log-centered matrices, k x k x m
    lce.array <- array(0, dim(matrices))
    for (i in seq_len(n.matrix))
      lce.array[, , i] <- .sym_logm(mean.is %*% matrices[, , i] %*% mean.is)

    ### Build Sigma in the log-centered space. Each matrix is a vector with the
    ### diagonal followed by the lower triangle times sqrt(2), so that the
    ### Euclidean product of vectors is the Frobenius product of matrices.
    lower <- lower.tri(diag(n.traits))
    n.vars <- n.traits + sum(lower)
    vec.lce <- vapply(seq_len(n.matrix),
                      function (i) c(diag(matrix(lce.array[, , i], n.traits)),
                                     sqrt(2) * lce.array[, , i][lower]),
                      numeric(n.vars))
    vec.lce <- t(matrix(vec.lce, n.vars, n.matrix))
    Sigma <- var (vec.lce)

    n.tensor <- min (n.matrix - 1, dim (Sigma) [1])
    eigen.dec <- eigen (Sigma, symmetric = TRUE)
    et.vectors <- eigen.dec $ vectors [, seq_len(n.tensor), drop = FALSE]
    eigen.matrices <- array(0, c(n.traits, n.traits, n.tensor))
    for (j in seq_len(n.tensor))
      {
        eigen.mat <- matrix(0, n.traits, n.traits)
        eigen.mat [lower] <- et.vectors [-seq_len(n.traits), j] / sqrt (2)
        eigen.mat <- eigen.mat + t(eigen.mat)
        diag (eigen.mat) <- et.vectors [seq_len(n.traits), j]
        eigen.matrices [, , j] <- eigen.mat
      }
    dimnames (eigen.matrices) <-
      list (rownames (matrices),
            colnames (matrices),
            paste ('ET', seq_len(n.tensor), sep = ''))
    
    out <- list ('mean' = mean.matrix,
                 'mean.sqrt' = mean.sqrt,
                 'values' = eigen.dec $ values [seq_len(n.tensor)],
                 'matrices' = eigen.matrices)
   
    if (return.projection)
      {
        projection <- crossprod (matrix (lce.array, n.traits^2), matrix (eigen.matrices, n.traits^2))
        dn <- list (dimnames (matrices) [[3]], dimnames (eigen.matrices) [[3]])
        if (!is.null (names (dimnames (matrices))))
          names (dn) <- c (names (dimnames (matrices)) [3], "")
        dimnames (projection) <- dn
        out $ projection <- projection
      }
    return (out)
  }
