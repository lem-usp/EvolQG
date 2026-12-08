#' Relative Eigenanalysis
#'
#' Computes relative eigenvalues and eigenvectors between a pair of covariance matrices.
#'
#' @param cov.x covariance matrix, or a posterior sample of covariance matrices (a traits x traits x
#' draws array as returned by \code{stanimal::fit_draws}, or an \code{mcmc_sample})
#' @param cov.y covariance matrix, or a posterior sample. Two samples are paired draw by draw and need
#' the same number of draws. A single matrix is used with every draw of a sample.
#' @param symmetric Logical. If TRUE, computes symmetric eigenanalysis.
#' @return an object of class \code{eigen} (a list with \code{values} and \code{vectors}).
#' The values are always real, and ordered decreasingly.
#' For a sample, a list with \code{values}, a draws x traits matrix of relative eigenvalues (one row per
#' draw), and \code{vectors}, a sample of the eigenvector matrices (eigenvectors in columns) in the layout
#' and class of the sample argument (of \code{cov.x} when both are samples). The class \code{eigen} is not kept.
#' @details With \code{symmetric = FALSE} the eigenvalues and eigenvectors of \code{cov.x \%*\% solve(cov.y)}
#' are returned; the eigenvectors are scaled to unit length. The computation uses a Cholesky whitening of
#' \code{cov.y} and symmetric eigenanalysis, so the eigenvalues are real and numerically stable, even for
#' many traits (the direct eigenanalysis of the non-symmetric product can return complex values).
#' With \code{symmetric = TRUE} the eigenanalysis is of \code{cov.y^(-1/2) \%*\% cov.x \%*\% cov.y^(-1/2)},
#' with unit-length eigenvectors in the whitened space. The sign of each eigenvector is arbitrary.
#'
#' @export
#'
#' 
#' @rdname RelativeEigenanalysis
#'
#' @references Bookstein, F. L., and P. Mitteroecker, P. "Comparing Covariance Matrices by
#' Relative Eigenanalysis, with Applications to Organismal Biology." Evolutionary Biology 41, no. 2
#' (June 1, 2014): 336-350. doi:10.1007/s11692-013-9260-5.
#'
#' @author Guilherme Garcia, Diogo Melo
#'
#' @examples
#' data(dentus)
#' dentus.vcv <- dlply(dentus, .(species), function(df) var(df[, -5]))
#'
#' dentus.eigrel <- RelativeEigenanalysis(dentus.vcv [[1]], dentus.vcv[[5]])
#'
#' # paired posterior samples (traits x traits x draws)
#' x <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
#' y <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
#' str(RelativeEigenanalysis(x, y))
#' 
RelativeEigenanalysis <- function(cov.x, cov.y, symmetric = FALSE)
{
    .check_not_fit(cov.x, "cov.x")
    .check_not_fit(cov.y, "cov.y")
    if(.is_sample(cov.x) || .is_sample(cov.y))
    {
        res <- .sample_pair_stat(cov.x, cov.y, .releigen_one, symmetric = symmetric,
                                 simplify = FALSE, args = c("cov.x", "cov.y"))
        like <- if(.is_sample(cov.x)) cov.x else cov.y
        values <- do.call(rbind, lapply(res, `[[`, "values"))
        dimnames(values) <- list(NULL, NULL)
        return(list(values = values,
                    vectors = .restore_sample(lapply(res, `[[`, "vectors"), like)))
    }
    .releigen_one(cov.x, cov.y, symmetric)
}

.releigen_one <- function(cov.x, cov.y, symmetric = FALSE)
{
    if(symmetric)
    {
        out.elem <- .sym_inv_sqrtm(cov.y)
        matrix.prod <- out.elem %*% cov.x %*% out.elem
        matrix.prod <- (matrix.prod + t(matrix.prod)) / 2
        out <- eigen(matrix.prod, symmetric = TRUE)
    }
    else
    {
        ## cov.x %*% solve(cov.y) = L M L^-1, with cov.y = L L' and M = L^-1 cov.x L^-T symmetric,
        ## so eigenvectors are L u, u being the eigenvectors of M
        L <- t(chol(cov.y))
        M <- forwardsolve(L, t(forwardsolve(L, cov.x)))
        M <- (M + t(M)) / 2
        out <- eigen(M, symmetric = TRUE)
        vectors <- L %*% out$vectors
        out$vectors <- unname(vectors / rep(sqrt(colSums(vectors^2)), each = nrow(vectors)))
    }
    out
}
