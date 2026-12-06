#' Revert Matrix
#' 
#' Constructs a covariance matrix based on scores over covariance matrix eigentensors.
#' 
#' @param values vector of values to build matrix, each value corresponding 
#' to a score on the ordered set of eigentensors (up to the maximum number of 
#' eigentensors on the target decomposition); if there are less values than eigentensors 
#' provided in etd (see below), the function will assume zero as the value 
#' for the score in remaining eigentensors. A matrix with one row per draw and one column per
#' eigentensor (such as the output of \code{\link{ProjectMatrix}} on a posterior sample)
#' gives a sample of matrices. A matrix with a single row is read as one vector of scores.
#' @param etd Eigentensor decomposition of m covariance matrices for 
#' k traits (obtained from \code{\link{EigenTensorDecomposition}})
#' @param scaled should we treat each score as a value given in standard 
#' deviations for each eigentensor? Defaults to TRUE
#' 
#' @return For a matrix \code{values} with several rows, a sample of covariance matrices in the
#' layout of stanimal, a k x k x draws array (one matrix per row, in row order, with the trait names
#' of the eigentensors). Each matrix equals the one returned for that row of values.
#' Otherwise, a symmetric covariance matrix with k traits. It is the exact inverse of \code{\link{ProjectMatrix}}:
#' \code{ProjectMatrix(RevertMatrix(scores, etd, scaled = FALSE), etd)} returns \code{scores}.
#' 
#' @references Basser P. J., Pajevic S. 2007. Spectral decomposition of a 4th-order 
#' covariance tensor: Applications to diffusion tensor MRI. Signal Processing. 87:220-236.
#' @references Hine E., Chenoweth S. F., Rundle H. D., Blows M. W. 2009. Characterizing 
#' the evolution of genetic variance using genetic covariance tensors. Philosophical 
#' transactions of the Royal Society of London. Series B, Biological sciences. 364:1567-78.
#' 
#' @examples 
#' 
#' ## we can use RevertMatrix to represent eigentensors using SRD to compare two matrices
#' ## which differ with respect to their projections on a single directions
#' 
#' data(dentus)
#' 
#' dentus.vcv <- daply (dentus, .(species), function(x) cov(x[,-5]))
#'
#' dentus.vcv <- aperm(dentus.vcv, c(2, 3, 1))
#'
#' dentus.etd <- EigenTensorDecomposition(dentus.vcv, TRUE)
#' 
#' ## a matrix of scores with one row per draw gives a sample of matrices (k x k x draws)
#' dim(RevertMatrix(matrix(c(-1, 0, 1, 0, 1, -1), 3), dentus.etd))
#'
#' ## calling RevertMatrix with a single value will use this value as the score
#' ## on the first eigentensor and use zero as the value of remaining scores
#' 
#' low.et1 <- RevertMatrix(-1.96, dentus.etd, TRUE)
#' upp.et1 <- RevertMatrix(1.96, dentus.etd, TRUE)
#'
#' srd.et1 <- SRD(low.et1, upp.et1)
#'  
#' plot(srd.et1)
#'
#' ## we can also look at the second eigentensor, by providing each call 
#' ## of RevertMatrix with a vector of two values, the first being zero
#' 
#' low.et2 <- RevertMatrix(c(0, -1.96), dentus.etd, TRUE)
#' upp.et2 <- RevertMatrix(c(0, 1.96), dentus.etd, TRUE)
#'
#' srd.et2 <- SRD(low.et2, upp.et2)
#'  
#' plot(srd.et2)
#'
#' @export
#' 
#' @rdname RevertMatrix
#' 
RevertMatrix <-
  function (values, etd, scaled = TRUE)
  { 
    .check_not_fit(values, "values")
    .check_not_fit(etd, "etd")
    n.dim <- length(etd $ values)
    k <- dim(etd $ matrices) [1]
    if (is.data.frame(values)) values <- as.matrix(values)
    many <- is.matrix(values) && nrow(values) > 1L

    if (many) {
      n.scores <- ncol(values)
    } else {
      values <- as.vector(values)
      n.scores <- length(values)
    }

    if(n.scores < n.dim)
      values <- if (many) cbind(values, matrix(0, nrow(values), n.dim - n.scores))
                else c(values, rep(0, n.dim - n.scores))
    
    if(n.scores > n.dim)
    {
      warning('More scores provided than actual eigentensors in etd. \n',
              'Using only the first ', n.dim, ' scores.')
      values <- if (many) values [, seq_len(n.dim), drop = FALSE] else values [seq_len(n.dim)]
    }
    
    if(scaled)
      values <- if (many) sweep(values, 2, sqrt(etd $ values), `*`) else values * sqrt(etd $ values)

    et.mat <- matrix (etd $ matrices, k * k)
    one <- function (rebuilt) {
      out.mat <- etd $ mean.sqrt %*% .sym_expm (matrix (rebuilt, k, k)) %*% etd $ mean.sqrt
      out.mat <- (out.mat + t(out.mat)) / 2
      if(!is.null(dimnames(etd $ matrices)))
        dimnames(out.mat) <- dimnames(etd $ matrices) [1:2]
      out.mat
    }

    if (many) {
      rebuilt <- et.mat %*% t(values)
      mats <- lapply(seq_len(ncol(rebuilt)), function(i) one(rebuilt[, i]))
      return(.restore_sample(mats, array(0, c(k, k, 1))))
    }
    one (et.mat %*% values)
  }
