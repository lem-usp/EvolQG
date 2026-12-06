#' Calculate mean values for various matrix statistics
#'
#' Calculates: Mean Squared Correlation, ICV, Autonomy, ConditionalEvolvability, Constraints, Evolvability, Flexibility, Pc1Percent, Respondability.
#' @aliases Autonomy ConditionalEvolvability Constraints Evolvability Flexibility Pc1Percent Respondability
#' @param cov.matrix A covariance matrix, or a posterior sample of covariance matrices: a
#' traits x traits x draws array (as returned by \code{stanimal::fit_draws()}) or an
#' \code{mcmc_sample} (draws x traits x traits). See the section on posterior samples.
#' @param beta.mat Matrix of direction vectors used to calculate the stochastic statistics. If NULL, a random matrix of normalized vectors is generated.
#' @param iterations Number of random vectors to be used in calculating the stochastic statistics when beta.mat is NULL.
#' @param full.results If TRUE, full distribution of statistics will be returned.
#' @param parallel if TRUE computations are done in parallel. Some foreach backend must be registered, like doParallel or doMC.
#' @param include.R2 Logical. If TRUE, include the legacy mean squared correlation metric in the returned output.
#' @param include.ICV Logical. If TRUE, include the legacy ICV metric in the returned output.
#' @details Autonomy and ConditionalEvolvability need the inverse of the covariance matrix. If the
#' matrix is not positive definite (or is numerically singular) a warning is issued and the nearest
#' positive definite matrix (\code{Matrix::nearPD}) is used instead, so the results are approximate.
#'
#' @section Posterior samples:
#' With a posterior sample every function is applied to each draw.
#' \itemize{
#' \item \code{Pc1Percent} returns a numeric vector with one value per draw.
#' \item \code{Autonomy}, \code{ConditionalEvolvability}, \code{Constraints},
#' \code{Evolvability}, \code{Flexibility} and \code{Respondability} return a
#' draws x directions matrix. Row \code{i} is the vector the function returns for draw
#' \code{i}, so the mean of a row is the mean statistic of that draw. This is the
#' only deviation from the one-value-per-draw convention: the columns are directions
#' instead of statistics.
#' \item \code{MeanMatrixStatistics} returns a draws x statistics matrix whose
#' columns are named as in the single matrix result.
#' }
#' The random directions are drawn once and shared by all draws (when \code{beta.mat}
#' is NULL, \code{iterations} directions are generated a single time). Differences between
#' draws then reflect the matrices and not the directions, and the directions
#' are not regenerated for each of thousands of draws. Pass \code{beta.mat} to choose
#' the directions yourself. If the matrix of a draw is not positive definite,
#' the nearest positive definite matrix is used as for a single matrix, but a
#' single warning reports in how many draws that happened.
#'
#' With \code{full.results = TRUE} the sample result of \code{MeanMatrixStatistics} is a
#' list with \code{mean} (the draws x statistics matrix), \code{dist} (a directions x
#' statistics x draws array of the six stochastic statistics, with dimnames),
#' \code{null.dist} (the sorted null distribution of the isotropic statistic, which
#' does not depend on the draw) and \code{beta.mat} (the directions used). The critical value is
#' printed once. With \code{parallel = TRUE} the draws are distributed over the registered backend.
#' @return dist Full distribution of stochastic statistics, only if full.resuts == TRUE
#' @return mean Mean value for all statistics
#' @export
#' @references Hansen, T. F., and Houle, D. (2008). Measuring and comparing evolvability
#' and constraint in multivariate characters. Journal of evolutionary
#' biology, 21(5), 1201-19. doi:10.1111/j.1420-9101.2008.01573.x
#' @author Diogo Melo Guilherme Garcia
#' @examples
#' cov.matrix <- cov(iris[,1:4])
#' MeanMatrixStatistics(cov.matrix)
#'
#' # a posterior sample (traits x traits x draws), as from stanimal::fit_draws(fit)$G
#' G <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
#' MeanMatrixStatistics(G, iterations = 100)
#' dim(Evolvability(G, iterations = 100)) # draws x directions
#' Pc1Percent(G)
#'
#' \dontrun{
#' #Multiple threads can be used with some foreach backend library, like doParallel
#' library(doParallel)
#' registerDoParallel(cores = 2)
#' MeanMatrixStatistics(cov.matrix, parallel = TRUE)
#' }
#' @keywords Autonomy
#' @keywords ConditionalEvolvability
#' @keywords Constraints
#' @keywords Evolvability
#' @keywords Flexibility
#' @keywords Pc1Percent
#' @keywords Respondability
MeanMatrixStatistics <- function (cov.matrix, iterations = 1000, full.results = FALSE, parallel = FALSE,
                                beta.mat = NULL, include.R2 = FALSE, include.ICV = FALSE) {
  .check_not_fit(cov.matrix, "cov.matrix")
  if (.is_sample(cov.matrix))
    return(.mean_statistics_sample(cov.matrix, iterations, full.results, parallel,
                                   beta.mat, include.R2, include.ICV))
  matrix.stat.functions = list ('respondability' = Respondability,
                                'evolvability' = Evolvability,
                                'conditional.evolvability' = ConditionalEvolvability,
                                'autonomy' = Autonomy,
                                'flexibility' = Flexibility,
                                'constraints' = Constraints)
  num.traits <- dim (cov.matrix) [1]
  if (is.null(beta.mat))
    beta.mat <- .random_directions(num.traits, iterations)
  iso.vec <- Normalize (rep(1, num.traits))
  null.dist <- abs (t (iso.vec) %*% beta.mat)
  null.dist <- sort (null.dist)
  crit.value <- null.dist [round (0.95 * ncol(beta.mat))]
  if(full.results) cat ('critical value: ', crit.value, '\n')
  MatrixStatisticsMap <- function (CurrentFunc) CurrentFunc(cov.matrix = cov.matrix, beta.mat = beta.mat)
  stat.dist <- do.call(cbind, .evq_lapply(matrix.stat.functions, MatrixStatisticsMap, parallel = parallel))
  stat.dist <- cbind (stat.dist, null.dist)
  rownames (stat.dist) <- as.character(seq_len(nrow(stat.dist))) # as in earlier versions
  colnames (stat.dist) <- c('respondability',
                            'evolvability',
                            'conditional.evolvability',
                            'autonomy',
                            'flexibility',
                            'constraints',
                            'null.dist')
  stat.mean <- colMeans (stat.dist[,-7, drop = FALSE])
  integration <- c (Pc1Percent (cov.matrix),
                   CalcEigenVar(cov.matrix, sd=TRUE, rel=FALSE))
  names (integration) <- c ('pc1.percent', 'EigenSd')
  if (include.R2) {
    integration <- c (integration, "MeanSquaredCorrelation" = .r2(cov.matrix))
  }
  if (include.ICV) {
    integration <- c (integration, "ICV" = suppressWarnings(CalcICV(cov.matrix)))
  }
  stat.mean <- c (integration, stat.mean)
  if(full.results)
    return (list ('dist' = stat.dist, 'mean' = stat.mean))
  else
    return (stat.mean)
}

#' @export
#' @rdname MeanMatrixStatistics
#' @importFrom Matrix nearPD
Autonomy <- function (cov.matrix, beta.mat = NULL, iterations = 1000){
  .check_not_fit(cov.matrix, "cov.matrix")
  if (.is_sample(cov.matrix))
    return(.direction_stat_sample(cov.matrix, Autonomy, beta.mat, iterations))
  num.traits <- dim (cov.matrix) [1]
  if(is.null(beta.mat))
    beta.mat <- .random_directions(num.traits, iterations)
  beta.mat <- as.matrix(beta.mat)
  dec <- .chol_or_nearpd(cov.matrix, "autonomy")
  inv.quad <- colSums(backsolve(dec$chol, beta.mat, transpose = TRUE)^2)
  (1 / inv.quad) / colSums(beta.mat * (dec$cov.matrix %*% beta.mat))
}
#' @export
#' @rdname MeanMatrixStatistics
#' @importFrom Matrix nearPD
ConditionalEvolvability <- function (cov.matrix, beta.mat = NULL, iterations = 1000){
  .check_not_fit(cov.matrix, "cov.matrix")
  if (.is_sample(cov.matrix))
    return(.direction_stat_sample(cov.matrix, ConditionalEvolvability, beta.mat, iterations))
  num.traits <- dim (cov.matrix) [1]
  if(is.null(beta.mat))
    beta.mat <- .random_directions(num.traits, iterations)
  beta.mat <- as.matrix(beta.mat)
  dec <- .chol_or_nearpd(cov.matrix, "conditional evolvability")
  1 / colSums(backsolve(dec$chol, beta.mat, transpose = TRUE)^2)
}
#' @export
#' @rdname MeanMatrixStatistics
Constraints <- function  (cov.matrix, beta.mat = NULL, iterations = 1000){
  .check_not_fit(cov.matrix, "cov.matrix")
  if (.is_sample(cov.matrix))
    return(.direction_stat_sample(cov.matrix, Constraints, beta.mat, iterations))
  num.traits <- dim (cov.matrix) [1]
  if(is.null(beta.mat))
    beta.mat <- .random_directions(num.traits, iterations)
  beta.mat <- as.matrix(beta.mat)
  PC1 <- eigen(cov.matrix, symmetric = TRUE)$vectors[,1]
  CB <- cov.matrix %*% beta.mat
  abs(as.vector(crossprod(PC1, CB)) / sqrt(colSums(CB^2)))
}
#' @export
#' @rdname MeanMatrixStatistics
Evolvability <- function (cov.matrix, beta.mat = NULL, iterations = 1000){
  .check_not_fit(cov.matrix, "cov.matrix")
  if (.is_sample(cov.matrix))
    return(.direction_stat_sample(cov.matrix, Evolvability, beta.mat, iterations))
  num.traits <- dim (cov.matrix) [1]
  if(is.null(beta.mat))
    beta.mat <- .random_directions(num.traits, iterations)
  beta.mat <- as.matrix(beta.mat)
  colSums(beta.mat * (cov.matrix %*% beta.mat))
}
#' @export
#' @rdname MeanMatrixStatistics
Flexibility <- function (cov.matrix, beta.mat = NULL, iterations = 1000){
  .check_not_fit(cov.matrix, "cov.matrix")
  if (.is_sample(cov.matrix))
    return(.direction_stat_sample(cov.matrix, Flexibility, beta.mat, iterations))
  num.traits <- dim (cov.matrix) [1]
  if(is.null(beta.mat))
    beta.mat <- .random_directions(num.traits, iterations)
  beta.mat <- as.matrix(beta.mat)
  CB <- cov.matrix %*% beta.mat
  colSums(beta.mat * CB) / sqrt(colSums(CB^2))
}
#' @export
#' @rdname MeanMatrixStatistics
Pc1Percent <- function (cov.matrix) {
  .check_not_fit(cov.matrix, "cov.matrix")
  if (.is_sample(cov.matrix)) return(.sample_stat(cov.matrix, Pc1Percent, arg = "cov.matrix"))
  values <- eigen(cov.matrix, symmetric = TRUE, only.values = TRUE)$values
  values[1] / sum(values)
}
#' @export
#' @rdname MeanMatrixStatistics
Respondability <- function (cov.matrix, beta.mat = NULL, iterations = 1000) {
  .check_not_fit(cov.matrix, "cov.matrix")
  if (.is_sample(cov.matrix))
    return(.direction_stat_sample(cov.matrix, Respondability, beta.mat, iterations))
  num.traits <- dim (cov.matrix) [1]
  if(is.null(beta.mat))
    beta.mat <- .random_directions(num.traits, iterations)
  beta.mat <- as.matrix(beta.mat)
  sqrt(colSums((cov.matrix %*% beta.mat)^2))
}

# Random unit-length directions, one per column. Same random stream as
# normalising columns of rnorm(), and always a matrix, even for one trait.
.random_directions <- function(num.traits, iterations) {
  beta.mat <- matrix(rnorm(num.traits * iterations), num.traits, iterations)
  beta.mat / rep(sqrt(colSums(beta.mat^2)), each = num.traits)
}

# Cholesky factor of a covariance matrix, falling back to the nearest positive
# definite matrix when the matrix is singular (or numerically so).
.chol_or_nearpd <- function(cov.matrix, what) {
  cov.matrix <- as.matrix(cov.matrix)
  R <- tryCatch(chol(cov.matrix), error = function(cond) NULL)
  if (is.null(R) || min(diag(R)) <= sqrt(.Machine$double.eps) * max(diag(R))) {
    warning("matrix is singular, can't compute ", what,
            " directly. Using nearPD, results could be wrong")
    cov.matrix <- as.matrix(nearPD(cov.matrix)$mat)
    R <- chol(cov.matrix)
  }
  list(cov.matrix = cov.matrix, chol = R)
}


# Posterior samples ------------------------------------------------------------

# Evaluates `expr`, muffles its warnings and reports each distinct message once,
# with the number of draws that produced it, instead of one warning per draw.
.collapse_warnings <- function(expr, n.draws) {
  counts <- list()
  value <- withCallingHandlers(expr, warning = function(w) {
    m <- conditionMessage(w)
    counts[[m]] <<- (if (is.null(counts[[m]])) 0L else counts[[m]]) + 1L
    invokeRestart("muffleWarning")
  })
  for (m in names(counts))
    warning(m, " (in ", counts[[m]], " of ", n.draws, " draws)", call. = FALSE)
  value
}

# The directions of a sample: generated once, or checked and made a matrix.
.sample_directions <- function(num.traits, beta.mat, iterations) {
  if (is.null(beta.mat)) return(.random_directions(num.traits, iterations))
  beta.mat <- as.matrix(beta.mat)
  if (nrow(beta.mat) != num.traits)
    stop("`beta.mat` has ", nrow(beta.mat), " rows but the matrices have ", num.traits,
         " traits.", call. = FALSE)
  beta.mat
}

# A per-direction statistic (Evolvability, ...) over the draws of a sample:
# a draws x directions matrix, with the same directions for every draw.
.direction_stat_sample <- function(x, FUN, beta.mat, iterations) {
  mats <- .sample_list(x, arg = "cov.matrix")
  beta.mat <- .sample_directions(.n_sample_traits(x), beta.mat, iterations)
  res <- .collapse_warnings(lapply(mats, FUN, beta.mat = beta.mat), length(mats))
  out <- do.call(rbind, res)
  dimnames(out) <- list(NULL, colnames(beta.mat))
  out
}

.stat_names <- c('respondability', 'evolvability', 'conditional.evolvability',
                 'autonomy', 'flexibility', 'constraints')

# All the statistics of one draw. One eigen decomposition, one Cholesky factor
# and one product cov %*% beta.mat serve every statistic, where calling the
# functions one by one repeats each of them.
.statistics_one_draw <- function(cov.matrix, beta.mat, include.R2, include.ICV, full) {
  if (!isSymmetric(cov.matrix)) stop("covariance matrix must be symmetric.")
  ev <- eigen(cov.matrix, symmetric = TRUE)
  values <- ev$values
  CB <- cov.matrix %*% beta.mat
  evol <- colSums(beta.mat * CB)
  resp <- sqrt(colSums(CB^2))
  dec <- .chol_or_nearpd(cov.matrix, "autonomy and conditional evolvability")
  cond <- 1 / colSums(backsolve(dec$chol, beta.mat, transpose = TRUE)^2)
  dist <- cbind(respondability = resp, evolvability = evol,
                conditional.evolvability = cond,
                autonomy = cond / colSums(beta.mat * (dec$cov.matrix %*% beta.mat)),
                flexibility = evol / resp,
                constraints = abs(as.vector(crossprod(ev$vectors[, 1], CB)) / resp))
  integration <- c(pc1.percent = values[1] / sum(values),
                   EigenSd = .eigenvar_values(values, sd = TRUE, rel = FALSE))
  if (include.R2) integration <- c(integration, MeanSquaredCorrelation = .r2(cov.matrix))
  if (include.ICV) integration <- c(integration, ICV = .icv(cov.matrix))
  mean <- c(integration, colMeans(dist))
  if (full) list(mean = mean, dist = dist) else mean
}

.mean_statistics_sample <- function(x, iterations, full.results, parallel, beta.mat,
                                    include.R2, include.ICV) {
  mats <- .sample_list(x, arg = "cov.matrix")
  num.traits <- .n_sample_traits(x)
  beta.mat <- .sample_directions(num.traits, beta.mat, iterations)
  iso.vec <- Normalize(rep(1, num.traits))
  null.dist <- sort(abs(t(iso.vec) %*% beta.mat))
  crit.value <- null.dist[round(0.95 * ncol(beta.mat))]
  if (full.results) cat('critical value: ', crit.value, '\n')
  res <- .collapse_warnings(
    .evq_lapply(mats, .statistics_one_draw, beta.mat = beta.mat, include.R2 = include.R2,
                include.ICV = include.ICV, full = full.results, parallel = parallel),
    length(mats))
  if (!full.results) {
    out <- do.call(rbind, res)
    rownames(out) <- NULL
    return(out)
  }
  mean <- do.call(rbind, lapply(res, `[[`, "mean"))
  rownames(mean) <- NULL
  dist <- array(unlist(lapply(res, `[[`, "dist"), use.names = FALSE),
                c(ncol(beta.mat), length(.stat_names), length(res)),
                dimnames = list(NULL, .stat_names, NULL))
  list(mean = mean, dist = dist, null.dist = as.vector(null.dist), beta.mat = beta.mat)
}
