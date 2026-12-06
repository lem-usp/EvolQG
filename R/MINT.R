#' Modularity and integration analysis tool
#' 
#' Combines and compares many modularity hypothesis to a covariance matrix. Comparison values are
#' adjusted to the number of zeros in the hypothesis using a linear regression. Best hypothesis can
#' be assessed using a jack-knife procedure.
#' 
#' @param c.matrix Correlation or covariance matrix, or a posterior sample of them (a traits x traits x draws
#' array such as \code{stanimal::fit_draws(fit)$corrG}, or an \code{mcmc_sample}). See Details.
#' @param ind.data Matrix of residuals or individual measurements
#' @param modularity.hypot Matrix of hypothesis. Each line represents a trait and each column a module.
#' if modularity.hypot[i,j] == 1, trait i is in module j.
#' @param significance Logical. Indicates if goodness of fit test should be performed. If TRUE, the output
#' has two extra columns, \code{sig} and \code{p.value}. See Details.
#' @param sample.size sample size in goodness of fit simulations via MonteCarlo 
#' @param iterations number os goodness of fit simulations
#' @param n number of jackknife samples
#' @param leave.out number of individuals to be left out of each jackknife, default is 10\%
#' @param ... currently ignored
#' @param parallel if TRUE the jackknife samples are computed in parallel. Some foreach back-end must be
#' registered, like doParallel.
#' @details When \code{significance = TRUE} two goodness of fit measures are returned for each hypothesis,
#' both based on Monte Carlo simulations of \code{iterations} samples of size \code{sample.size} drawn from the
#' hypothesised covariance matrix:
#' \itemize{
#' \item \code{sig}: the fraction of simulated gammas that are \emph{below} the observed gamma. Values near 1
#' mean the observed matrix is farther from the hypothesis than most simulated ones, that is, a poor fit.
#' \item \code{p.value}: (number of simulated gammas >= observed gamma + 1)/(\code{iterations} + 1). High
#' values mean the data are consistent with the hypothesis, low values reject it. Simulated and observed
#' matrices are both compared on the correlation scale.
#' }
#' If the best hypothesis is the null (no modules, identity matrix) a warning is issued and
#' \code{Modularity_hypothesis} is the identity matrix (each trait in its own module).
#' For a posterior sample, MINT is run on every draw (the hypotheses are combined once) and the output
#' is organised so that the posterior of the ranking is easy to summarise, see Value.
#' \code{significance = TRUE} is an error for a sample: the goodness of fit test simulates \code{sample.size}
#' individuals from the hypothesised matrix of each matrix, and \code{sample.size} has no meaning for a
#' posterior draw, which is not an estimate from a finite sample of individuals. The corrected gamma
#' regression is done separately in each draw. Covariance matrices are not converted, as for a single matrix.
#' @note Hypothesis can be named as column names, and these will be used to make labels in the 
#' output. 
#' @return Dataframe with ranked hypothesis, ordered by the corrected gamma value
#' Jackknife will return the best hypothesis for each sample.
#' For a posterior sample, a list with
#' \itemize{
#' \item \code{gamma_rank}: long data frame with one row per draw and hypothesis combination (columns \code{draw},
#' \code{.id}, \code{.n}, \code{rank}, \code{corrected.gamma}, \code{raw.gamma}), ordered by draw and then by
#' corrected gamma, so that \code{rank} is the rank within the draw.
#' \item \code{corrected.gamma}, \code{raw.gamma}: draws x hypotheses matrices, the columns named by
#' combination and in the order of \code{.n}.
#' \item \code{best_per_draw}: the best combination in each draw.
#' \item \code{best_summary}: one row per combination (\code{.id}, \code{.n}, \code{prob_best} the fraction of
#' draws in which it is best, \code{mean_rank}, \code{mean_corrected.gamma}), ordered by \code{prob_best}.
#' \item \code{Modularity_hypothesis}: the hypothesis matrix of the most frequently best combination
#' (the identity, with a warning, if that is the null).
#' }
#' If there is a single hypothesis vector, a numeric vector with the gamma of each draw.
#' @export
#' @aliases JackKnifeMINT
#' @references 
#' Marquez, E.J. 2008. A statistical framework for testing modularity in multidimensional data. 
#' Evolution 62:2688-2708. 
#' 
#' Parsons, K.J., Marquez, E.J., Albertson, R.C. 2012. Constraint and opportunity: the genetic 
#' basis and evolution of modularity in the cichlid mandible. The American Naturalist 179:64-78.
#' 
#' http://www-personal.umich.edu/~emarquez/morph/doc/mint_man.pdf
#' @examples
#' # Creating a modular matrix:
#' modules = matrix(c(rep(c(1, 0, 0), each = 5),
#'                  rep(c(0, 1, 0), each = 5),
#'                  rep(c(0, 0, 1), each = 5)), 15)
#'                  
#' cor.hypot = CreateHypotMatrix(modules)[[4]]
#' hypot.mask = matrix(as.logical(cor.hypot), 15, 15)
#' mod.cor = matrix(NA, 15, 15)
#' mod.cor[ hypot.mask] = runif(length(mod.cor[ hypot.mask]), 0.8, 0.9) # within-modules
#' mod.cor[!hypot.mask] = runif(length(mod.cor[!hypot.mask]), 0.1, 0.2) # between-modules
#' diag(mod.cor) = 1
#' mod.cor = (mod.cor + t(mod.cor))/2 # correlation matrices should be symmetric
#' 
#' # True hypothesis and a bunch of random ones.
#' hypothetical.modules = cbind(modules, matrix(sample(c(1, 0), 4*15, replace=TRUE), 15, 4))
#' 
#' # if hypothesis columns are not named they are assigned numbers
#' colnames(hypothetical.modules) <- letters[1:7]
#'  
#' MINT(mod.cor, hypothetical.modules)
#'
#' # A posterior sample (traits x traits x draws) gives the posterior of the ranking
#' sample.cor <- array(replicate(5, mod.cor), c(15, 15, 5))
#' MINT(sample.cor, hypothetical.modules)$best_summary
#' 
#' random_var = runif(15, 1, 10)
#' mod.data = matrix(rnorm(100*15), 100) %*% chol(sqrt(outer(random_var, random_var)) * mod.cor)
#' out_jack = JackKnifeMINT(mod.data, hypothetical.modules, n = 20)
#' 
#' library(ggplot2)
#' 
#' ggplot(out_jack, aes(rank, corrected.gamma)) + geom_point() + 
#'        geom_errorbar(aes(ymin = lower.corrected, ymax = upper.corrected))
MINT <- function(c.matrix, modularity.hypot, 
                            significance = FALSE, sample.size = NULL, iterations = 1000){
  .check_not_fit(c.matrix, "c.matrix")
  if(.is_sample(c.matrix)) return(.mint_sample(c.matrix, modularity.hypot, significance))
  cor.hypot.list = CombineHypot(modularity.hypot)
  if(is.list(cor.hypot.list)){
    if(is.null(colnames(modularity.hypot))) colnames(modularity.hypot) <- seq_len(dim(modularity.hypot)[2])
    gamma_df <- SingleMINT(cor.hypot.list, c.matrix, 
                               significance, sample.size, iterations)
    gamma_df = gamma_df[order(gamma_df$corrected.gamma),]
    best.mask <- attr(cor.hypot.list, "masks")[[gamma_df$.n[1]]]
    rownames(gamma_df) <- NULL
    if(!any(best.mask)){
      warning("The null hypothesis (no modules) has the best corrected gamma; ",
              "returning an identity hypothesis matrix.")
      best <- diag(nrow(modularity.hypot))
      rownames(best) <- rownames(modularity.hypot)
    } else best <- modularity.hypot[, best.mask]
    return(list(gamma_rank = gamma_df, 
                "Modularity_hypothesis" = best))
  } 
  else .mint_gamma(c.matrix, c.matrix * cor.hypot.list)
}

.mint_gamma <- function(S, S_0) sum((S - S_0)^2)

# MINT for every draw of a sample, see the Value section of ?MINT.
.mint_sample <- function(c.matrix, modularity.hypot, significance = FALSE) {
  if(isTRUE(significance))
    stop("`significance = TRUE` is not available for a posterior sample: the goodness of fit test ",
         "simulates `sample.size` individuals from each hypothesised matrix, which has no meaning ",
         "for a posterior draw. Use significance = FALSE and summarise the posterior of the ranking.",
         call. = FALSE)
  cor.hypot.list <- CombineHypot(modularity.hypot)
  mats <- .sample_list(c.matrix, arg = "c.matrix")
  if(!is.list(cor.hypot.list))
    return(unname(vapply(mats, function(m) .mint_gamma(m, m * cor.hypot.list), numeric(1))))
  if(is.null(colnames(modularity.hypot))) colnames(modularity.hypot) <- seq_len(dim(modularity.hypot)[2])
  per.draw <- lapply(mats, function(m) SingleMINT(cor.hypot.list, m))
  ids <- per.draw[[1]]$.id
  n.draws <- length(mats)
  corrected <- do.call(rbind, lapply(per.draw, function(d) d$corrected.gamma))
  raw <- do.call(rbind, lapply(per.draw, function(d) d$raw.gamma))
  ranks <- do.call(rbind, lapply(per.draw, function(d) d$rank))
  dimnames(corrected) <- dimnames(raw) <- dimnames(ranks) <- list(NULL, ids)
  long <- data.frame(draw = rep(seq_len(n.draws), each = length(ids)),
                     .id = rep(ids, n.draws), .n = rep(seq_along(ids), n.draws),
                     rank = as.vector(t(ranks)), corrected.gamma = as.vector(t(corrected)),
                     raw.gamma = as.vector(t(raw)), stringsAsFactors = FALSE)
  long <- long[order(long$draw, long$corrected.gamma), ]
  rownames(long) <- NULL
  best.n <- long$.n[!duplicated(long$draw)]
  summ <- data.frame(.id = ids, .n = seq_along(ids),
                     prob_best = tabulate(best.n, length(ids))/n.draws,
                     mean_rank = colMeans(ranks),
                     mean_corrected.gamma = colMeans(corrected), stringsAsFactors = FALSE)
  summ <- summ[order(-summ$prob_best, summ$mean_corrected.gamma), ]
  rownames(summ) <- NULL
  best.mask <- attr(cor.hypot.list, "masks")[[summ$.n[1]]]
  if(!any(best.mask)){
    warning("The null hypothesis (no modules) is the most frequent best hypothesis; ",
            "returning an identity hypothesis matrix.")
    best <- diag(nrow(modularity.hypot))
    rownames(best) <- rownames(modularity.hypot)
  } else best <- modularity.hypot[, best.mask]
  list(gamma_rank = long, corrected.gamma = corrected, raw.gamma = raw,
       best_per_draw = ids[best.n], best_summary = summ, Modularity_hypothesis = best)
}

SingleMINT <- function(cor.hypot.list, c.matrix, 
                           significance = FALSE, sample.size = NULL, iterations = 1000) {
  raw.gamma = vapply(cor.hypot.list, function(x) .mint_gamma(c.matrix, c.matrix * x), numeric(1))
  num.zeros = vapply(cor.hypot.list, function(x) sum(x[lower.tri(x)] == 0), numeric(1))
  scaled.gamma = raw.gamma/max(raw.gamma)
  zeros_lm = lm(scaled.gamma ~ num.zeros)
  corrected.gamma = residuals(zeros_lm)
  gamma_df = data.frame(.id = names(cor.hypot.list), 
                        .n = seq_along(cor.hypot.list),
                        rank = rank(corrected.gamma),
                        corrected.gamma = corrected.gamma,
                        raw.gamma, stringsAsFactors = FALSE)
  if(significance){
    if(is.null(sample.size)) stop('sample.size must be non-null')
    gamma_df$sig = vapply(cor.hypot.list, function(x){
      null_dist = MonteCarloStat(c.matrix * x, sample.size, 
                                 iterations, .mint_gamma, cov)$V1 < .mint_gamma(c.matrix * x, c.matrix)
      sum(null_dist)/iterations
    }, numeric(1))
    obs.cor <- cov2cor(c.matrix)
    gamma_df$p.value = vapply(cor.hypot.list, function(x){
      S_h <- c.matrix * x
      cor.h <- cov2cor(S_h)
      root <- .mvn_root(S_h, "svd")
      null_dist <- vapply(seq_len(iterations), function(i)
        .mint_gamma(cor.h, cor(.rmvnorm(sample.size, root = root))), numeric(1))
      (sum(null_dist >= .mint_gamma(cor.h, obs.cor)) + 1)/(iterations + 1)
    }, numeric(1))
  }
  return(gamma_df)
}

#' @export
#' @rdname MINT
JackKnifeMINT <- function(ind.data, modularity.hypot, 
                                     n = 1000, leave.out = floor(dim(ind.data)[1]/10),
                                     ..., parallel = FALSE){
  if(isSymmetric(as.matrix(ind.data))) stop("input appears to be a matrix, use residuals")
  cor.hypot.list = CombineHypot(modularity.hypot)
  if(is.list(cor.hypot.list)){
    n.ind = dim(ind.data)[1]
    if(is.null(colnames(modularity.hypot))) colnames(modularity.hypot) <- seq_len(dim(modularity.hypot)[2])
    observed = SingleMINT(cor.hypot.list, cov(ind.data))
    jack.list = .evq_lapply(seq_len(n), function(i) {
      current.sample = sample(seq_len(n.ind), n.ind - leave.out)
      as.matrix(SingleMINT(cor.hypot.list, cov(ind.data[current.sample,]))[,4:5])
    }, parallel = parallel)
    out_jack = aperm(simplify2array(jack.list), c(3, 1, 2)) # iteration x hypothesis x (corrected, raw)
    jack_interval = apply(out_jack, 2:3, quantile, c(0.025, 0.975)) # jackknife confidence intervals
    out_order = apply(out_jack[,,1], 1, function(x) rank(x) == rank(observed$corrected.gamma))   # jackkkife ordering
    observed$rank.support = rowSums(out_order)/n
    observed$upper.raw = jack_interval[2,,2]
    observed$upper.corrected = jack_interval[2,,1]
    observed$lower.raw = jack_interval[1,,2]
    observed$lower.corrected = jack_interval[1,,1]
    observed = observed[order(observed$corrected.gamma),]
    rownames(observed) <- NULL
    return(observed)
  }
  else stop("use at least two hypothesis vectors, preferably more")
}
