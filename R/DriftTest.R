#'Test drift hypothesis
#'
#'Given a set of covariance matrices and means for terminals, test the hypothesis
#'that observed divergence is larger/smaller than expected by drift alone using a regression of
#' the between-group variances on the within-group eigenvalues.
#'
#'@param means list or array of species means being compared. array must have means in the rows.
#'@param cov.matrix ancestral covariance matrix for all populations. It can also be a posterior sample of the
#'matrix, either a traits x traits x draws array (as in \code{stanimal::fit_draws(fit)$G}) or an \code{mcmc_sample}.
#'See Details.
#'@param show.plot Logical. If TRUE, plot of eigenvalues of ancestral matrix by between group variance is showed.
#'@param sample.sizes Optional vector with the number of individuals used to estimate each mean, in the same
#'order as \code{means}. If supplied, the expected sampling variance of the means along each eigenvector
#'(eigenvalue times the average of 1/sample.sizes) is subtracted from the between group variances before
#'the regression. See Details.
#'@param tol Optional numeric. If supplied, axes whose ancestral matrix eigenvalue is below \code{tol} are dropped from
#'the regression (their log values are set to NA). Eigenvalues close to zero have very large negative logs and
#'become high-leverage points in the regression. Default is NULL, no axes are dropped.
#'@param plot Logical. If FALSE the ggplot is not built and the \code{plot} element of the result is NULL, which is
#'much faster (building the plot takes most of the time of the function). Default is TRUE.
#'@details Non-positive eigenvalues of \code{cov.matrix} (matrices that are not positive definite) have no
#'logarithm; the corresponding axes are excluded from the regression and a warning is issued. Use \code{tol} to
#'also exclude near-zero eigenvalues.
#'
#'Means estimated from samples carry sampling variance proportional to the within-group matrix
#'(W/n), so when divergence among groups is small relative to W/n the between group variances are dominated
#'by sampling error and the slope tends to one regardless of the process that produced the divergence. If
#'\code{sample.sizes} is supplied, this expected sampling variance is subtracted. Axes whose corrected
#'variance is not positive (no detectable divergence beyond sampling error) are set to NA, excluded from the
#'regression, and reported with a warning. The corrected slope is a less attenuated estimate of the
#'scaling between divergence and within-group variation, but it is also noisier, so the test based on it is
#'not more powerful than the uncorrected test; it is most useful for estimating the slope and for checking
#'whether divergence along each axis exceeds sampling error. When sample.sizes is NULL (default) the
#'results are identical to previous versions.
#'
#'For a posterior sample of \code{cov.matrix} one regression is done per draw, against the same means. No plot
#'is drawn or built for a sample (\code{show.plot} and \code{plot} are ignored). Warnings raised in the draws
#'(dropped axes, non-positive eigenvalues) are collapsed into a single warning that gives their number. A draw
#'that fails (for example fewer than 3 axes left after the correction for \code{sample.sizes}) gives \code{NA}
#'for that draw and does not stop the others; one warning says how many draws failed. Only draws where the
#'whole regression could be fitted are tested, so the proportion of draws rejecting drift is
#'\code{mean(drift_rejected, na.rm = TRUE)}. That proportion is not a posterior probability of selection:
#'\code{drift_rejected} is the 5\% test of the regression within one draw, and the uncertainty in the means
#'is not part of the posterior. The posterior of the slope, in \code{coefficients}, is the quantity to summarise.
#'@return For a single matrix, a list of results containing:
#'@return regression: the linear regression between the log of the eigenvalues of the ancestral matrix and the log of the between group variance (projected on the eigenvectors of the ancestral matrix)
#'@return coefficient_CI_95: confidence intervals for the regression coefficients
#'@return log.between_group_variance: log of the between group variance (projected on the ancestral matrix eigenvectors), corrected for sampling variance if sample.sizes is supplied (NA for axes with non-positive corrected variance)
#'@return log.W_eVals: log of the ancestral matrix eigenvalues
#'@return plot: plot of the regression using ggplot2
#'@return For a posterior sample, a list with: \code{coefficients}, a draws x 4 matrix with columns
#'\code{intercept}, \code{slope}, \code{slope_lower_95} and \code{slope_upper_95} (the regression slope and its 95\% confidence interval,
#'one row per draw); \code{drift_rejected}, a logical vector with one element per draw (the 5\% test of a slope different from one);
#'\code{results}, a list with the full single-matrix result of every draw (with \code{plot = NULL}, and \code{NULL} for a failed draw);
#'and \code{n_failed}, the number of failed draws.
#'@note If the regression coefficient is significantly different to one, the null hypothesis of drift is rejected.
#'@references Marroig, G., and Cheverud, J. M. (2004). Did natural selection or genetic drift 
#'produce the cranial diversification of neotropical monkeys? The American Naturalist, 163(3), 417-428. doi:10.1086/381693
#'@references Proa, M., O'Higgins, P. and Monteiro, L. R. (2013), Type I error rates for testing genetic drift with phenotypic covariance matrices: A simulation study. Evolution, 67: 185-195. doi: 10.1111/j.1558-5646.2012.01746.x
#'@author Ana Paula Assis, Diogo Melo
#'@export
#'@import plyr
#'@importFrom ggplot2 ggplot geom_text geom_smooth labs theme_bw aes .data
#'@importFrom stats na.omit coef pt
#'@examples
#'
#' #Input can be an array with means in each row or a list of mean vectors
#'means = array(rnorm(40*10), c(10, 40)) 
#'cov.matrix = RandomMatrix(40, 1, 1, 10)
#'DriftTest(means, cov.matrix)
#'
#'# a posterior sample of the matrix: one regression per draw
#'k <- 6
#'sample.W <- array(replicate(20, RandomMatrix(k, 1, 1, 10)), c(k, k, 20))
#'DriftTest(array(rnorm(10*k), c(10, k)), sample.W)$coefficients[1:3, ]
DriftTest <- function(means, cov.matrix, show.plot=TRUE, sample.sizes = NULL, tol = NULL, plot = TRUE)
{
  .check_not_fit(cov.matrix, "cov.matrix")
  if(is.data.frame(means) | (!is.array(means) & !is.list(means)))
    stop("means must be in a list or an array.")
  if(.is_sample(cov.matrix)){
    out <- .drift_test_sample(means, cov.matrix, sample.sizes, tol)
    .warn_collapsed(out$warnings, length(out$results))
    .warn_failed(out$n_failed, length(out$results))
    out$warnings <- NULL
    return(out)
  }
  if(!isSymmetric(cov.matrix)) stop("covariance matrix must be symmetric.")
  if(is.list(means)){
    mean.array <- do.call(rbind, means)
  }  else{ 
    mean.array <- means
  }
  W.pc <- eigen(cov.matrix)
  projection.Wpc <- as.matrix(mean.array) %*% W.pc$vectors #projecting the means in 
                                                           #the principal components of W
  B_variance <- apply(projection.Wpc, 2, var) #variance between groups
  if(!is.null(sample.sizes)){
    if(length(sample.sizes) != nrow(mean.array))
      stop("sample.sizes must have one value per group in means.")
    if(any(sample.sizes < 2)) stop("all sample.sizes must be at least 2.")
    B_variance <- B_variance - W.pc$values * mean(1/sample.sizes) # expected sampling variance of the means
    n.dropped <- sum(B_variance <= 0)
    if(n.dropped > 0){
      warning(paste(n.dropped, "axes with between group variance not larger than the expected sampling",
                    "variance were excluded from the regression."))
      B_variance[B_variance <= 0] <- NA
    }
    if(sum(!is.na(B_variance)) < 3)
      stop("fewer than 3 axes with between group variance larger than the expected sampling variance.")
  }
  keep <- rep(TRUE, length(W.pc$values))
  if(!is.null(tol)) keep <- W.pc$values >= tol
  if(any(W.pc$values[keep] <= 0))
    warning("cov.matrix is not positive definite: ", sum(W.pc$values[keep] <= 0),
            " non-positive eigenvalue(s) were excluded from the regression. See the tol argument.")
  log.B_variance <- suppressWarnings(log(B_variance))
  log.W_eVals <- suppressWarnings(log(W.pc$values))
  log.B_variance[!keep] <- NA
  log.W_eVals[!keep] <- NA
  log.W_eVals[W.pc$values == 0] <- NA
  log.B_variance[W.pc$values == 0] <- NA
  regression <- lm(log.B_variance~log.W_eVals)
  reg.plot <- NULL
  if(plot || show.plot){
    reg.plot <- ggplot(na.omit(data.frame(log.B_variance, 
                                          log.W_eVals, 
                                          names = seq_len(dim(mean.array)[2]))), 
                       aes(.data$log.W_eVals, .data$log.B_variance)) + 
                geom_text(aes(label = .data$names)) + 
                geom_smooth(method = "lm", color = 'black', formula = y ~ x) + 
                labs(x = "log(W Eigenvalues)", y = "log(B variances)") + theme_bw()
  }
  if(show.plot) print(reg.plot)
  containsOne <- function(x) ifelse(x[1] < 1 & x[2] > 1, TRUE, FALSE)
  test <- !containsOne(confint(regression)[2,])
  names(test) <- '5 %'
  objeto <- list("regression" = regression,
                 "coefficient_CI_95" = confint(regression),
                 "log.between_group_variance" = log.B_variance, 
                 "log.W_eVals" = log.W_eVals,
                 "drift_rejected" = test,
                 "plot" = reg.plot)
  return(objeto)
}

# One regression per draw of a sample of W. Returns the result with the
# collected warnings (and error messages) so that the caller can emit a single
# warning, which matters for TreeDriftTest (one call per node).
.drift_test_sample <- function(means, cov.matrix, sample.sizes = NULL, tol = NULL){
  mats <- .sample_list(cov.matrix, arg = "cov.matrix")
  msgs <- character(0)
  failed <- character(0)
  one <- function(W){
    tryCatch(withCallingHandlers(
      DriftTest(means, W, show.plot = FALSE, sample.sizes = sample.sizes, tol = tol, plot = FALSE),
      warning = function(w){ msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") }),
      error = function(e){ failed <<- c(failed, conditionMessage(e)); NULL })
  }
  results <- lapply(mats, one)
  coefficients <- t(vapply(results, function(r){
    if(is.null(r)) return(rep(NA_real_, 4))
    ci <- r$coefficient_CI_95[2, ]
    c(coef(r$regression)[1:2], ci)
  }, numeric(4)))
  dimnames(coefficients) <- list(NULL, c("intercept", "slope", "slope_lower_95", "slope_upper_95"))
  drift.rejected <- vapply(results, function(r)
    if(is.null(r)) NA else unname(r$drift_rejected), logical(1))
  list(coefficients = coefficients, drift_rejected = unname(drift.rejected),
       results = unname(results), n_failed = length(failed), warnings = c(msgs, failed))
}

.warn_failed <- function(n.failed, n.draws){
  if(n.failed > 0L)
    warning(n.failed, " of ", n.draws, " posterior draws failed and are NA in the result (see the warning ",
            "above for the reason).", call. = FALSE)
}

#'Drift test along phylogeny
#'
#'Performs a regression drift test along a phylogeny using DriftTest function.
#'
#'@param tree phylogenetic tree
#'@param mean.list list of tip node means. Names must match tip node labels.
#'@param cov.matrix.list list of tip node covariance matrices. Names must match tip node labels. It can also be a list of
#'posterior samples of the tip matrices, one per tip, all with the same number of draws and layout (traits x traits x draws
#'arrays or \code{mcmc_sample} objects). The ancestral matrices are then computed per draw with \code{\link{PhyloW}}.
#'@param sample.sizes vector of tip nodes sample sizes
#'@param plot Logical. If FALSE the per-node plots are not built (their \code{plot} element is NULL), which is much faster. Default is TRUE.
#'@return A list of regression drift tests performed in nodes with at least 4 descendant tips, named by node label (or node number when the tree has no usable node labels).
#'For a list of posterior samples each element is the posterior result of \code{\link{DriftTest}} for that node
#'(\code{coefficients}, \code{drift_rejected}, \code{results}, \code{n_failed}), with no plots (\code{plot} is ignored).
#'Warnings from all nodes and draws are collapsed into one.
#'@export
#'@seealso DriftTest PlotTreeDriftTest
#'@author Diogo Melo
#'@examples
#'library(ape)
#'data(bird.orders)
#'
#'tree <- bird.orders
#'mean.list <- llply(tree$tip.label, function(x) rnorm(5))
#'names(mean.list) <- tree$tip.label
#'cov.matrix.list <- RandomMatrix(5, length(tree$tip.label))
#'names(cov.matrix.list) <- tree$tip.label
#'sample.sizes <- runif(length(tree$tip.label), 15, 20)
#'
#'test.list <- TreeDriftTest(tree, mean.list, cov.matrix.list, sample.sizes)
#'
#'#Ancestral node plot:
#'test.list[[length(test.list)]]$plot
TreeDriftTest <- function(tree, mean.list, cov.matrix.list, sample.sizes = NULL, plot = TRUE){
  .check_not_fit(cov.matrix.list, "cov.matrix.list")
  sampled <- !is.null(.tip_sample_class(cov.matrix.list, "cov.matrix.list"))
  if(!all(tree$tip.label %in% names(mean.list))) stop("All tip labels must be in names(mean.list).")
  if(!all(tree$tip.label %in% names(cov.matrix.list))) stop("All tip labels must be in names(cov.matrix.list).")
  node.names <- .phylo_node_names(tree) # warns once about unusable node labels
  cov.matrices <- withCallingHandlers(PhyloW(tree, cov.matrix.list, sample.sizes),
                                      evolqg_node_labels = function(w) invokeRestart("muffleWarning"))
  n.tips <- length(tree$tip.label)
  node.order <- unique(reorder(tree, "postorder")$edge[,1]) # same order as PhyloW output
  n.desc <- vapply(node.order, function(node) length(getMeans(mean.list, tree, node)), numeric(1))
  nodes <- node.order[n.desc >= 4]
  if(length(nodes) == 0) stop("At least one node must have at least 4 descendents in mean.list")
  if(sampled){
    test.list <- lapply(nodes, function(node)
      .drift_test_sample(getMeans(mean.list, tree, node), cov.matrices[[node.names[node]]]))
    msgs <- unlist(lapply(test.list, `[[`, "warnings"))
    n.failed <- sum(vapply(test.list, `[[`, numeric(1), "n_failed"))
    test.list <- lapply(test.list, function(x){ x$warnings <- NULL; x })
    n.runs <- length(nodes) * length(test.list[[1]]$results)
    .warn_collapsed(msgs, n.runs, "posterior regressions")
    .warn_failed(n.failed, n.runs)
  } else {
  test.list <- lapply(nodes, function(node) DriftTest(getMeans(mean.list, tree, node), 
                                                      cov.matrices[[node.names[node]]], FALSE,
                                                      plot = plot))
  }
  names(test.list) <- node.names[nodes]
  return(test.list)
}

#'Plot results from TreeDriftTest
#'
#'Plot which labels reject drift hypothesis.
#'
#'@param test.list Output from TreeDriftTest. For a run on posterior samples, the thermometer of each node shows
#'the proportion of draws that reject drift.
#'@param tree phylogenetic tree
#'@param ... adition arguments to plot
#'@return No return value, called for plot side effects
#'@seealso DriftTest TreeDriftTest
#'@importFrom ape nodelabels
#'@author Diogo Melo
#'@export
#'@examples
#'library(ape)
#'data(bird.orders)
#'
#'tree <- bird.orders
#'mean.list <- llply(tree$tip.label, function(x) rnorm(5))
#'names(mean.list) <- tree$tip.label
#'cov.matrix.list <- RandomMatrix(5, length(tree$tip.label))
#'names(cov.matrix.list) <- tree$tip.label
#'sample.sizes <- runif(length(tree$tip.label), 15, 20)
#'
#'test.list <- TreeDriftTest(tree, mean.list, cov.matrix.list, sample.sizes)
#'PlotTreeDriftTest(test.list, tree)
PlotTreeDriftTest <- function(test.list, tree, ...){
  tested.nodes <- match(names(test.list), .phylo_node_names(tree))
  if(anyNA(tested.nodes)) stop("names(test.list) must be node names of tree.")
  non.drift.nodes <- vapply(test.list, function(x)
    if(is.null(x[["results"]])) as.numeric(x$drift_rejected) else mean(x$drift_rejected, na.rm = TRUE),
    numeric(1))
  plot(tree, ...)
  nodelabels(node = tested.nodes, thermo = as.numeric(non.drift.nodes))  
}

# means of the tips descending from a node (given by node number)
getMeans <- function(mean.list, tree, node){
  descendants <- getDescendants(tree, node)
  mean.list[tree$tip.label[descendants[descendants <= length(tree$tip.label)]]]
}

# gets descendant node numbers
# written by Liam Revell 2012, 2013, 2014
getDescendants<-function(tree,node,curr=NULL){
  if(!inherits(tree,"phylo")) stop("tree should be an object of class \"phylo\".")
  if(is.null(curr)) curr<-vector()
  daughters<-tree$edge[which(tree$edge[,1]==node),2]
  curr<-c(curr,daughters)
  if(length(curr)==0&&node<=length(tree$tip.label)) curr<-node
  w<-which(daughters>length(tree$tip.label))
  if(length(w)>0) for(i in seq_along(w)) 
    curr<-getDescendants(tree,daughters[w[i]],curr)
  return(curr)
}