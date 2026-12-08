#'PC Score Correlation Test
#'
#'Given a set of covariance matrices and means for terminals, test the hypothesis
#'that observed divergence is larger/smaller than expected by drift alone using the correlation on
#'principal component scores.
#'
#'@param means list or array of species means being compared. array must have means in the rows.
#'@param cov.matrix ancestral covariance matrix for all populations. It can also be a posterior sample of the matrix,
#'either a traits x traits x draws array (as in \code{stanimal::fit_draws(fit)$G}) or an \code{mcmc_sample}.
#'@param taxons names of taxons being compared. Must be in the same order of the means.
#'@param show.plots Logical. If TRUE, scatterplots of the scores of each pair of principal components of the ancestral matrix are also returned. Ignored (with a warning) for a posterior sample: no plots are made per draw.
#'@return list of results containing:
#'@return correlation matrix of principal component scores and p.values for each correlation. Lower triangle of output are correlations, and upper triangle are p.values.
#'@return if show.plots is TRUE, a list with the correlation matrix and a list of scatterplots of all pairs of the first n-1 PC scores, where n is the number of taxons.
#'@return For a posterior sample, the correlation and p-value matrices of all draws, in the layout of the input: a
#'(taxons - 1) x (taxons - 1) x draws array for a traits x traits x draws array, and an \code{mcmc_sample} for an \code{mcmc_sample}.
#'@details For a posterior sample the principal components of every draw are computed separately and the means are
#'projected on them. Principal components have an arbitrary sign and their order can change between draws, when
#'eigenvalues are close. No attempt is made to align them across draws, so a correlation of PC i is the correlation
#'of the i-th largest axis of that draw, whose sign can flip from draw to draw. The p-values do not depend on the sign.
#'Each p-value is the test of one correlation within one draw. The p-values of the draws are not a posterior
#'probability. The posterior of the correlations is the quantity to summarise.
#'@references Marroig, G., and Cheverud, J. M. (2004). Did natural selection or genetic drift 
#'produce the cranial diversification of neotropical monkeys? The American Naturalist, 163(3), 417-428. doi:10.1086/381693
#'@author Ana Paula Assis, Diogo Melo
#'@export
#'@import plyr
#'@importFrom ggplot2 ggplot geom_text geom_smooth labs theme_bw aes .data
#'@examples
#' #Input can be an array with means in each row or a list of mean vectors
#'means = array(rnorm(40*10), c(10, 40)) 
#'cov.matrix = RandomMatrix(40, 1, 1, 10)
#'taxons = LETTERS[1:10]
#'PCScoreCorrelation(means, cov.matrix, taxons)
#'
#'
#'# a posterior sample of the matrix: one result per draw
#'cov.sample <- array(replicate(20, RandomMatrix(40, 1, 1, 10)), c(40, 40, 20))
#'dim(PCScoreCorrelation(means, cov.sample, taxons))
#'
#'\dontrun{
#'##Plots list can be displayed using plot_grid()
#'library(cowplot)
#'pc.score.output <- PCScoreCorrelation(means, cov.matrix, taxons, TRUE)
#'plot_grid(plotlist = pc.score.output$plots)
#'}

PCScoreCorrelation <- function(means, cov.matrix, taxons = names(means), show.plots = FALSE){
  .check_not_fit(cov.matrix, "cov.matrix")
  sampled <- .is_sample(cov.matrix)
  if(sampled && show.plots){
    warning("show.plots is ignored for a posterior sample of cov.matrix: no plots are made per draw.", call. = FALSE)
    show.plots <- FALSE
  }
  if(is.data.frame(means) || (!is.array(means) && !is.list(means)))
    stop("means must be in a list or an array.")
  if(!sampled && !isSymmetric(cov.matrix)) stop("covariance matrix must be symmetric.")
  if(is.list(means)){
    mean.array <- do.call(rbind, means)
  }  else{ 
    mean.array <- means
    if(is.null(taxons)) taxons <- rownames(means)
  }
  if(is.null(taxons)) taxons <- paste0("taxon", seq_len(nrow(mean.array)))
  if(length(taxons) != nrow(mean.array))
    stop("length of taxons (", length(taxons), ") must equal the number of means (", nrow(mean.array), ").")
  n.taxon <- length(taxons)-1
  if(n.taxon > dim(cov.matrix)[1]) n.taxon <- dim(cov.matrix)[1]
  if(sampled){
    n.means <- nrow(mean.array)
    mean.array <- as.matrix(mean.array)
    one <- function(W){
      if(!isSymmetric(unname(W))) stop("covariance matrix must be symmetric.")
      scores <- mean.array %*% eigen(W, symmetric = TRUE)$vectors[, seq_len(n.taxon), drop = FALSE]
      r <- cor(scores)
      out <- matrix(1, n.taxon, n.taxon)
      # the same t test as cor.test, for all pairs at once
      t.stat <- r * sqrt((n.means - 2)/(1 - r^2))
      p <- 2 * pt(-abs(t.stat), n.means - 2)
      out[lower.tri(out)] <- r[lower.tri(r)]
      out[upper.tri(out)] <- t(p)[upper.tri(p)]
      out
    }
    if(n.means < 3 && n.taxon > 1L) stop("not enough finite observations")
    results <- lapply(.sample_list(cov.matrix, arg = "cov.matrix"), one)
    return(.restore_sample(results, cov.matrix))
  }
  
  W.pc <- eigen(cov.matrix)
  proj.med <- as.matrix(mean.array) %*% W.pc$vectors
  colnames(proj.med) <- paste0("PC", seq_len(ncol(proj.med)))
  
  mat.pcs.deriva <- matrix(1 , ncol = n.taxon, nrow = n.taxon)
  if(show.plots){ 
    plots <- vector("list", (n.taxon^2 - n.taxon)/2)
    current.plot <- 1
  }
  x = NULL
  y = NULL
  for(i in seq_len(n.taxon)){
    for (j in seq_len(i)){
      if(j != i){
        test = cor.test(proj.med[,i], proj.med[,j])
        mat.pcs.deriva[i,j] <- test$estimate
        mat.pcs.deriva [j,i] <- test$p.value
        if(show.plots){
          plots[[current.plot]] <- ggplot(data.frame(x = proj.med[,i], 
                                                     y = proj.med[,j], 
                                                     taxons = taxons),
                                          aes(.data$x, .data$y)) +
                                   geom_text(aes(label = .data$taxons)) + 
                                   geom_smooth(method = "lm", color = 'black') + 
                                   labs(x = paste0("PC", i), y = paste0("PC", j)) + 
                                   theme_bw()
          current.plot <- current.plot + 1
        }
      }
    }
  }
  if(show.plots) return(list("correlation_p.value" = mat.pcs.deriva, "plots" = plots))
  else return(mat.pcs.deriva) ## a diagonal inferior sao as correlacoes e a superior o valor de p
}
