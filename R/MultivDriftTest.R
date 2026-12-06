#'Multivariate genetic drift test for 2 populations
#'
#'This function estimates populations evolving through drift from an ancestral 
#'population, given an effective population size, number of generations separating
#'them and the ancestral G-matrix. It calculates the magnitude of morphological 
#'divergence expected and compare it to the observed magnitude of morphological 
#'change. 
#'
#'@param population1 data.frame with original measurements for the ancestral population
#'@param population2 data.frame with original measurements for the derived population
#'@param G ancestral G matrix. It can also be a posterior sample of the matrix, either a traits x traits x draws
#'array (as in \code{stanimal::fit_draws(fit)$G}) or an \code{mcmc_sample}. See Details.
#'@param Ne effective population size estimated for the populations
#'@param generations time in generations separating both populations
#'@param iterations number of simulations to perform
#'@details For a posterior sample of \code{G}, the uncertainty in \code{G} is propagated through the simulation:
#'each of the \code{iterations} replicates is simulated with its own draw of \code{G}, chosen at random from the
#'sample (without repeats when there are at least as many draws as iterations, with repeats otherwise).
#'The expected drift is then the distribution of the divergence integrated over the posterior of \code{G}, which
#'is the null a Bayesian analysis wants, and the result has the same form (and cost) as for a single matrix.
#'A per-draw result would need \code{iterations} replicates for each of thousands of draws and
#'does not answer the question of how large the divergence is expected to be given what is known about \code{G}.
#'The replicates share the random numbers with a single-matrix call: if every draw of the sample is the same matrix, the
#'result is the same as the one for that matrix with the same seed.
#'@note Each trait is estimated independently. 
#'@return list with the 95% IC magnitude of morphological change expected through 
#'drift and the range of the observed magnitude of morphological change
#'@export
#'@examples
#'\donttest{
#'data(dentus)
#'A <- dentus[dentus$species== "A",-5]
#'B <- dentus[dentus$species== "B",-5]
#'G <- cov(A)
#'MultivDriftTest(A, B, G, Ne = 1000, generations = 250)
#'
#'# a posterior sample of G: the null integrates over the draws
#'G.sample <- array(replicate(20, RandomMatrix(4, 1, 1, 5)), c(4, 4, 20))
#'MultivDriftTest(A, B, G.sample, Ne = 1000, generations = 250)
#'}
#'@references Hohenlohe, P.A ; Arnold, S.J. (2008). MIPod: a hypothesis testing framework for 
#'microevolutionary inference from patterns of divergence. 
#'American Naturalist, 171(3),
#' 366-385. doi: 10.1086/527498
#'@author Ana Paula Assis
MultivDriftTest <- function(population1, population2, G , Ne, generations, iterations = 1000){
  .check_not_fit(G, "G")
  G.sample <- .is_sample(G)
  populations <- list(as.matrix(population1), as.matrix(population2))
  std.error <- function(x) sd(x)/sqrt(length(x))
  means <- lapply(populations, function(x) apply(x, 2, mean)) 
  se <- lapply(populations, function(x) apply(x, 2, std.error))
  if(!G.sample) D <- as.matrix((G * generations) / Ne)
  n.traits <- ncol(populations[[1]])
  population1.se <- matrix(NA, nrow = iterations, ncol = n.traits)
  population2.se <- matrix(NA, nrow = iterations, ncol = ncol(populations[[2]]))
  for ( i in seq_len(n.traits)) {
    population1.se[,i] <- runif(iterations, min= means[[1]][i]-se[[1]][i],
                                max=means[[1]][i]+se[[1]][i] ) 
    population2.se[,i] <- runif(iterations, min= means[[2]][i]-se[[2]][i],
                                max=means[[2]][i]+se[[2]][i] ) }
  
  if(G.sample){
    Gs <- .sample_list(G, arg = "G")
    # one draw of G per replicate; the standard normals are drawn as .rmvnorm does
    z <- matrix(rnorm(iterations * n.traits), nrow = iterations, byrow = TRUE)
    chosen <- sample.int(length(Gs), iterations, replace = iterations > length(Gs))
    drift <- matrix(NA_real_, iterations, n.traits)
    for(d in unique(chosen)){
      rows <- which(chosen == d)
      root <- .mvn_root((Gs[[d]] * generations) / Ne)
      drift[rows, ] <- z[rows, , drop = FALSE] %*% root
    }
  } else drift <- .rmvnorm(iterations, sigma = D)
  drift.estimate <- population1.se + drift
  
  drift.delta.z <- drift.estimate - population1.se
  drift.magnitude <- sqrt(rowSums(drift.delta.z^2))
  empirical.delta.z <- population2.se - population1.se
  observed.magnitude <- sqrt(rowSums(empirical.delta.z^2))
  drift.quantile <- quantile(drift.magnitude, c(0.025,0.975))
  observed.magnitude <- range(observed.magnitude)
  lista <- list("magnitude of morphological change expected through drift" = drift.quantile, 
                "observed magnitude" = observed.magnitude)
  return(lista)
}
