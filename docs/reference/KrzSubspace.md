# Krzanowski common subspaces analysis

Calculates the subspace most similar across a set of covariance
matrices.

## Usage

``` r
KrzSubspace(cov.matrices, k = NULL, parallel = FALSE)
```

## Arguments

- cov.matrices:

  list of covariance matrices, or a list of posterior samples of
  covariance matrices, one sample per population (see Details).

- k:

  number of dimensions to be retained in calculating the subspace. Must
  be between 1 and the number of traits. Default is
  `max(1, round(p/2 - 1))`, where p is the number of traits.

- parallel:

  Only used for a list of posterior samples. If TRUE the draws are split
  into one block per worker of the registered foreach back-end (like
  doParallel or doMC) and the blocks are run in parallel. Worth using
  with many traits, where the eigen decompositions dominate the time.

## Value

H shared space matrix

k_eVals_H eigen values for shared space matrix, maximum value for each
is the number of matrices, representing a fully shared direction

k_eVec_H eigen vectors of shared space matrix (a p x k matrix)

k_angles data frame with the angles (in degrees) between each population
subspace and each eigen vector of shared space matrix

## Details

**Posterior samples.** `cov.matrices` can be a named list of posterior
samples, one per population, all with the same number of draws: traits x
traits x draws arrays as returned by `stanimal::fit_draws(fit)$G`, or
`mcmc_sample` objects (draws x traits x traits), or a mix of both
layouts. Draw i of every population is compared together, so the
analysis is done once per draw and the result is a posterior. The result
is a list with

- `H`: the sample of H matrices, in the layout of the first population's
  sample.

- `k_eVals_H`: draws x k matrix with the eigenvalues of H, the posterior
  of the eigenvalues, one column (`e1`, `e2`, ...) per dimension.

- `k_eVec_H`: p x k x draws array with the eigenvectors of H.
  Eigenvectors have an arbitrary sign and can change order between
  draws, so they are not aligned. Summarise them with sign-invariant
  quantities such as `k_angles` or `H_val`.

- `k_angles`: draws x populations x k array of angles in degrees.

- `avgH`: the mean of the H matrices over draws.

- `H_val`: draws x p matrix with the variance of each draw's H along the
  eigenvectors of `avgH`, the quantity of Aguirre et al. 2014 for
  credible intervals on the shared directions. It is the same as the
  `observed` element of
  [`KrzSubspaceBootstrap`](https://diogro.github.io/evolqg/reference/KrzSubspaceBootstrap.md).

Each draw gives exactly what `KrzSubspace` gives for that draw's list of
matrices. No random numbers are used.

To plot the posterior with
[`KrzSubspaceDataFrame`](https://diogro.github.io/evolqg/reference/KrzSubspaceDataFrame.md)
and
[`PlotKrzSubspace`](https://diogro.github.io/evolqg/reference/PlotKrzSubspace.md),
which expect a list with `observed` and `random` matrices, use
`list(observed = res$H_val, random = null)`, where `null` is the
`random` element of a `KrzSubspaceBootstrap` run or any draws x p matrix
of null values.

## Note

can be used to implement the Bayesian comparison from Aguirre et al.
2014

## References

Aguirre, J. D., E. Hine, K. McGuigan, and M. W. Blows. "Comparing G:
multivariate analysis of genetic variation in multiple populations."
Heredity 112, no. 1 (2014): 21-29.

## Examples

``` r
data(dentus)
dentus.matrices = dlply(dentus, .(species), function(x) cov(x[-5]))
KrzSubspace(dentus.matrices, k = 2)
#> $H
#>            [,1]      [,2]       [,3]      [,4]
#> [1,]  2.7923380 1.6045055 -0.5837751 0.9134376
#> [2,]  1.6045055 1.8006903  0.3322239 0.5680934
#> [3,] -0.5837751 0.3322239  3.4194875 1.7251043
#> [4,]  0.9134376 0.5680934  1.7251043 1.9874842
#> 
#> $k_eVals_H
#> [1] 4.839001 4.089403
#> 
#> $k_eVec_H
#>            [,1]        [,2]
#> [1,] -0.3647450  0.70774993
#> [2,] -0.3691784  0.39620882
#> [3,] -0.6336426 -0.58153765
#> [4,] -0.5737295 -0.06263048
#> 
#> $k_angles
#>   .id        e1       e2
#> 1   A  4.972253 25.47171
#> 2   B  7.677154 24.15170
#> 3   C  9.402018 16.06536
#> 4   D 11.774415 17.00230
#> 5   E 15.037352 39.00614
#> 

# a posterior sample of covariance matrices for each of three populations
k <- 4; n <- 20
draws <- function() array(replicate(n, RandomMatrix(k, 1, 1, 5)), c(k, k, n))
post <- list(popA = draws(), popB = draws(), popC = draws())
krz <- KrzSubspace(post, k = 2)
apply(krz$k_eVals_H, 2, quantile, c(0.025, 0.975))
#>             e1       e2
#> 2.5%  2.174935 1.446994
#> 97.5% 2.947840 2.437734

if (FALSE) { # \dontrun{
# The method in Aguirre et al. 2014 can de implemented using this function as follows:

#Random input data with dimensions traits x traits x populations x MCMCsamples:
cov.matrices = aperm(aaply(1:10, 1, function(x) laply(RandomMatrix(6, 40,                    
                                                      variance = runif(6,1, 10)), 
                           identity)), 
                     c(3, 4, 1, 2))
   
Hs = alply(cov.matrices, 4, function(x) alply(x, 3)) |> llply(function(x) KrzSubspace(x, 3)$H)
avgH = Reduce("+", Hs)/length(Hs)
avgH.vec <- eigen(avgH)$vectors
MCMC.H.val = laply(Hs, function(mat) diag(t(avgH.vec) %*% mat %*% avgH.vec))

# 95% intervals for variation in shared subspace directions
apply(MCMC.H.val, 2, quantile, c(0.025, 0.975))
} # }
```
