# Random Skewers projection

Uses Bayesian posterior samples of a set of covariance matrices to
identify directions of the morphospace in which these matrices differ in
their amount of genetic variance.

## Usage

``` r
RSProjection(cov.matrix.array, p = 0.95, num.vectors = 1000)

PlotRSprojection(rs_proj, cov.matrix.array, p = 0.95, ncols = 5)
```

## Arguments

- cov.matrix.array:

  Array with dimensions traits x traits x populations x MCMCsamples. At
  least two populations are needed. It can also be a named list with one
  posterior sample per population (traits x traits x draws arrays such
  as `stanimal::fit_draws(fit)$G`, or `mcmc_sample` objects), all with
  the same number of draws. The list is assembled into the 4-d array,
  with the names as population names.

- p:

  significance threshold for comparison of variation in each random
  direction

- num.vectors:

  number of random vectors

- rs_proj:

  output from RSProjection

- ncols:

  number of columns in plot

## Value

projection of all matrices in all random vectors

set of random vectors and confidence intervals for the projections

eigen decomposition of the random vectors in directions with significant
differences of variations

## Details

The random vectors are drawn once and shared by all matrices and all
posterior draws, so differences between draws and populations come from
the matrices. For the plot, the eigenvectors in `rs_proj` are shared in
the same way.

## References

Aguirre, J. D., E. Hine, K. McGuigan, and M. W. Blows. "Comparing G:
multivariate analysis of genetic variation in multiple populations."
Heredity 112, no. 1 (2014): 21-29.

## Examples

``` r
# small MCMCsample to reduce run time, acctual sample should be larger
data(dentus)
cov.matrices = dlply(dentus, .(species), function(x) lm(as.matrix(x[,1:4])~1)) |>
               laply(function(x) BayesianCalculateMatrix(x, samples = 50)$Ps)
cov.matrices = aperm(cov.matrices, c(3, 4, 1, 2))
# the same with a list of samples, one per population
k <- 4; n <- 20
draws <- function() array(replicate(n, RandomMatrix(k, 1, 1, 5)), c(k, k, n))
post <- list(popA = draws(), popB = draws())
rs_post = RSProjection(post, p = 0.8, num.vectors = 100)
#> Warning: There were <= 1 significant vectors, try a larger num.vectors or lower p
# \donttest{
rs_proj = RSProjection(cov.matrices, p = 0.8)
PlotRSprojection(rs_proj, cov.matrices, ncols = 5)

# }
```
