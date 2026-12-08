# Matrix distance

Calculates Distances between covariance matrices.

## Usage

``` r
MatrixDistance(cov.x, cov.y, distance, ...)

# Default S3 method
MatrixDistance(cov.x, cov.y, distance = c("OverlapDist", "RiemannDist"), ...)

# S3 method for class 'list'
MatrixDistance(
  cov.x,
  cov.y = NULL,
  distance = c("OverlapDist", "RiemannDist"),
  ...,
  parallel = FALSE
)
```

## Arguments

- cov.x:

  Single covariance matrix or list of covariance matrices. If single
  matrix is supplied, it is compared to cov.y. If list is supplied and
  no cov.y is supplied, all matrices are compared. If cov.y is supplied,
  all matrices in list are compared to it.

- cov.y:

  First argument is compared to cov.y. Optional if cov.x is a list.

- distance:

  distance function for use in calculation. Currently supports "Riemann"
  and "Overlap".

- ...:

  additional arguments passed to other methods

- parallel:

  if TRUE and a list is passed, computations are done in parallel. Some
  foreach back-end must be registered, like doParallel or doMC. For
  posterior samples the draws are distributed.

## Value

If cov.x and cov.y are passed, returns distance between them.

Posterior samples (a traits x traits x draws array from
[`stanimal::fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.html),
or an `mcmc_sample`) give one distance per draw, as a numeric vector.
Two samples are paired draw by draw and need the same number of draws, a
sample and a single matrix reuse the matrix for every draw. For
`"OverlapDist"` the random vectors are drawn once and shared by all
draws, so differences between draws come from the matrices. The result
then depends on the RNG state only through that single set of vectors
(use [`set.seed()`](https://rdrr.io/r/base/Random.html) for
reproducibility).

For a plain list of samples (one per population, same number of draws)
the list method is run once per draw and a list with one element per
draw is returned, each element being what the list method returns for
that draw (a matrix of distances, or a data frame if `cov.y` is given).

If is a list cov.x and cov.y are passed, same as above, but for all
matrices in cov.x.

If only a list is passed to cov.x, a matrix of Distances is returned

## Reading the posterior of a distance

Each draw of a posterior carries estimation error, so the distance
between two draws is larger than the distance between the matrices they
estimate. Two samples from the same posterior do not give 0. For two
samples the result therefore includes a baseline: the same comparison
within each sample, every draw against another draw of its own sample,
which shows the values expected when the two matrices are the same.
Printing the result shows the between-sample values, the two baselines
and their difference, see
[`posterior_comparison`](https://diogro.github.io/evolqg/reference/posterior_comparison.md).
A sample compared with a single matrix has no baseline. Pass
`baseline = FALSE` to skip it and get a plain numeric vector.

## See also

[`RiemannDist`](https://diogro.github.io/evolqg/reference/RiemannDist.md),[`OverlapDist`](https://diogro.github.io/evolqg/reference/OverlapDist.md)

## Author

Diogo Melo

## Examples

``` r
c1 <- RandomMatrix(10)
c2 <- RandomMatrix(10)
c3 <- RandomMatrix(10)
MatrixDistance(c1, c2, "OverlapDist")
#> [1] 1
MatrixDistance(c1, c2, "RiemannDist")
#> [1] 25.69522

# Compare multiple matrices
MatrixDistance(list(c1, c2, c3), distance = "OverlapDist")
#>           1 2 3
#> 1 0.0000000 0 0
#> 2 1.0000000 0 0
#> 3 0.9999195 1 0

# Compare multiple matrices to a target matrix
c4 <- RandomMatrix(10)
MatrixDistance(list(c1, c2, c3), c4)
#>          V1
#> 1 0.9999999
#> 2 0.9999995
#> 3 1.0000000

# posterior samples: traits x traits x draws arrays, as from stanimal::fit_draws(fit)$G
sims <- array(replicate(20, RandomMatrix(5, 1, 1, 5)), c(5, 5, 20))
sims2 <- array(replicate(20, RandomMatrix(5, 1, 1, 5)), c(5, 5, 20))
MatrixDistance(sims, sims2, "RiemannDist")
#> RiemannDist between two posterior samples, 20 draws
#>              mean median   2.5%  97.5%
#> between     6.946  7.063  4.508 10.248
#> within.x    7.924  7.490  6.524 13.080
#> within.y    6.517  6.075  4.567  9.035
#> difference -0.275 -0.151 -2.844  2.369
#> within: each sample against its own draws in another order, the values expected
#> when the two matrices are the same. difference: between minus the mean of the two.
#> Proportion of draws with a larger distance between than within: 0.45
MatrixDistance(sims, c1[1:5, 1:5], "OverlapDist", iterations = 1000)
#>  [1] 0.9188703 0.9311345 0.9216698 0.9160304 0.9799956 0.8848082 0.8539302
#>  [8] 0.9166247 0.8334766 0.8938898 0.8783753 0.7761704 0.7923975 0.8895661
#> [15] 0.9760213 0.8306095 0.9293608 0.9023824 0.9074567 0.9174627
```
