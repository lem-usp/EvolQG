# Compare matrices using PCA similarity factor

Compare matrices using PCA similarity factor

## Usage

``` r
PCAsimilarity(cov.x, cov.y, ...)

# Default S3 method
PCAsimilarity(cov.x, cov.y, ret.dim = NULL, ...)

# S3 method for class 'list'
PCAsimilarity(
  cov.x,
  cov.y = NULL,
  ...,
  repeat.vector = NULL,
  parallel = FALSE,
  baseline = TRUE
)

# S3 method for class 'mcmc_sample'
PCAsimilarity(cov.x, cov.y, ..., parallel = FALSE, baseline = TRUE)
```

## Arguments

- cov.x:

  Single covariance matrix or list of covariance matrices. If cov.x is a
  single matrix, it is compared to cov.y. If cov.x is a list and no
  cov.y is supplied, all matrices are compared to each other. If cov.x
  is a list and cov.y is supplied, all matrices in cov.x are compared to
  cov.y.

- cov.y:

  First argument is compared to cov.y.

- ...:

  additional arguments passed to other methods

- ret.dim:

  number of retained dimensions in the comparison. Defaults to all.

- repeat.vector:

  Vector of repeatabilities for correlation correction.

- parallel:

  if TRUE computations are done in parallel. Some foreach back-end must
  be registered, like doParallel or doMC.

- baseline:

  Only used when both arguments are posterior samples. If TRUE (the
  default) the same comparison is also done within each sample, every
  draw against another draw of its own sample, and the result is a
  [`posterior_comparison`](https://diogro.github.io/evolqg/reference/posterior_comparison.md)
  that holds this baseline. If FALSE a plain numeric vector is returned.
  For a list of samples the baseline of each sample fills the diagonal
  of every comparison matrix, unless `repeat.vector` is given.

## Value

Ratio of projected variance to total variance

For two samples, a numeric vector with one value per draw, of class
[`posterior_comparison`](https://diogro.github.io/evolqg/reference/posterior_comparison.md).
For a sample and a single matrix, a data frame with one row per draw.
For a list of m samples and no cov.y, an m x m x draws array of the
comparison matrices of the list method (comparisons in the lower
triangle, repeatabilities on the diagonal if repeat.vector is given),
with the list names as dimnames. For a list of samples and a matrix or
sample cov.y, a draws x m matrix, columns named after the list.

## Details

**Posterior samples.** `cov.x` and `cov.y` can also be a posterior
sample of covariance matrices: an `mcmc_sample` (draws x traits x
traits) or a numeric traits x traits x draws array, as returned by
`stanimal::fit_draws(fit)$G`. Both layouts give the same numbers and can
be mixed. Two samples are compared draw by draw and must have the same
number of draws. A sample and a single matrix (in either order) compare
every draw with the matrix. A plain list of samples (one per population)
is compared draw by draw with the list method. Passing a whole fit
instead of one of its matrix samples is an error.

## Reading the posterior of a comparison

Each draw of a posterior carries estimation error, so the similarity
between two draws is lower than the similarity between the matrices they
estimate. Two samples from the same posterior do not give 1. For two
samples the result therefore includes a baseline: the same comparison
within each sample, every draw against another draw of its own sample,
which shows the values expected when the two matrices are the same.
Printing the result shows the between-sample values, the two baselines
and their difference, see
[`posterior_comparison`](https://diogro.github.io/evolqg/reference/posterior_comparison.md).
A sample compared with a single matrix has no baseline.

## References

Singhal, A. and Seborg, D. E. (2005), Clustering multivariate
time-series data. J. Chemometrics, 19: 427-438. doi: 10.1002/cem.945

## See also

[`KrzProjection`](https://diogro.github.io/evolqg/reference/KrzProjection.md),[`KrzCor`](https://diogro.github.io/evolqg/reference/KrzCor.md),[`RandomSkewers`](https://diogro.github.io/evolqg/reference/RandomSkewers.md),[`MantelCor`](https://diogro.github.io/evolqg/reference/MantelCor.md)

## Author

Edgar Zanella Alvarenga

## Examples

``` r
c1 <- RandomMatrix(10)
c2 <- RandomMatrix(10)
PCAsimilarity(c1, c2)
#> PCAsimilarity 
#>     0.4087816 

m.list <- RandomMatrix(10, 3)
PCAsimilarity(m.list)
#>           1         2 3
#> 1 0.0000000 0.0000000 0
#> 2 0.2084518 0.0000000 0
#> 3 0.2724290 0.5406082 0

PCAsimilarity(m.list, c1)
#> [1] 0.1937811 0.4809443 0.2666163

# posterior samples: traits x traits x draws arrays, like stanimal::fit_draws(fit)$G
G1 <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
G2 <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
PCAsimilarity(G1, G2)
#> PCAsimilarity between two posterior samples, 5 draws
#>              mean median   2.5% 97.5%
#> between     0.506  0.426  0.287 0.862
#> within.x    0.582  0.554  0.371 0.814
#> within.y    0.718  0.762  0.498 0.864
#> difference -0.144 -0.267 -0.313 0.132
#> within: each sample against its own draws in another order, the values expected
#> when the two matrices are the same. difference: between minus the mean of the two.
#> Proportion of draws with a lower similarity between than within: 0.6
PCAsimilarity(list(pop1 = G1, pop2 = G2))
#> , , 1
#> 
#>           pop1      pop2
#> pop1 0.3541590 0.0000000
#> pop2 0.4256867 0.4845728
#> 
#> , , 2
#> 
#>           pop1      pop2
#> pop1 0.6476230 0.0000000
#> pop2 0.9017812 0.8646667
#> 
#> , , 3
#> 
#>           pop1      pop2
#> pop1 0.5541997 0.0000000
#> pop2 0.2713869 0.6185498
#> 
#> , , 4
#> 
#>           pop1     pop2
#> pop1 0.8328380 0.000000
#> pop2 0.5062764 0.762344
#> 
#> , , 5
#> 
#>           pop1     pop2
#> pop1 0.5229485 0.000000
#> pop2 0.4238693 0.858559
#> 
```
