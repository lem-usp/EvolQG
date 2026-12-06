# Compare matrices via Krzanowski Correlation

Calculates covariance matrix correlation via Krzanowski Correlation

## Usage

``` r
KrzCor(cov.x, cov.y, ...)

# Default S3 method
KrzCor(cov.x, cov.y, ret.dim = NULL, ...)

# S3 method for class 'list'
KrzCor(
  cov.x,
  cov.y = NULL,
  ret.dim = NULL,
  repeat.vector = NULL,
  parallel = FALSE,
  baseline = TRUE,
  ...
)

# S3 method for class 'mcmc_sample'
KrzCor(cov.x, cov.y, ret.dim = NULL, parallel = FALSE, baseline = TRUE, ...)
```

## Arguments

- cov.x:

  Single covariance matrix or list of covariance matrices. If single
  matrix is supplied, it is compared to cov.y. If list is supplied and
  no cov.y is suplied, all matrices are compared to each other. If cov.y
  is supplied, all matrices in list are compared to it.

- cov.y:

  First argument is compared to cov.y. Optional if cov.x is a list.

- ...:

  additional arguments passed to other methods

- ret.dim:

  number of retained dimensions in the comparison, default for nxn
  matrix is n/2-1 (rounded, and at least 1)

- repeat.vector:

  Vector of repeatabilities for correlation correction.

- parallel:

  if TRUE and a list is passed, computations are done in parallel. Some
  foreach back-end must be registered, like doParallel or doMC.

- baseline:

  Only used when both arguments are posterior samples. If TRUE (the
  default) the same comparison is also done within each sample, every
  draw against another draw of its own sample, and the result is a
  [`posterior_comparison`](https://diogro.github.io/evolqg/reference/posterior_comparison.md)
  that holds this baseline. If FALSE a plain numeric vector is returned.
  For a list of samples the baseline of each sample fills the diagonal
  of every comparison matrix, unless `repeat.vector` is given.

## Value

If cov.x and cov.y are passed, returns Krzanowski correlation

If cov.x is a list and cov.y is passed, same as above, but for all
matrices in cov.x.

If cov.x and cov.y are samples, a numeric vector with one correlation
per draw, of class
[`posterior_comparison`](https://diogro.github.io/evolqg/reference/posterior_comparison.md).
If one is a sample and the other a single matrix, a data frame with one
row per draw (a `.id` column and the correlation). If cov.x is a list of
m samples and cov.y is NULL, an m x m x draws array whose slice i is the
matrix the list method returns for draw i (comparisons in the lower
triangle, zeros above it, and on the diagonal the baseline, or the
repeatabilities if repeat.vector is given), with the names of the list
as dimnames. If cov.y is a matrix or a sample, a draws x m matrix of the
correlation of each population with cov.y (draw i with draw i of a
sample), columns named after the list.

If only a list is passed to cov.x, a matrix of Krzanowski correlation
values. If repeat.vector is passed, comparison matrix is corrected above
diagonal and repeatabilities returned in diagonal.

## Details

**Posterior samples.** `cov.x` and `cov.y` can also be a posterior
sample of covariance matrices: an `mcmc_sample` (draws x traits x
traits, from
[`BayesianCalculateMatrix`](https://diogro.github.io/evolqg/reference/BayesianCalculateMatrix.md))
or a numeric traits x traits x draws array, as returned by
`stanimal::fit_draws(fit)$G`. Both layouts give the same numbers, and
they can be mixed. Two samples are compared draw by draw and must have
the same number of draws. A sample and a single matrix (in either order,
the comparison is symmetric) compare every draw with the matrix. A plain
list of samples (one per population, same number of draws) is compared
draw by draw with the list method. Passing a whole fit (`fit_draws(fit)`
instead of `fit_draws(fit)$G`) is an error.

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

Krzanowski, W. J. (1979). Between-Groups Comparison of Principal
Components. Journal of the American Statistical Association, 74(367),
703. doi:10.2307/2286995

## See also

[`RandomSkewers`](https://diogro.github.io/evolqg/reference/RandomSkewers.md),[`KrzProjection`](https://diogro.github.io/evolqg/reference/KrzProjection.md),[`MantelCor`](https://diogro.github.io/evolqg/reference/MantelCor.md)

## Author

Diogo Melo, Guilherme Garcia

## Examples

``` r
c1 <- RandomMatrix(10, 1, 1, 10)
c2 <- RandomMatrix(10, 1, 1, 10)
c3 <- RandomMatrix(10, 1, 1, 10)
KrzCor(c1, c2)
#>       krz 
#> 0.4637085 

KrzCor(list(c1, c2, c3))
#>           1         2 3
#> 1 0.0000000 0.0000000 0
#> 2 0.4637085 0.0000000 0
#> 3 0.3617902 0.3244319 0
# \donttest{
reps <- unlist(lapply(list(c1, c2, c3), MonteCarloRep, 10, KrzCor, iterations = 10))
KrzCor(list(c1, c2, c3), repeat.vector = reps)
#>           1         2         3
#> 1 0.9259120 0.4973240 0.4002874
#> 2 0.4637085 0.9389482 0.3564533
#> 3 0.3617902 0.3244319 0.8822673

c4 <- RandomMatrix(10)
KrzCor(list(c1, c2, c3), c4)
#> [1] 0.3605389 0.3665094 0.3543897
# }

if (FALSE) { # \dontrun{
#Multiple threads can be used with some foreach backend library, like doParallel or doMC
library(doParallel)
registerDoParallel(cores = 2)
KrzCor(list(c1, c2, c3), parallel = TRUE)
} # }

# posterior samples: traits x traits x draws arrays, like stanimal::fit_draws(fit)$G
G1 <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
G2 <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
KrzCor(G1, G2)                        # one value per draw
#> KrzCor between two posterior samples, 5 draws
#>             mean median   2.5% 97.5%
#> between    0.331  0.234  0.209 0.526
#> within.x   0.205  0.133  0.001 0.664
#> within.y   0.292  0.152  0.032 0.865
#> difference 0.083  0.065 -0.178 0.399
#> within: each sample against its own draws in another order, the values expected
#> when the two matrices are the same. difference: between minus the mean of the two.
#> Proportion of draws with a lower similarity between than within: 0.4
KrzCor(list(pop1 = G1, pop2 = G2))    # 2 x 2 x 5 array
#> , , 1
#> 
#>           pop1       pop2
#> pop1 0.1692090 0.00000000
#> pop2 0.2241883 0.01931799
#> 
#> , , 2
#> 
#>             pop1      pop2
#> pop1 0.001242348 0.0000000
#> pop2 0.534090261 0.2082339
#> 
#> , , 3
#> 
#>           pop1      pop2
#> pop1 0.1325993 0.0000000
#> pop2 0.2074858 0.1520065
#> 
#> , , 4
#> 
#>           pop1      pop2
#> pop1 0.7194765 0.0000000
#> pop2 0.2344971 0.1422315
#> 
#> , , 5
#> 
#>              pop1      pop2
#> pop1 0.0006951948 0.0000000
#> pop2 0.4570436101 0.9375985
#> 
```
