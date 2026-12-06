# Compare matrices via RandomSkewers

Calculates covariance matrix correlation via random skewers

## Usage

``` r
RandomSkewers(cov.x, cov.y, ...)

# Default S3 method
RandomSkewers(cov.x, cov.y, num.vectors = 10000, ...)

# S3 method for class 'list'
RandomSkewers(
  cov.x,
  cov.y = NULL,
  num.vectors = 10000,
  repeat.vector = NULL,
  parallel = FALSE,
  baseline = TRUE,
  ...
)

# S3 method for class 'mcmc_sample'
RandomSkewers(
  cov.x,
  cov.y,
  num.vectors = 10000,
  parallel = FALSE,
  shared.vectors = FALSE,
  baseline = TRUE,
  ...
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

- ...:

  additional arguments passed to other methods.

- num.vectors:

  Number of random vectors used in comparison.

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

- shared.vectors:

  Only used when `cov.x` is an `mcmc_sample` (or a stanimal array). If
  FALSE (default) every draw gets its own random vectors, as
  `RandomSkewers` on single matrices does. If TRUE one set of vectors is
  drawn and used for all draws, which is much faster and makes the
  differences between draws reflect the matrices only. It changes the
  random stream, so seeded results differ from the default.

## Value

If cov.x and cov.y are passed, returns average value of response vectors
correlation ('correlation'), significance ('probability') and standard
deviation of response vectors correlation ('correlation_sd')

If cov.x and cov.y are passed, same as above, but for all matrices in
cov.x.

If only a list is passed to cov.x, a matrix of RandomSkewers average
values and probabilities of all comparisons. All pairwise comparisons in
a list share the same random vectors, which are drawn once per call. If
repeat.vector is passed, comparison matrix is corrected above diagonal
and repeatabilities returned in diagonal.

For two samples, a numeric vector with the correlation of each draw (the
probability and standard deviation are not returned). For a sample and a
single matrix, a data frame with one row per draw (a `.id` column,
correlation, probability and correlation_sd). That probability is the
test of one draw against the null distribution of random vectors, not a
posterior probability. For a list of m samples and no cov.y, an m x m x
draws array of the correlations (comparisons in the lower triangle,
repeatabilities on the diagonal if repeat.vector is given, list names as
dimnames). The probabilities are dropped: they compare each pair with a
null distribution and have no meaning as a posterior summary. For a list
of samples and a matrix or sample cov.y, a draws x m matrix of
correlations, columns named after the list.

## Details

**Posterior samples.** `cov.x` and `cov.y` can also be a posterior
sample of covariance matrices: an `mcmc_sample` (draws x traits x
traits) or a numeric traits x traits x draws array, as returned by
`stanimal::fit_draws(fit)$G`. Both layouts give the same numbers and can
be mixed. Two samples are compared draw by draw and must have the same
number of draws. A sample and a single matrix (in either order) compare
every draw with the matrix. Passing a whole fit instead of one of its
matrix samples is an error.

Random vectors: for one sample against another sample or a matrix, each
draw calls `RandomSkewers` on a pair of matrices and so draws its own
random vectors (default, `shared.vectors = FALSE`, this is how the
method always behaved, and with 10000 vectors it takes about 8 ms per
draw for 10 traits). Use `shared.vectors = TRUE` to draw them once. For
a plain list of samples (one per population) one set of random vectors
is drawn per call and shared by all draws and all populations, so
differences between draws reflect only the matrices.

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

Cheverud, J. M., and Marroig, G. (2007). Comparing covariance matrices:
Random skewers method compared to the common principal components model.
Genetics and Molecular Biology, 30, 461-469.

## See also

[`KrzCor`](https://diogro.github.io/evolqg/reference/KrzCor.md),[`MantelCor`](https://diogro.github.io/evolqg/reference/MantelCor.md),[`DeltaZCorr`](https://diogro.github.io/evolqg/reference/DeltaZCorr.md)

## Author

Diogo Melo, Guilherme Garcia

## Examples

``` r
c1 <- RandomMatrix(10, 1, 1, 10)
c2 <- RandomMatrix(10, 1, 1, 10)
c3 <- RandomMatrix(10, 1, 1, 10)
RandomSkewers(c1, c2)
#>    correlation    probability correlation_sd 
#>      0.2563213      0.2217000      0.2347711 

RandomSkewers(list(c1, c2, c3))
#> $correlations
#>           1         2 3
#> 1 0.0000000 0.0000000 0
#> 2 0.2571448 0.0000000 0
#> 3 0.4166689 0.1384795 0
#> 
#> $probabilities
#>        1      2 3
#> 1 0.0000 0.0000 0
#> 2 0.2128 0.0000 0
#> 3 0.0983 0.3383 0
#> 

# posterior samples: traits x traits x draws arrays, like stanimal::fit_draws(fit)$G
G1 <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
G2 <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
RandomSkewers(G1, G2, num.vectors = 100)
#> RandomSkewers between two posterior samples, 5 draws
#>              mean median   2.5% 97.5%
#> between     0.478  0.485  0.385 0.566
#> within.x    0.504  0.546  0.379 0.583
#> within.y    0.456  0.446  0.364 0.531
#> difference -0.001  0.003 -0.055 0.034
#> within: each sample against its own draws in another order, the values expected
#> when the two matrices are the same. difference: between minus the mean of the two.
#> Proportion of draws with a lower similarity between than within: 0.4
RandomSkewers(list(pop1 = G1, pop2 = G2), num.vectors = 100)
#> , , 1
#> 
#>           pop1      pop2
#> pop1 0.6218149 0.0000000
#> pop2 0.5496483 0.3758733
#> 
#> , , 2
#> 
#>           pop1      pop2
#> pop1 0.4510619 0.0000000
#> pop2 0.4559270 0.4277433
#> 
#> , , 3
#> 
#>           pop1      pop2
#> pop1 0.3773925 0.0000000
#> pop2 0.4194708 0.5089812
#> 
#> , , 4
#> 
#>           pop1      pop2
#> pop1 0.5348596 0.0000000
#> pop2 0.5037241 0.5807637
#> 
#> , , 5
#> 
#>           pop1     pop2
#> pop1 0.6194849 0.000000
#> pop2 0.4801537 0.468668
#> 
# \donttest{
reps <- unlist(lapply(list(c1, c2, c3), MonteCarloRep, sample.size = 10,
                                        RandomSkewers, num.vectors = 100,
                                        iterations = 10))
RandomSkewers(list(c1, c2, c3), repeat.vector = reps)
#> $correlations
#>           1         2         3
#> 1 0.8902729 0.2993636 0.4711238
#> 2 0.2588985 0.8401132 0.1581716
#> 3 0.4178400 0.1362733 0.8835412
#> 
#> $probabilities
#>        1      2 3
#> 1 0.0000 0.0000 0
#> 2 0.2218 0.0000 0
#> 3 0.1047 0.3457 0
#> 

c4 <- RandomMatrix(10)
RandomSkewers(list(c1, c2, c3), c4)
#>   correlation probability correlation_sd
#> 1   0.2159325      0.2647      0.1901842
#> 2   0.2609239      0.2249      0.1966564
#> 3   0.2718507      0.2160      0.2083398
# }
if (FALSE) { # \dontrun{
#Multiple threads can be used with some foreach backend library, like doParallel or doMC
library(doParallel)
registerDoParallel(cores = 2)
RandomSkewers(list(c1, c2, c3), parallel = TRUE)
} # }
```
