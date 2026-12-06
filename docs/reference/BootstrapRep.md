# Bootstrap analysis via resampling

Calculates the repeatability of the covariance matrix of the supplied
data via bootstrap resampling

## Usage

``` r
BootstrapRep(
  ind.data,
  ComparisonFunc,
  iterations = 1000,
  sample.size = dim(ind.data)[1],
  correlation = FALSE,
  parallel = FALSE,
  ...
)
```

## Arguments

- ind.data:

  Matrix of residuals or individual measurements

- ComparisonFunc:

  comparison function

- iterations:

  Number of resamples to take

- sample.size:

  Size of resamples, default is the same size as ind.data

- correlation:

  If TRUE, correlation matrix is used, else covariance matrix.

- parallel:

  if TRUE computations are done in parallel. Some foreach backend must
  be registered, like doParallel or doMC.

- ...:

  Additional arguments passed to ComparisonFunc.

## Value

returns the mean repeatability, that is, the mean value of comparisons
from samples to original statistic.

## Details

Samples with replacement are taken from the full population, a statistic
calculated and compared to the full population statistic.

Resamples are drawn in the main process, in the same order whether or
not `parallel = TRUE`, so the resampled populations (and the result, for
deterministic comparison functions) do not depend on the number of
workers. Resamples for which the comparison fails or returns NA are
redrawn, up to 100 times per resample, after which an error is raised; a
single warning reports that redraws happened.

## See also

[`MonteCarloStat`](https://diogro.github.io/evolqg/reference/MonteCarloStat.md),
[`AlphaRep`](https://diogro.github.io/evolqg/reference/AlphaRep.md)

## Author

Diogo Melo, Guilherme Garcia

## Examples

``` r
BootstrapRep(iris[,1:4], MantelCor, iterations = 5, correlation = TRUE)
#> [1] 0.9994218
             
BootstrapRep(iris[,1:4], RandomSkewers, iterations = 50)
#> [1] 0.9969778

BootstrapRep(iris[,1:4], KrzCor, iterations = 50, correlation = TRUE)
#> [1] 0.9975301

BootstrapRep(iris[,1:4], PCAsimilarity, iterations = 50)
#> [1] 0.9993716

#Multiple threads can be used with some foreach backend library, like doMC or doParallel
#library(doParallel)
##Windows:
#cl <- makeCluster(2)
#registerDoParallel(cl)
##Mac and Linux:
#registerDoParallel(cores = 2)
#BootstrapRep(iris[,1:4], PCAsimilarity,
#             iterations = 5,
#             parallel = TRUE)
```
