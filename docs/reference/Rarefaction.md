# Rarefaction analysis via resampling

Calculates the repeatability of a statistic of the data, such as
correlation or covariance matrix, via bootstrap resampling with varying
sample sizes, from 3 to the size of the original data.

## Usage

``` r
Rarefaction(
  ind.data,
  ComparisonFunc,
  ...,
  num.reps = 10,
  correlation = FALSE,
  replace = FALSE,
  parallel = FALSE
)
```

## Arguments

- ind.data:

  Matrix of residuals or individual measurments

- ComparisonFunc:

  comparison function

- ...:

  Additional arguments passed to ComparisonFunc

- num.reps:

  number of populations sampled per sample size

- correlation:

  If TRUE, correlation matrix is used, else covariance matrix. MantelCor
  always uses correlation matrix.

- replace:

  If true, samples are taken with replacement

- parallel:

  if TRUE computations are done in parallel. Some foreach back-end must
  be registered, like doParallel or doMC.

## Value

returns the mean value of comparisons from samples to original
statistic, for all sample sizes.

## Details

Samples of various sizes, by default without replacement (see
`replace`), are taken from the full population, a statistic calculated
and compared to the full population statistic.

A specialized plotting function displays the results in publication
quality.

Bootstraping may be misleading with very small sample sizes. Use with
caution if original sample sizes are small.

## See also

[`BootstrapRep`](https://diogro.github.io/evolqg/reference/BootstrapRep.md)

## Author

Diogo Melo, Guilherme Garcia

## Examples

``` r
ind.data <- iris[1:50,1:4]

results.RS <- Rarefaction(ind.data, RandomSkewers, num.reps = 5)
#Easy parsing of results: mean comparison per sample size
sapply(results.RS, mean)
#>         3         4         5         6         7         8         9        10 
#> 0.6547509 0.8004077 0.8558183 0.8920252 0.9040555 0.9138479 0.9112552 0.9505770 
#>        11        12        13        14        15        16        17        18 
#> 0.9220698 0.9355063 0.9443317 0.9414562 0.9463316 0.9442542 0.9557100 0.9812345 
#>        19        20        21        22        23        24        25        26 
#> 0.9526986 0.9785264 0.9731785 0.9795595 0.9743882 0.9802887 0.9799810 0.9779320 
#>        27        28        29        30        31        32        33        34 
#> 0.9799248 0.9777005 0.9862956 0.9807988 0.9863087 0.9916706 0.9869827 0.9876414 
#>        35        36        37        38        39        40        41        42 
#> 0.9936424 0.9920711 0.9913461 0.9916797 0.9945540 0.9973468 0.9963476 0.9952893 
#>        43        44        45        46        47        48        49        50 
#> 0.9971332 0.9962931 0.9968944 0.9991026 0.9984331 0.9996870 0.9997589 1.0000000 

# \donttest{
results.Mantel <- Rarefaction(ind.data, MatrixCor, correlation = TRUE, num.reps = 5)
results.KrzCov <- Rarefaction(ind.data, KrzCor, num.reps = 5)
results.PCA <- Rarefaction(ind.data, PCAsimilarity, num.reps = 5)
# }

if (FALSE) { # \dontrun{
#Multiple threads can be used with some foreach backend library, like doMC or doParallel
library(doParallel)
registerDoParallel(cores = 2)
results.KrzCov <- Rarefaction(ind.data, KrzCor, num.reps = 5, parallel = TRUE)
} # }
```
