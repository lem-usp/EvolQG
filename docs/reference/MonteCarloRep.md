# Parametric repeatabilities with covariance or correlation matrices

Using a multivariate normal model, random populations are generated
using the suplied covariance matrix. A statistic is calculated on the
random population and compared to the statistic calculated on the
original matrix.

## Usage

``` r
MonteCarloRep(
  cov.matrix,
  sample.size,
  ComparisonFunc,
  ...,
  iterations = 1000,
  correlation = FALSE,
  parallel = FALSE
)
```

## Arguments

- cov.matrix:

  Covariance matrix.

- sample.size:

  Size of the random populations.

- ComparisonFunc:

  comparison function.

- ...:

  Aditional arguments passed to ComparisonFunc.

- iterations:

  Number of random populations.

- correlation:

  If TRUE, correlation matrix is used, else covariance matrix. MantelCor
  and MatrixCor should always uses correlation matrix.

- parallel:

  If is TRUE and list is passed, computations are done in parallel. Some
  foreach backend must be registered, like doParallel or doMC.

## Value

returns the mean repeatability, or mean value of comparisons from
samples to original statistic.

## Details

Since this function uses multivariate normal model to generate
populations, only covariance matrices should be used, even when
computing repeatabilities for covariances matrices.

## See also

[`BootstrapRep`](https://diogro.github.io/evolqg/reference/BootstrapRep.md),
[`AlphaRep`](https://diogro.github.io/evolqg/reference/AlphaRep.md)

## Author

Diogo Melo Guilherme Garcia

## Examples

``` r
cov.matrix <- RandomMatrix(5, 1, 1, 10)

MonteCarloRep(cov.matrix, sample.size = 30, RandomSkewers, iterations = 20)
#> [1] 0.9746806

# \donttest{
MonteCarloRep(cov.matrix, sample.size = 30, RandomSkewers, num.vectors = 100, 
              iterations = 20, correlation = TRUE)
#> [1] 0.9830682
MonteCarloRep(cov.matrix, sample.size = 30, MatrixCor, correlation = TRUE)
#> [1] 0.9605796
MonteCarloRep(cov.matrix, sample.size = 30, KrzCor, iterations = 20)
#> [1] 0.9909429
MonteCarloRep(cov.matrix, sample.size = 30, KrzCor, correlation = TRUE)
#> [1] 0.9904503


#Creating repeatability vector for a list of matrices
mat.list <- RandomMatrix(5, 3, 1, 10)
sapply(mat.list, MonteCarloRep, 30, KrzCor, correlation = TRUE)
#> [1] 0.9838391 0.9919708 0.9337460
# }

if (FALSE) { # \dontrun{
#Multiple threads can be used with some foreach backend library, like doMC or doParallel
library(doParallel)
registerDoParallel(cores = 2)
MonteCarloRep(cov.matrix, 30, RandomSkewers, iterations = 100, parallel = TRUE)
} # }
```
