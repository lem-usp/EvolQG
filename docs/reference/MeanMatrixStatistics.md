# Calculate mean values for various matrix statistics

Calculates: Mean Squared Correlation, ICV, Autonomy,
ConditionalEvolvability, Constraints, Evolvability, Flexibility,
Pc1Percent, Respondability.

## Usage

``` r
MeanMatrixStatistics(
  cov.matrix,
  iterations = 1000,
  full.results = FALSE,
  parallel = FALSE,
  beta.mat = NULL,
  include.R2 = FALSE,
  include.ICV = FALSE
)

Autonomy(cov.matrix, beta.mat = NULL, iterations = 1000)

ConditionalEvolvability(cov.matrix, beta.mat = NULL, iterations = 1000)

Constraints(cov.matrix, beta.mat = NULL, iterations = 1000)

Evolvability(cov.matrix, beta.mat = NULL, iterations = 1000)

Flexibility(cov.matrix, beta.mat = NULL, iterations = 1000)

Pc1Percent(cov.matrix)

Respondability(cov.matrix, beta.mat = NULL, iterations = 1000)
```

## Arguments

- cov.matrix:

  A covariance matrix, or a posterior sample of covariance matrices: a
  traits x traits x draws array (as returned by
  [`stanimal::fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.html))
  or an `mcmc_sample` (draws x traits x traits). See the section on
  posterior samples.

- iterations:

  Number of random vectors to be used in calculating the stochastic
  statistics when beta.mat is NULL.

- full.results:

  If TRUE, full distribution of statistics will be returned.

- parallel:

  if TRUE computations are done in parallel. Some foreach backend must
  be registered, like doParallel or doMC.

- beta.mat:

  Matrix of direction vectors used to calculate the stochastic
  statistics. If NULL, a random matrix of normalized vectors is
  generated.

- include.R2:

  Logical. If TRUE, include the legacy mean squared correlation metric
  in the returned output.

- include.ICV:

  Logical. If TRUE, include the legacy ICV metric in the returned
  output.

## Value

dist Full distribution of stochastic statistics, only if full.resuts ==
TRUE

mean Mean value for all statistics

## Details

Autonomy and ConditionalEvolvability need the inverse of the covariance
matrix. If the matrix is not positive definite (or is numerically
singular) a warning is issued and the nearest positive definite matrix
([`Matrix::nearPD`](https://rdrr.io/pkg/Matrix/man/nearPD.html)) is used
instead, so the results are approximate.

## Posterior samples

With a posterior sample every function is applied to each draw.

- `Pc1Percent` returns a numeric vector with one value per draw.

- `Autonomy`, `ConditionalEvolvability`, `Constraints`, `Evolvability`,
  `Flexibility` and `Respondability` return a draws x directions matrix.
  Row `i` is the vector the function returns for draw `i`, so the mean
  of a row is the mean statistic of that draw. This is the only
  deviation from the one-value-per-draw convention: the columns are
  directions instead of statistics.

- `MeanMatrixStatistics` returns a draws x statistics matrix whose
  columns are named as in the single matrix result.

The random directions are drawn once and shared by all draws (when
`beta.mat` is NULL, `iterations` directions are generated a single
time). Differences between draws then reflect the matrices and not the
directions, and the directions are not regenerated for each of thousands
of draws. Pass `beta.mat` to choose the directions yourself. If the
matrix of a draw is not positive definite, the nearest positive definite
matrix is used as for a single matrix, but a single warning reports in
how many draws that happened.

With `full.results = TRUE` the sample result of `MeanMatrixStatistics`
is a list with `mean` (the draws x statistics matrix), `dist` (a
directions x statistics x draws array of the six stochastic statistics,
with dimnames), `null.dist` (the sorted null distribution of the
isotropic statistic, which does not depend on the draw) and `beta.mat`
(the directions used). The critical value is printed once. With
`parallel = TRUE` the draws are distributed over the registered backend.

## References

Hansen, T. F., and Houle, D. (2008). Measuring and comparing
evolvability and constraint in multivariate characters. Journal of
evolutionary biology, 21(5), 1201-19.
doi:10.1111/j.1420-9101.2008.01573.x

## Author

Diogo Melo Guilherme Garcia

## Examples

``` r
cov.matrix <- cov(iris[,1:4])
MeanMatrixStatistics(cov.matrix)
#>              pc1.percent                  EigenSd           respondability 
#>                0.9246187                1.7829482                1.7530976 
#>             evolvability conditional.evolvability                 autonomy 
#>                1.0959525                0.1213853                0.1967744 
#>              flexibility              constraints 
#>                0.5302458                0.9582819 

# a posterior sample (traits x traits x draws), as from stanimal::fit_draws(fit)$G
G <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
MeanMatrixStatistics(G, iterations = 100)
#>      pc1.percent  EigenSd respondability evolvability conditional.evolvability
#> [1,]   0.6550008 3.654565       4.483814     3.283739                0.4000633
#> [2,]   0.6479333 2.890098       3.792595     2.850464                0.3304925
#> [3,]   0.5395202 2.249805       3.137293     2.566960                0.9929179
#> [4,]   0.7478034 3.632308       4.405125     3.308980                0.7787159
#> [5,]   0.6031142 3.110071       4.146948     3.248077                0.6702379
#>        autonomy flexibility constraints
#> [1,] 0.12210925   0.6672227   0.8075987
#> [2,] 0.09765344   0.6947660   0.8142116
#> [3,] 0.34726176   0.7545865   0.7068727
#> [4,] 0.24874933   0.6983577   0.8432386
#> [5,] 0.17974917   0.7091547   0.7202328
dim(Evolvability(G, iterations = 100)) # draws x directions
#> [1]   5 100
Pc1Percent(G)
#> [1] 0.6550008 0.6479333 0.5395202 0.7478034 0.6031142

if (FALSE) { # \dontrun{
#Multiple threads can be used with some foreach backend library, like doParallel
library(doParallel)
registerDoParallel(cores = 2)
MeanMatrixStatistics(cov.matrix, parallel = TRUE)
} # }
```
