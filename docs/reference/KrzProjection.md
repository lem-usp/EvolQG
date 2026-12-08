# Compare matrices via Modified Krzanowski Correlation

Calculates the modified Krzanowski correlation between matrices,
projecting the variance in each principal components of the first matrix
in to the ret.dim.2 components of the second matrix.

## Usage

``` r
KrzProjection(cov.x, cov.y, ...)

# Default S3 method
KrzProjection(
  cov.x,
  cov.y,
  ret.dim.1 = NULL,
  ret.dim.2 = NULL,
  parallel = FALSE,
  baseline = TRUE,
  ...
)

# S3 method for class 'list'
KrzProjection(
  cov.x,
  cov.y = NULL,
  ret.dim.1 = NULL,
  ret.dim.2 = NULL,
  parallel = FALSE,
  full.results = FALSE,
  ...
)
```

## Arguments

- cov.x:

  Single covariance matrix ou list of covariance matrices. If cov.x is a
  single matrix is supplied, it is compared to cov.y. If cov.x is a list
  of matrices is supplied and no cov.y is supplied, all matrices are
  compared between each other. If cov.x is a list of matrices and a
  single cov.y matrix is supplied, all matrices in list are compared to
  it.

- cov.y:

  First argument is compared to cov.y. If cov.x is a list, every element
  in cov.x is projected in cov.y. Either argument can be a posterior
  sample.

- ...:

  additional arguments passed to other methods

- ret.dim.1:

  number of retained dimensions for first matrix in comparison, default
  for nxn matrix is n/2-1 (rounded, and at least 1)

- ret.dim.2:

  number of retained dimensions for second matrix in comparison, default
  for nxn matrix is n/2-1 (rounded, and at least 1)

- parallel:

  if TRUE computations are done in parallel. Some foreach back-end must
  be registered, like doParallel or doMC.

- baseline:

  Only used when both arguments are posterior samples. If TRUE (the
  default) the same comparison is also done within each sample, every
  draw against another draw of its own sample, and the result is a
  [`posterior_comparison`](https://diogro.github.io/evolqg/reference/posterior_comparison.md)
  that holds this baseline. If FALSE a plain numeric vector is returned.

- full.results:

  if FALSE returns only total variance, if TRUE also per PC variance.
  Ignored for posterior samples, which always return both.

## Value

Ratio of projected variance to total variance, and ratio of projected
total in each PC.

Posterior samples (a traits x traits x draws array from
[`stanimal::fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.html),
or an `mcmc_sample`) are projected draw by draw. A sample and a sample
are paired draw by draw and need the same number of draws, a sample and
a single matrix reuse the matrix for every draw. The projection is not
symmetric, so `KrzProjection(sample, matrix)` projects each draw of the
sample onto the matrix and `KrzProjection(matrix, sample)` projects the
matrix onto each draw. The result is a list with `total.variation`, a
numeric vector with one value per draw, and `per.PC`, a draws x
`ret.dim.1` matrix with the projected variance of each PC of the first
argument (columns named by PC), so both stack. The eigen decomposition
of a single matrix is done once.

A plain list of samples (one per population, same number of draws) is
passed to the list method once per draw, and a list with one element per
draw is returned, each element being what the list method returns for
that draw (a single sample or matrix `cov.y` is reused or paired).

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

[`RandomSkewers`](https://diogro.github.io/evolqg/reference/RandomSkewers.md),[`MantelCor`](https://diogro.github.io/evolqg/reference/MantelCor.md)

## Author

Diogo Melo, Guilherme Garcia

## Examples

``` r
c1 <- RandomMatrix(10)
c2 <- RandomMatrix(10)
KrzProjection(c1, c2)
#> $total.variation
#> [1] 0.3698206
#> 
#> $per.PC
#>         1         2         3         4 
#> 0.3892589 0.2803374 0.6566693 0.2300985 
#> 

# \donttest{
m.list <- RandomMatrix(10, 3)
KrzProjection(m.list)
#>           1         2         3
#> 1 0.9321850 0.5102452 0.3469674
#> 2 0.4398092 0.9486600 0.4051198
#> 3 0.3460156 0.4596628 0.9305666
KrzProjection(m.list, full.results = TRUE)
#> $`1`
#> $`1`$`1`
#> $`1`$`1`$total.variation
#> [1] 0.932185
#> 
#> $`1`$`1`$per.PC
#> 1 2 3 4 
#> 1 1 1 1 
#> 
#> 
#> $`1`$`2`
#> $`1`$`2`$total.variation
#> [1] 0.4398092
#> 
#> $`1`$`2`$per.PC
#>         1         2         3         4 
#> 0.3298303 0.4239986 0.7326620 0.5485800 
#> 
#> 
#> $`1`$`3`
#> $`1`$`3`$total.variation
#> [1] 0.3460156
#> 
#> $`1`$`3`$per.PC
#>         1         2         3         4 
#> 0.2844470 0.5450960 0.4831534 0.3296329 
#> 
#> 
#> 
#> $`2`
#> $`2`$`1`
#> $`2`$`1`$total.variation
#> [1] 0.5102452
#> 
#> $`2`$`1`$per.PC
#>         1         2         3         4 
#> 0.7889249 0.3611266 0.2043097 0.6807098 
#> 
#> 
#> $`2`$`2`
#> $`2`$`2`$total.variation
#> [1] 0.94866
#> 
#> $`2`$`2`$per.PC
#> 1 2 3 4 
#> 1 1 1 1 
#> 
#> 
#> $`2`$`3`
#> $`2`$`3`$total.variation
#> [1] 0.4596628
#> 
#> $`2`$`3`$per.PC
#>         1         2         3         4 
#> 0.5826375 0.3431333 0.5741666 0.1493298 
#> 
#> 
#> 
#> $`3`
#> $`3`$`1`
#> $`3`$`1`$total.variation
#> [1] 0.3469674
#> 
#> $`3`$`1`$per.PC
#>         1         2         3         4 
#> 0.3312576 0.2905491 0.5050697 0.5154529 
#> 
#> 
#> $`3`$`2`
#> $`3`$`2`$total.variation
#> [1] 0.4051198
#> 
#> $`3`$`2`$per.PC
#>         1         2         3         4 
#> 0.4326242 0.6259145 0.1883378 0.4023907 
#> 
#> 
#> $`3`$`3`
#> $`3`$`3`$total.variation
#> [1] 0.9305666
#> 
#> $`3`$`3`$per.PC
#> 1 2 3 4 
#> 1 1 1 1 
#> 
#> 
#> 
KrzProjection(m.list, ret.dim.1 = 5, ret.dim.2 = 4)
#>           1         2         3
#> 1 0.9321850 0.5206935 0.3576124
#> 2 0.4484799 0.9486600 0.4258212
#> 3 0.3611731 0.4733334 0.9305666
KrzProjection(m.list, ret.dim.1 = 4, ret.dim.2 = 5)
#>           1         2         3
#> 1 0.9321850 0.5925196 0.4125071
#> 2 0.4946413 0.9486600 0.4857573
#> 3 0.3857961 0.5938366 0.9305666

KrzProjection(m.list, c1)
#>          V1
#> 1 0.2658805
#> 2 0.4251219
#> 3 0.3028215
KrzProjection(m.list, c1, full.results = TRUE)
#> [[1]]
#> [[1]]$total.variation
#> [1] 0.2658805
#> 
#> [[1]]$per.PC
#>         1         2         3         4 
#> 0.3799519 0.2521780 0.1192141 0.2867285 
#> 
#> 
#> [[2]]
#> [[2]]$total.variation
#> [1] 0.4251219
#> 
#> [[2]]$per.PC
#>         1         2         3         4 
#> 0.6367275 0.4559615 0.1426776 0.2830890 
#> 
#> 
#> [[3]]
#> [[3]]$total.variation
#> [1] 0.3028215
#> 
#> [[3]]$per.PC
#>         1         2         3         4 
#> 0.2122396 0.4340785 0.3058904 0.8014412 
#> 
#> 

# posterior samples: traits x traits x draws arrays, as from stanimal::fit_draws(fit)$G
sims <- array(replicate(20, RandomMatrix(6, 1, 1, 5)), c(6, 6, 20))
sims2 <- array(replicate(20, RandomMatrix(6, 1, 1, 5)), c(6, 6, 20))
proj <- KrzProjection(sims, sims2)
head(proj$total.variation)
#> [1] 0.18261641 0.13583004 0.08949463 0.48625875 0.31820405 0.36839970
dim(proj$per.PC)
#> [1] 20  2
KrzProjection(sims, RandomMatrix(6))$total.variation
#>  [1] 0.16031804 0.55934097 0.70103652 0.40063968 0.32190211 0.07330233
#>  [7] 0.13739014 0.31598720 0.73717783 0.15391710 0.03755783 0.31515428
#> [13] 0.15139217 0.05871528 0.63342227 0.37212334 0.24231194 0.37685432
#> [19] 0.06691321 0.19626119
# }
if (FALSE) { # \dontrun{
#Multiple threads can be used with some foreach backend library, like doParallel or doMC
library(doParallel)
registerDoParallel(cores = 2)
KrzProjection(m.list, parallel = TRUE)
} # }
```
