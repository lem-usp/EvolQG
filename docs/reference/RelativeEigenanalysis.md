# Relative Eigenanalysis

Computes relative eigenvalues and eigenvectors between a pair of
covariance matrices.

## Usage

``` r
RelativeEigenanalysis(cov.x, cov.y, symmetric = FALSE)
```

## Arguments

- cov.x:

  covariance matrix, or a posterior sample of covariance matrices (a
  traits x traits x draws array as returned by
  [`stanimal::fit_draws`](https://diogro.github.io/stanimal/reference/fit_draws.html),
  or an `mcmc_sample`)

- cov.y:

  covariance matrix, or a posterior sample. Two samples are paired draw
  by draw and need the same number of draws. A single matrix is used
  with every draw of a sample.

- symmetric:

  Logical. If TRUE, computes symmetric eigenanalysis.

## Value

an object of class `eigen` (a list with `values` and `vectors`). The
values are always real, and ordered decreasingly. For a sample, a list
with `values`, a draws x traits matrix of relative eigenvalues (one row
per draw), and `vectors`, a sample of the eigenvector matrices
(eigenvectors in columns) in the layout and class of the sample argument
(of `cov.x` when both are samples). The class `eigen` is not kept.

## Details

With `symmetric = FALSE` the eigenvalues and eigenvectors of
`cov.x %*% solve(cov.y)` are returned; the eigenvectors are scaled to
unit length. The computation uses a Cholesky whitening of `cov.y` and
symmetric eigenanalysis, so the eigenvalues are real and numerically
stable, even for many traits (the direct eigenanalysis of the
non-symmetric product can return complex values). With
`symmetric = TRUE` the eigenanalysis is of
`cov.y^(-1/2) %*% cov.x %*% cov.y^(-1/2)`, with unit-length eigenvectors
in the whitened space. The sign of each eigenvector is arbitrary.

## References

Bookstein, F. L., and P. Mitteroecker, P. "Comparing Covariance Matrices
by Relative Eigenanalysis, with Applications to Organismal Biology."
Evolutionary Biology 41, no. 2 (June 1, 2014): 336-350.
doi:10.1007/s11692-013-9260-5.

## Author

Guilherme Garcia, Diogo Melo

## Examples

``` r
data(dentus)
dentus.vcv <- dlply(dentus, .(species), function(df) var(df[, -5]))

dentus.eigrel <- RelativeEigenanalysis(dentus.vcv [[1]], dentus.vcv[[5]])

# paired posterior samples (traits x traits x draws)
x <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
y <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
str(RelativeEigenanalysis(x, y))
#> List of 2
#>  $ values : num [1:5, 1:4] 44.4 26.6 232.6 19.3 501.9 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : NULL
#>   .. ..$ : NULL
#>  $ vectors: num [1:4, 1:4, 1:5] -0.0544 0.3325 -0.67 0.6616 0.5882 ...
#>   ..- attr(*, "dimnames")=List of 3
#>   .. ..$ : NULL
#>   .. ..$ : NULL
#>   .. ..$ : NULL
```
