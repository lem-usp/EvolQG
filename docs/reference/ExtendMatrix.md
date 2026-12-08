# Control Inverse matrix noise with Extension

Calculates the extended covariance matrix estimation as described in
Marroig et al. 2012

## Usage

``` r
ExtendMatrix(cov.matrix, var.cut.off = 1e-04, ret.dim = NULL)
```

## Arguments

- cov.matrix:

  Covariance matrix. A posterior sample of matrices is an error (see
  Details).

- var.cut.off:

  Cut off for second derivative variance. Ignored if ret.dim is passed.

- ret.dim:

  Number of retained eigenvalues

## Value

Extended covariance matrix and second derivative variance: a list with
`ExtMat`, `var.grad` and `eVals`.

## Details

The extension corrects the sampling noise in the small eigenvalues of a
matrix estimated from a sample of individuals. A draw from a posterior
is not such an estimate. The prior already regularises its small
eigenvalues, and the variation between draws is the uncertainty that the
extension stands in for. A posterior sample (a traits x traits x draws
array as returned by
[`stanimal::fit_draws`](https://diogro.github.io/stanimal/reference/fit_draws.html),
or an `mcmc_sample`) is therefore an error. Use the draws as they are.

## Note

Covariance matrix being extended should be larger then 10x10. Matrices
with fewer than 7 traits are an error, because the gradient variance is
computed over windows of 5 eigenvalue gradients. If no gradient variance
falls below `var.cut.off` a warning is issued and the matrix is returned
unextended.

## References

Marroig, G., Melo, D. A. R., and Garcia, G. (2012). Modularity, noise,
and natural selection. Evolution; international journal of organic
evolution, 66(5), 1506-24. doi:10.1111/j.1558-5646.2011.01555.x

## Author

Diogo Melo

## Examples

``` r
cov.matrix = RandomMatrix(11, 1, 1, 100)
ext.matrix = ExtendMatrix(cov.matrix, var.cut.off = 1e-6)
#> Warning: no gradient variance below var.cut.off; no eigenvalues were extended
ext.matrix = ExtendMatrix(cov.matrix, ret.dim = 6)
```
