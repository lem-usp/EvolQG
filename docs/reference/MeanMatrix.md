# Mean Covariance Matrix

Estimate geometric mean for a set of covariance matrices

## Usage

``` r
MeanMatrix(matrix.array, tol = 1e-10)
```

## Arguments

- matrix.array:

  k x k x m array of covariance matrices, with k traits and m matrices.
  A posterior sample from
  [`stanimal::fit_draws`](https://diogro.github.io/stanimal/reference/fit_draws.html)
  has this layout, so its draws are averaged directly. An `mcmc_sample`
  (draws x traits x traits) is also accepted.

- tol:

  relative tolerance for the stopping rule: iteration stops when the
  spectral norm of the mean of the log-mapped matrices (the Riemannian
  gradient) falls below `tol` times the Frobenius norm of the current
  mean

## Value

geometric mean covariance matrix (a single k x k matrix, also for a
posterior sample)

## Details

The mean is the Karcher (geometric, Riemannian) mean, computed by the
Richardson-like iteration of Bini and Iannazzo (2013). For two matrices
it is the exact geometric mean \\A^{1/2}(A^{-1/2} B A^{-1/2})^{1/2}
A^{1/2}\\. A single matrix is returned as is.

## References

Bini, D. A., Iannazzo, B. 2013. Computing the Karcher Mean of Symmetric
Positive Definite Matrices. Linear Algebra and Its Applications, 16th
ILAS Conference Proceedings, Pisa 2010, 438 (4): 1700-1710.
doi:10.1016/j.laa.2011.08.052.

## See also

[`EigenTensorDecomposition`](https://diogro.github.io/evolqg/reference/EigenTensorDecomposition.md),
[`RiemannDist`](https://diogro.github.io/evolqg/reference/RiemannDist.md)

## Author

Guilherme Garcia, Diogo Melo

## Examples

``` r
matrices <- simplify2array(RandomMatrix(5, 10, 1, 3))
MeanMatrix(matrices)
#>            [,1]        [,2]        [,3]        [,4]        [,5]
#> [1,]  0.6353439  0.22856979 -0.06622420 -0.12157917  0.10907325
#> [2,]  0.2285698  0.69088077 -0.29610163 -0.05296099 -0.06964155
#> [3,] -0.0662242 -0.29610163  0.92955841 -0.08466430  0.06682764
#> [4,] -0.1215792 -0.05296099 -0.08466430  0.40048243 -0.06566784
#> [5,]  0.1090732 -0.06964155  0.06682764 -0.06566784  0.43186481

# an mcmc_sample (draws first) gives the same mean
MeanMatrix(structure(aperm(matrices, c(3, 1, 2)), class = "mcmc_sample"))
#>            [,1]        [,2]        [,3]        [,4]        [,5]
#> [1,]  0.6353439  0.22856979 -0.06622420 -0.12157917  0.10907325
#> [2,]  0.2285698  0.69088077 -0.29610163 -0.05296099 -0.06964155
#> [3,] -0.0662242 -0.29610163  0.92955841 -0.08466430  0.06682764
#> [4,] -0.1215792 -0.05296099 -0.08466430  0.40048243 -0.06566784
#> [5,]  0.1090732 -0.06964155  0.06682764 -0.06566784  0.43186481
```
