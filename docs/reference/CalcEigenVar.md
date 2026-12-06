# Integration measure based on eigenvalue dispersion

Calculates integration indexes based on eigenvalue dispersion of
covariance or correlation matrices.

## Usage

``` r
CalcEigenVar(
  matrix,
  sd = FALSE,
  rel = TRUE,
  sample = NULL,
  keep.positive = TRUE
)
```

## Arguments

- matrix:

  Covariance/correlation matrix, or a posterior sample of them: a traits
  x traits x draws array (as from
  [`stanimal::fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.html))
  or an `mcmc_sample`. A sample returns a numeric vector with one value
  per draw, computed with the same `sd`, `rel` and `keep.positive`. The
  sample size correction (`sample`) is an error for a posterior sample:
  it removes the eigenvalue variance expected from sampling error in a
  matrix estimated from data, and the draws of a posterior already carry
  that uncertainty.

- sd:

  Logical. Default is FALSE. If TRUE, estimates eigenvalue standard
  deviation. If FALSE, estimate the eigenvalue variance.

- rel:

  Logical. If TRUE, scales eigenvalue dispersion value by the
  theoretical maximum.

- sample:

  Default is NULL. If a integer is provided, function calculates the
  expected integration value for that particular sample size and returns
  value as a deviation from the expected.

- keep.positive:

  Logical. If TRUE, non-positive eigenvalues are removed from
  calculation. The matrix is then treated as having as many dimensions
  as it has positive eigenvalues (its rank): the number of eigenvalues,
  the mean, the theoretical maximum and the sample size correction are
  all computed with that number instead of the number of rows.

## Value

Integration index based on eigenvalue dispersion.

## Details

This function quantifies morphological integration as the dispersion of
eigenvalues in a matrix. It takes either a covariance or a correlation
matrix as input, and there is no need to discern between them.The output
will depend on the combination of parameters specified during input.

As default, the function calculates the relative eigenvalue variance of
the matrix, which expresses the eigenvalue variance as a ratio between
the actual variance and the theoretical maximum for a matrix of the same
size and same amount of variance (same trace), following Machado et al.
(2019). If sd=TRUE, the dispersion is measured with the standard
deviation of eigenvalues instead of the variance (Pavlicev, 2009). If
the sample size is provided, the function automatically calculates the
expected integration value for a matrix of the same size but with no
integration (e.g. a matrix with all eigenvalues equal). In that case,
the result is given as a deviation from the expected and is invariant to
sample size (Wagner, 1984).

If `sd = TRUE` and `sample` is given, the observed variance minus its
expected value can be negative (the matrix is less integrated than
expected by chance). The square root is then undefined and the function
returns `NA` with a warning.

## References

Machado, Fabio A., Alex Hubbe, Diogo Melo, Arthur Porto, and Gabriel
Marroig. 2019. "Measuring the magnitude of morphological integration:
The effect of differences in morphometric representations and the
inclusion of size." Evolution 33:402–411.

Pavlicev, Mihaela, James M. Cheverud, and Gunter P. Wagner. 2009.
"Measuring Morphological Integration Using Eigenvalue Variance."
Evolutionary Biology 36(1):157-170.

Wagner, Gunther P. 1984. "On the eigenvalue distribution of genetic and
phenotypic dispersion matrices: evidence for a nonrandom organization of
quantitative character variation." Journal of Mathematical Biology
21(1):77–95.

## See also

[`CalcR2`](https://diogro.github.io/evolqg/reference/CalcR2.md),
[`CalcICV`](https://diogro.github.io/evolqg/reference/CalcICV.md)

## Author

Fabio Andrade Machado

Diogo Melo

## Examples

``` r
cov.matrix <- RandomMatrix(10, 1, 1, 10)
# calculates the relative eigenvalue variance of a covariance matrix
CalcEigenVar(cov.matrix)
#> [1] 0.3625665

# calculates the relative eigenvalue variance of a correlation matrix
CalcEigenVar(cov2cor(cov.matrix))
#> [1] 0.3310597

# calculates the relative eigenvalue standard deviation of a covariance 
# matrix
CalcEigenVar(cov.matrix, sd=TRUE)
#> [1] 0.6021349

# calculates the absolute eigenvalue variance of a covariance matrix
CalcEigenVar(cov.matrix, rel=FALSE)
#> [1] 90.62271

# to evaluate the effect of sampling error on integration
x <- matrix(rnorm(10 * nrow(cov.matrix)), 10) %*% chol(cov.matrix)
sample_cov.matrix<-var(x)

# to contrast values of integration obtained from population covariance 
# matrix
CalcEigenVar(cov.matrix)
#> [1] 0.3625665
# with the sample integration
CalcEigenVar(sample_cov.matrix)
#> [1] 0.4685779
# and with the integration measured corrected for sampling error
CalcEigenVar(sample_cov.matrix,sample=10)
#> [1] 0.409531

# a posterior sample, one value per draw
G <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
CalcEigenVar(G)
#> [1] 0.2239576 0.2226287 0.6708097 0.3217619 0.2158500
```
