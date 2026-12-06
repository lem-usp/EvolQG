# Matrix Riemann distance

Return distance between two covariance matrices

## Usage

``` r
RiemannDist(cov.x, cov.y, baseline = TRUE)
```

## Arguments

- cov.x:

  covariance or correlation matrix

- cov.y:

  covariance or correlation matrix

- baseline:

  Only used when both arguments are posterior samples. If TRUE (the
  default) the same comparison is also done within each sample, every
  draw against another draw of its own sample, and the result is a
  [`posterior_comparison`](https://diogro.github.io/evolqg/reference/posterior_comparison.md)
  that holds this baseline. If FALSE a plain numeric vector is returned.

## Value

Riemann distance between cov.x and cov.y. If either argument is a
posterior sample (a traits x traits x draws array or an `mcmc_sample`),
a numeric vector with one distance per draw. Two samples are paired draw
by draw and need the same number of draws.

## Reading the posterior of a distance

Each draw of a posterior carries estimation error, so the distance
between two draws is larger than the distance between the matrices they
estimate. Two samples from the same posterior do not give 0. For two
samples the result therefore includes a baseline: the same comparison
within each sample, every draw against another draw of its own sample,
which shows the values expected when the two matrices are the same.
Printing the result shows the between-sample values, the two baselines
and their difference, see
[`posterior_comparison`](https://diogro.github.io/evolqg/reference/posterior_comparison.md).
A sample compared with a single matrix has no baseline.

## References

Mitteroecker, P., & Bookstein, F. (2009). The ontogenetic trajectory of
the phenotypic covariance matrix, with examples from craniofacial shape
in rats and humans. Evolution, 63(3), 727-737.
doi:10.1111/j.1558-5646.2008.00587.x

## Author

Edgar Zanella
