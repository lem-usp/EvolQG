# Distribution overlap distance

Calculates the overlap between two normal distributions, defined as the
probability that a draw from one distribution comes from the other

## Usage

``` r
OverlapDist(cov.x, cov.y, iterations = 10000, z = NULL, baseline = TRUE)
```

## Arguments

- cov.x:

  covariance or correlation matrix

- cov.y:

  covariance or correlation matrix

- iterations:

  number of drows

- z:

  optional iterations x traits matrix of standard normal draws used in
  place of fresh random draws. For posterior samples one such matrix is
  drawn once and shared by all draws, so that differences between draws
  come from the matrices and the computation is faster.

- baseline:

  Only used when both arguments are posterior samples. If TRUE (the
  default) the same comparison is also done within each sample, every
  draw against another draw of its own sample, and the result is a
  [`posterior_comparison`](https://diogro.github.io/evolqg/reference/posterior_comparison.md)
  that holds this baseline. If FALSE a plain numeric vector is returned.

## Value

Overlap distance between cov.x and cov.y. If either argument is a
posterior sample (a traits x traits x draws array or an `mcmc_sample`),
a numeric vector with one distance per draw, using the same random
vectors for every draw. Two samples are paired draw by draw.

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

Ovaskainen, O. (2008). A Bayesian framework for comparative quantitative
genetics. Proceedings of the Royal Society B, 669-678.
doi:10.1098/rspb.2007.0949
