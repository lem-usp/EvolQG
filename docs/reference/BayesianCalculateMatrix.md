# Calculate Covariance Matrix from a linear model fitted with lm() using different estimators

Calculates the residual covariance matrix of a multivariate linear model
with a regularized (shrinkage) Wishart prior, and, if requested, samples
from the resulting posterior distribution and their element-wise median.

## Usage

``` r
BayesianCalculateMatrix(linear.m, samples = NULL, ..., nu = NULL, S_0 = NULL)
```

## Arguments

- linear.m:

  Linear model adjusted for original data

- samples:

  number of samples to be generated from the posterior. See Details for
  the sample size needed

- ...:

  additional arguments, currently ignored

- nu:

  degrees of freedom in prior distribution, defaults to the number of
  traits (this can be a too strong prior)

- S_0:

  cross product matrix of the prior. Default is to use the observed
  variances and zero covariance

## Value

Estimated covariance matrices and posterior samples

## Details

Let \\S_x\\ be the cross product of the residuals of the model
(`crossprod(residuals)`), \\N\\ the residual degrees of freedom (as in
[`CalculateMatrix`](https://diogro.github.io/evolqg/reference/CalculateMatrix.md))
and p the number of traits. The prior on the covariance matrix is an
inverse Wishart with \\\nu\\ degrees of freedom (`nu`) and scale matrix
\\S_0\\ (`S_0`). By default \\\nu = p\\ and \\S_0\\ is a diagonal matrix
with the observed variances times \\\nu\\ on the diagonal and zero
covariances, so the prior pulls the covariances towards zero and keeps
the variances at their observed values. A large `nu` is a strong prior,
and with the default \\\nu = p\\ the prior carries as much weight as p
extra observations, which can be too strong for small samples.

- `MLE` is \\S_x / N\\, the residual cross product divided by the
  residual degrees of freedom. Despite the name this is not the maximum
  likelihood estimator (which would divide by the number of
  observations): it is the unbiased estimator, equal to
  [`CalculateMatrix`](https://diogro.github.io/evolqg/reference/CalculateMatrix.md).

- `MAP` is \\(S_0 + S_x) / (\nu + N)\\, the sample estimate shrunk
  towards the prior, a weighted average of the prior scale and the
  `MLE`. It is the estimate to use when the sample is small. Note that
  this is not the mode of the posterior distribution that is sampled
  below, which for k traits is \\(S_0 + S_x) / (\nu + N + k + 1)\\.

- `Ps` (only when `samples` is given) are `samples` draws from the
  posterior distribution, which is an inverse Wishart with \\\nu + N\\
  degrees of freedom and scale \\S_0 + S_x\\, returned as a samples x p
  x p array. The draws are independent and use the random number stream,
  so set a seed for reproducibility. They can be used to propagate the
  uncertainty of the matrix estimate to any downstream statistic (for
  example, one eigentensor decomposition per sample).

- `P` (only when `samples` is given) is the element-wise median of the
  posterior samples, a point estimate of the matrix.

Sampling from the posterior needs \\\nu + N \geq p\\ (an error
otherwise), and a non-singular \\S_0 + S_x\\. With the default prior
(\\\nu = p\\, diagonal \\S_0\\) the first holds always and the second
holds whenever every trait has some variance, so "large enough" only
matters for the quality of the estimates: with fewer observations than
traits \\S_x\\ is singular and the posterior is dominated by the prior.
With a custom, low-rank `S_0` or a small `nu`, a sample at least as
large as the number of traits is needed. `MAP` and `MLE` are always
computed.

For more detailed models, the stanimal package
(<https://github.com/diogro/stanimal>, not on CRAN; install with
`pak::pkg_install("diogro/stanimal/package")`, it needs CmdStan through
cmdstanr) has
[`stanimal::lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.html),
a fully Bayesian phenotypic covariance matrix after fixed effects,
fitted in Stan with an LKJ prior on the correlations (or a
factor-structured covariance), missing trait values allowed, and
posterior draws of P, corrP and the fixed effects. By contrast, the
posterior here is the conjugate inverse Wishart for the residual
covariance: quick, but with a less flexible prior. Use
[`stanimal::lm_phen_cov()`](https://diogro.github.io/stanimal/reference/lm_phen_cov.html)
when a full posterior, regularisation for many traits, or incomplete
data matter;
[`stanimal::lm_phen_cov_laplace()`](https://diogro.github.io/stanimal/reference/laplace.html)
is a fast Laplace approximation of the same model, and
[`stanimal::lmm_animal()`](https://diogro.github.io/stanimal/reference/lmm_animal.html)
estimates the additive genetic matrix G (and the residual E) from a
pedigree or genomic relationship matrix, for when G is the target.

## References

Murphy, K. P. (2012). Machine learning: a probabilistic perspective. MIT
press.

Schafer, J., e Strimmer, K. (2005). A shrinkage approach to large-scale
covariance matrix estimation and implications for functional genomics.
Statistical applications in genetics and molecular biology, 4(1).

## Author

Diogo Melo, Fabio Machado

## Examples

``` r
data(iris)
iris.lm = lm(as.matrix(iris[,1:4])~iris[,5])
matrices <- BayesianCalculateMatrix(iris.lm, nu = 0.1, samples = 100)
```
