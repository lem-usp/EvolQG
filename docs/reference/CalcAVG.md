# Calculates mean correlations within- and between-modules

Uses a binary correlation matrix as a mask to calculate average within-
and between-module correlations. Also calculates the ratio between them
and the Modularity Hypothesis Index.

## Usage

``` r
CalcAVG(cor.hypothesis, cor.matrix, MHI = TRUE, landmark.dim = NULL)
```

## Arguments

- cor.hypothesis:

  Hypothetical correlation matrix, with 1s within-modules and 0s between
  modules

- cor.matrix:

  Observed empirical correlation matrix, or a posterior sample of
  correlation matrices: a traits x traits x draws array such as
  `stanimal::fit_draws(fit)$corrG`, or an `mcmc_sample`. The hypothesis
  is always a single matrix and is used for every draw.

- MHI:

  Indicates if Modularity Hypothesis Index should be calculated instead
  of AVG Ratio.

- landmark.dim:

  Used if within-landmark correlations are to be excluded in geometric
  morphometric data. Either 2 for 2d data or 3 for 3d data. Default is
  NULL for non geometric morphomotric data.

## Value

a named vector with the mean correlations and derived statistics. For a
posterior sample, a draws x statistics matrix with the same column
names, one row per draw.

## Details

The Modularity Hypothesis Index (MHI) is defined here as `(AVG+ - AVG-)`
divided by the standard deviation of the eigenvalues of `cor.matrix`
(`CalcEigenVar(cor.matrix, sd = TRUE, rel = FALSE)`), that is, the
difference between within- and between-module correlations scaled by the
overall integration of the matrix. With `MHI = FALSE` the AVG Ratio
`AVG+ / AVG-` is returned instead. A covariance matrix is not converted,
here or in a sample: the means are taken over the entries as given.

## Examples

``` r
# Module vectors
modules = matrix(c(rep(c(1, 0, 0), each = 5),
                   rep(c(0, 1, 0), each = 5),
                   rep(c(0, 0, 1), each = 5)), 15)

# Binary modular matrix
cor.hypot = CreateHypotMatrix(modules)[[4]]

# Modular correlation matrix
hypot.mask = matrix(as.logical(cor.hypot), 15, 15)
mod.cor = matrix(NA, 15, 15)
mod.cor[ hypot.mask] = runif(length(mod.cor[ hypot.mask]), 0.8, 0.9) # within-modules
mod.cor[!hypot.mask] = runif(length(mod.cor[!hypot.mask]), 0.3, 0.4) # between-modules
diag(mod.cor) = 1
mod.cor = (mod.cor + t(mod.cor))/2 # correlation matrices should be symmetric

CalcAVG(cor.hypot, mod.cor)
#>      AVG+      AVG-       MHI 
#> 0.8456869 0.3475664 0.2467949 
CalcAVG(cor.hypot, mod.cor, MHI = TRUE)
#>      AVG+      AVG-       MHI 
#> 0.8456869 0.3475664 0.2467949 

# A posterior sample (traits x traits x draws): one row per draw
sample.cor <- array(replicate(5, mod.cor), c(15, 15, 5))
CalcAVG(cor.hypot, sample.cor)
#>           AVG+      AVG-       MHI
#> [1,] 0.8456869 0.3475664 0.2467949
#> [2,] 0.8456869 0.3475664 0.2467949
#> [3,] 0.8456869 0.3475664 0.2467949
#> [4,] 0.8456869 0.3475664 0.2467949
#> [5,] 0.8456869 0.3475664 0.2467949
```
