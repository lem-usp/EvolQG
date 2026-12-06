# Test modularity hypothesis

Tests modularity hypothesis using cor.matrix matrix and trait groupings

## Usage

``` r
TestModularity(
  cor.matrix,
  modularity.hypot,
  permutations = NULL,
  MHI = FALSE,
  ...,
  landmark.dim = NULL,
  withinLandmark = FALSE
)
```

## Arguments

- cor.matrix:

  Correlation matrix, or a posterior sample of correlation matrices (a
  traits x traits x draws array such as
  `stanimal::fit_draws(fit)$corrG`, or an `mcmc_sample`). The hypotheses
  are the same for every draw.

- modularity.hypot:

  Matrix of hypothesis. Each line represents a trait and each column a
  module. if modularity.hypot\[i,j\] == 1, trait i is in module j.

- permutations:

  Number of permutations, to be passed to MantelModTest. The default,
  `NULL`, means 1000 for a single matrix and 0 for a posterior sample,
  where no `Probability` column is returned unless permutations are
  requested. See
  [`MantelModTest`](https://diogro.github.io/evolqg/reference/MantelModTest.md)
  for what the column means.

- MHI:

  Indicates if test should use Modularity Hypothesis Index instead of
  AVG Ratio

- ...:

  additional arguments passed to MantelModTest

- landmark.dim:

  Used if permutations should be performed maintaining landmark
  structure in geometric morphometric data. Either 2 for 2d data or 3
  for 3d data. Default is NULL for non geometric morphometric data.

- withinLandmark:

  Logical. If TRUE within-landmark correlations are used in the
  calculation of matrix correlation. Only used if landmark.dim is
  passed, default is FALSE.

## Value

Returns mantel correlation and associated probability for each
modularity hypothesis, along with AVG+, AVG-, AVG Ratio for each module.
A total hypothesis combining all hypothesis is also tested. For a
posterior sample the result is a long data frame, one row per draw and
hypothesis, with the columns `draw` (1 to the number of draws),
`hypothesis`, `rho`, (`Probability`, only if `permutations > 0`) and the
AVG statistics, ordered by draw and then by hypothesis. The long form
keeps the usual columns, has one row per posterior value so it
summarises with `aggregate`, `dplyr` or `ggplot2` directly, and is much
smaller than the alternatives to print. If `modularity.hypot` is a
single partition vector, the result is instead a draws x statistics
matrix, as for
[`MantelModTest`](https://diogro.github.io/evolqg/reference/MantelModTest.md).

## References

Porto, Arthur, Felipe B. Oliveira, Leila T. Shirai, Valderes Conto, and
Gabriel Marroig. 2009. "The Evolution of Modularity in the Mammalian
Skull I: Morphological Integration Patterns and Magnitudes."
Evolutionary Biology 36 (1): 118-35. doi:10.1007/s11692-008-9038-3.

## See also

[`MantelModTest`](https://diogro.github.io/evolqg/reference/MantelModTest.md)

## Author

Diogo Melo, Guilherme Garcia

## Examples

``` r
cor.matrix <- RandomMatrix(10)
rand.hypots <- matrix(sample(c(1, 0), 30, replace=TRUE), 10, 3)
mod.test <- TestModularity(cor.matrix, rand.hypots)

cov.matrix <- RandomMatrix(10, 1, 1, 10)
cov.mod.test <- TestModularity(cov.matrix, rand.hypots, MHI = TRUE)
nosize.cov.mod.test <- TestModularity(RemoveSize(cov.matrix), rand.hypots, MHI = TRUE)

# A posterior sample (traits x traits x draws): one row per draw and hypothesis
sample.cor <- array(replicate(5, RandomMatrix(10)), c(10, 10, 5))
TestModularity(sample.cor, rand.hypots)
#>    draw       hypothesis         rho         AVG+          AVG-   AVG Ratio
#> 1     1                1  0.21321666  0.318262208 -0.0932180727  -3.4141685
#> 2     1                2  0.11755100  0.078486474 -0.0879818275  -0.8920760
#> 3     1                3 -0.11144449 -0.421651319 -0.0576982070   7.3078756
#> 4     1 Full Integration  0.18453300  0.100405415 -0.1132693308  -0.8864307
#> 5     2                1  0.29281374  0.509581464 -0.0636370247  -8.0076255
#> 6     2                2 -0.17727274 -0.246121341  0.0085312154 -28.8495048
#> 7     2                3 -0.14048630 -0.480475268 -0.0150803494  31.8610168
#> 8     2 Full Integration -0.01907209 -0.042845892 -0.0204443349   2.0957342
#> 9     3                1 -0.18685856 -0.243757314  0.0749999359  -3.2501003
#> 10    3                2  0.07094987  0.130720626  0.0419077336   3.1192483
#> 11    3                3  0.04055638  0.168223069  0.0511477795   3.2889613
#> 12    3 Full Integration -0.03972236  0.022127488  0.0627842995   0.3524367
#> 13    4                1 -0.04277980 -0.090544005 -0.0125717193   7.2021975
#> 14    4                2 -0.09482957 -0.127689378 -0.0008591783 148.6180235
#> 15    4                3  0.03110208  0.076027354 -0.0199016268  -3.8201578
#> 16    4 Full Integration -0.09217882 -0.096174093  0.0046313345 -20.7659571
#> 17    5                1  0.07772886  0.125673119 -0.0375444956  -3.3473114
#> 18    5                2 -0.07361835 -0.124973893 -0.0115386179  10.8309240
#> 19    5                3  0.13560932  0.444502060 -0.0373716254 -11.8941056
#> 20    5 Full Integration  0.03452431  0.007167806 -0.0363293576  -0.1973006
```
