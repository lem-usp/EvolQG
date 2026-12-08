# Matrix Compare

Compare two matrices using all available methods. Currently
RandomSkewers, MantelCor, KrzCor and PCASimilarity

## Usage

``` r
MatrixCompare(cov.x, cov.y, id = ".id", baseline = TRUE)
```

## Arguments

- cov.x:

  covariance or correlation matrix, or a posterior sample of them (a
  traits x traits x draws array as returned by
  [`stanimal::fit_draws`](https://diogro.github.io/stanimal/reference/fit_draws.html),
  or an `mcmc_sample`)

- cov.y:

  covariance or correlation matrix, or a posterior sample. Two samples
  are paired draw by draw and need the same number of draws. A single
  matrix is compared with every draw of a sample.

- id:

  name of the comparison column

- baseline:

  Only used when both arguments are posterior samples. If TRUE (the
  default) the same correlations are also computed within each sample,
  every draw against another draw of its own sample, and returned in the
  columns `within.x` and `within.y`.

## Value

data.frame of comparisons. For a sample, one data.frame with one row per
draw and method: a column `draw` (1, 2, ...), the column `correlation`,
for two samples the baseline columns `within.x` and `within.y`, and the
method column named `id`.

## Details

For a posterior sample only the four correlations are returned. The
probabilities of the single matrix result come from a permutation test
(Mantel) and from a null distribution of random vectors (random
skewers). They test one pair of matrices and are not posterior
quantities, so they are not computed for each draw. The Mantel row is
the matrix correlation
([`MatrixCor`](https://diogro.github.io/evolqg/reference/MantelCor.md))
of the correlation matrices. The random skewers of all draws use the
same 10000 random vectors, drawn once per call, so differences between
draws reflect the matrices and not the vectors.

The similarity between two posterior draws is lower than the similarity
between the matrices they estimate. The columns `within.x` and
`within.y` give the values expected when the two matrices are the same,
see
[`posterior_comparison`](https://diogro.github.io/evolqg/reference/posterior_comparison.md).

## Examples

``` r

cov.x = RandomMatrix(10, 1, 1, 10)
cov.y = RandomMatrix(10, 1, 10, 20)
MatrixCompare(cov.x, cov.y)
#>        correlation probability    .id
#> RS      0.34160147   0.1501000     RS
#> Mantel -0.01584136   0.4865135 Mantel
#> Krz     0.39374741          NA    Krz
#> PCA     0.32721533          NA    PCA

# posterior samples (traits x traits x draws)
x <- array(replicate(3, RandomMatrix(5, 1, 1, 5)), c(5, 5, 3))
y <- array(replicate(3, RandomMatrix(5, 1, 1, 5)), c(5, 5, 3))
MatrixCompare(x, y)
#>    draw correlation    within.x    within.y    .id
#> 1     1  0.42034402  0.43592383  0.37211881     RS
#> 2     1 -0.20651679 -0.06213890 -0.62820103 Mantel
#> 3     1  0.08723921  0.18667565  0.10956364    Krz
#> 4     1  0.32002964  0.32095173  0.25827132    PCA
#> 5     2  0.62476105  0.66144889  0.48551253     RS
#> 6     2  0.75756051 -0.04431291  0.05339746 Mantel
#> 7     2  0.45258802  0.68487425  0.32071561    Krz
#> 8     2  0.58433220  0.62035497  0.42566140    PCA
#> 9     3  0.31064899  0.60928440  0.42046631     RS
#> 10    3 -0.31951808  0.53818288  0.18841876 Mantel
#> 11    3  0.13828987  0.35242680  0.27162702    Krz
#> 12    3  0.27235914  0.69396457  0.36795762    PCA
```
