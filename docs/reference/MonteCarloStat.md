# Parametric population samples with covariance or correlation matrices

Using a multivariate normal model, random populations are generated
using the supplied covariance matrix. A statistic is calculated on the
random population and compared to the statistic calculated on the
original matrix.

## Usage

``` r
MonteCarloStat(
  cov.matrix,
  sample.size,
  iterations,
  ComparisonFunc,
  StatFunc,
  parallel = FALSE
)
```

## Arguments

- cov.matrix:

  Covariance matrix.

- sample.size:

  Size of the random populations

- iterations:

  Number of random populations

- ComparisonFunc:

  Comparison functions for the calculated statistic

- StatFunc:

  Function for calculating the statistic

- parallel:

  if TRUE computations are done in parallel. Some foreach back-end must
  be registered, like doParallel or doMC.

## Value

a data frame with one row per random population: a factor column `X1`
with the population number and the comparison values (named as the
result of `ComparisonFunc`, or V1, V2, ...).

## Details

Since this function uses multivariate normal model to generate
populations, only covariance matrices should be used.

The random populations are simulated in the main process, in the same
order whether or not `parallel = TRUE`; only the statistics are computed
in parallel. Populations whose comparison fails or is NA are redrawn up
to 100 times, then an error is raised; a single warning reports that
redraws happened.

## See also

[`BootstrapRep`](https://diogro.github.io/evolqg/reference/BootstrapRep.md),
[`AlphaRep`](https://diogro.github.io/evolqg/reference/AlphaRep.md)

## Author

Diogo Melo, Guilherme Garcia

## Examples

``` r
cov.matrix <- RandomMatrix(5, 1, 1, 10)

MonteCarloStat(cov.matrix, sample.size = 30, iterations = 50,
               ComparisonFunc = function(x, y) PCAsimilarity(x, y)[1],
               StatFunc = cov)
#>    X1 PCAsimilarity
#> 1   1     0.9942244
#> 2   2     0.9786636
#> 3   3     0.9878366
#> 4   4     0.9698681
#> 5   5     0.9727163
#> 6   6     0.9308069
#> 7   7     0.9835278
#> 8   8     0.9708540
#> 9   9     0.9925785
#> 10 10     0.9795693
#> 11 11     0.9768897
#> 12 12     0.9605081
#> 13 13     0.9741003
#> 14 14     0.9637418
#> 15 15     0.9800528
#> 16 16     0.9482365
#> 17 17     0.9768974
#> 18 18     0.9599818
#> 19 19     0.9625554
#> 20 20     0.9876139
#> 21 21     0.9726080
#> 22 22     0.9623987
#> 23 23     0.9841607
#> 24 24     0.9474596
#> 25 25     0.9597566
#> 26 26     0.9363945
#> 27 27     0.9915554
#> 28 28     0.9845011
#> 29 29     0.9699687
#> 30 30     0.9747707
#> 31 31     0.9760106
#> 32 32     0.9890382
#> 33 33     0.9512340
#> 34 34     0.9492459
#> 35 35     0.9793168
#> 36 36     0.9400022
#> 37 37     0.9975380
#> 38 38     0.9882348
#> 39 39     0.9757100
#> 40 40     0.9946054
#> 41 41     0.9903549
#> 42 42     0.9670227
#> 43 43     0.9826707
#> 44 44     0.9471461
#> 45 45     0.9589640
#> 46 46     0.9881351
#> 47 47     0.9926238
#> 48 48     0.9931690
#> 49 49     0.8981557
#> 50 50     0.9624202

#Calculating R2 confidence intervals
r2.dist <- MonteCarloR2(RandomMatrix(10, 1, 1, 10), 30)
quantile(r2.dist)
#>        0%       25%       50%       75%      100% 
#> 0.2148675 0.2781831 0.2940480 0.3111937 0.4053867 

if (FALSE) { # \dontrun{
#Multiple threads can be used with some foreach backend library, like doParallel
library(doParallel)
registerDoParallel(cores = 2)
MonteCarloStat(cov.matrix, sample.size = 30, iterations = 100,
               ComparisonFunc = function(x, y) KrzCor(x, y)[1],
               StatFunc = cov,
               parallel = TRUE)
} # }
```
