# Non-Parametric population samples and statistic comparison

Random populations are generated via ressampling using the suplied
population. A statistic is calculated on the random population and
compared to the statistic calculated on the original population.

## Usage

``` r
BootstrapStat(
  ind.data,
  iterations,
  ComparisonFunc,
  StatFunc,
  sample.size = dim(ind.data)[1],
  parallel = FALSE
)
```

## Arguments

- ind.data:

  Matrix of residuals or indiviual measurments

- iterations:

  Number of resamples to take

- ComparisonFunc:

  comparison function

- StatFunc:

  Function for calculating the statistic

- sample.size:

  Size of ressamples, default is the same size as ind.data

- parallel:

  if TRUE computations are done in parallel. Some foreach backend must
  be registered, like doParallel or doMC.

## Value

a data frame with one row per resample: a factor column `X1` with the
resample number and the comparison values.

## Details

The row indices of all resamples are drawn in the main process, in the
same order whether or not `parallel = TRUE`; only the statistics are
computed in parallel. If `ind.data` is a data frame and `StatFunc` is
`cov` or `cor` it is converted to a matrix once; with any other
`StatFunc` the resamples are data frames. Resamples whose comparison
fails or is NA are redrawn up to 100 times, then an error is raised.

## See also

[`BootstrapRep`](https://diogro.github.io/evolqg/reference/BootstrapRep.md),
[`AlphaRep`](https://diogro.github.io/evolqg/reference/AlphaRep.md)

## Author

Diogo Melo, Guilherme Garcia

## Examples

``` r
cov.matrix <- RandomMatrix(5, 1, 1, 10)

BootstrapStat(iris[,1:4], iterations = 50,
               ComparisonFunc = function(x, y) PCAsimilarity(x, y)[1],
               StatFunc = cov)
#>    X1 PCAsimilarity
#> 1   1     0.9999392
#> 2   2     0.9998217
#> 3   3     0.9999202
#> 4   4     0.9993086
#> 5   5     0.9999304
#> 6   6     0.9987264
#> 7   7     0.9986408
#> 8   8     0.9986327
#> 9   9     0.9993972
#> 10 10     0.9996619
#> 11 11     0.9989196
#> 12 12     0.9991940
#> 13 13     0.9997199
#> 14 14     0.9996504
#> 15 15     0.9997961
#> 16 16     0.9993543
#> 17 17     0.9991543
#> 18 18     0.9999727
#> 19 19     0.9991859
#> 20 20     0.9997303
#> 21 21     0.9999290
#> 22 22     0.9993625
#> 23 23     0.9988990
#> 24 24     0.9990887
#> 25 25     0.9995835
#> 26 26     0.9992909
#> 27 27     0.9999075
#> 28 28     0.9996295
#> 29 29     0.9997863
#> 30 30     0.9985910
#> 31 31     0.9959715
#> 32 32     0.9993104
#> 33 33     0.9997798
#> 34 34     0.9998875
#> 35 35     0.9998671
#> 36 36     0.9991475
#> 37 37     0.9997616
#> 38 38     0.9996506
#> 39 39     0.9996251
#> 40 40     0.9993286
#> 41 41     0.9997979
#> 42 42     0.9999055
#> 43 43     0.9991758
#> 44 44     0.9999009
#> 45 45     0.9991170
#> 46 46     0.9997856
#> 47 47     0.9998834
#> 48 48     0.9998214
#> 49 49     0.9985592
#> 50 50     0.9988554

#Calculating R2 confidence intervals
r2.dist <- BootstrapR2(iris[,1:4], 30)
quantile(r2.dist)
#>        0%       25%       50%       75%      100% 
#> 0.4019172 0.4244739 0.4477251 0.4652344 0.4801054 

#Multiple threads can be used with some foreach backend library, like doMC or doParallel
#library(doParallel)
##Windows:
#cl <- makeCluster(2)
#registerDoParallel(cl)
##Mac and Linux:
#registerDoParallel(cores = 2)
#BootstrapStat(iris[,1:4], iterations = 100,
#               ComparisonFunc = function(x, y) KrzCor(x, y)[1],
#               StatFunc = cov,
#               parallel = TRUE)
```
