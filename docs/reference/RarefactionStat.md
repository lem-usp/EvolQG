# Non-Parametric rarefacted population samples and statistic comparison

Calculates the repeatability of a statistic of the data, such as
correlation or covariance matrix, via resampling with varying sample
sizes, from 3 to the size of the original data.

## Usage

``` r
RarefactionStat(
  ind.data,
  StatFunc,
  ComparisonFunc,
  ...,
  num.reps = 10,
  replace = FALSE,
  parallel = FALSE
)
```

## Arguments

- ind.data:

  Matrix of residuals or indiviual measurments

- StatFunc:

  Function for calculating the statistic

- ComparisonFunc:

  comparison function

- ...:

  Aditional arguments passed to ComparisonFunc

- num.reps:

  number of populations sampled per sample size

- replace:

  If true, samples are taken with replacement

- parallel:

  if TRUE computations are done in parallel. Some foreach backend must
  be registered, like doParallel or doMC.

## Value

a list with one numeric vector (of length `num.reps`) for each sample
size, from 3 to the number of individuals, named by sample size. Each
value is the (first element of the) comparison between the statistic of
a sample and the statistic of the full data.

## Details

Samples of various sizes, by default without replacement (see
`replace`), are taken from the full population, a statistic calculated
and compared to the full population statistic.

A specialized ploting function displays the results in publication
quality.

Bootstraping may be misleading with very small sample sizes. Use with
caution.

All samples are drawn in the main process, in the same order whether or
not `parallel = TRUE`; only the statistics and comparisons are computed
in parallel. If `StatFunc` raises a warning for a sample, the sample is
redrawn, up to 100 times, and then kept with a single summary warning.
If `StatFunc` already warns on the full data, no samples are redrawn.
Data frames are converted to matrices once when `StatFunc` is `cov` or
`cor`.

## See also

[`BootstrapRep`](https://diogro.github.io/evolqg/reference/BootstrapRep.md)

## Author

Diogo Melo, Guilherme Garcia

## Examples

``` r
ind.data <- iris[1:50,1:4]

#Can be used to calculate any statistic via Rarefaction, not just comparisons
#Integration, for example:
results.R2 <- RarefactionStat(ind.data, cor, function(x, y) CalcEigenVar(y), num.reps = 5)

#Easy access
sapply(results.R2, mean)
#>         3         4         5         6         7         8         9        10 
#> 0.3517436 0.2341878 0.2861270 0.2843568 0.2776546 0.2057655 0.2519735 0.2274813 
#>        11        12        13        14        15        16        17        18 
#> 0.1789808 0.1740486 0.2363286 0.1955638 0.2114789 0.2378871 0.2016820 0.1886270 
#>        19        20        21        22        23        24        25        26 
#> 0.1629414 0.1716823 0.1780873 0.1811783 0.1620811 0.1539058 0.2078918 0.1583899 
#>        27        28        29        30        31        32        33        34 
#> 0.1620744 0.1372708 0.1344615 0.1779103 0.1837677 0.1717188 0.1578742 0.1499754 
#>        35        36        37        38        39        40        41        42 
#> 0.1508030 0.1621432 0.1555017 0.1546829 0.1486155 0.1457660 0.1495870 0.1506428 
#>        43        44        45        46        47        48        49        50 
#> 0.1522613 0.1540135 0.1428907 0.1488106 0.1486405 0.1532842 0.1526127 0.1493044 

if (FALSE) { # \dontrun{
#Multiple threads can be used with some foreach backend library, like doMC or doParallel
library(doParallel)
registerDoParallel(cores = 2)
results.R2 <- RarefactionStat(ind.data, cor, function(x, y) CalcEigenVar(y), parallel = TRUE)
} # }
```
