# Modularity and integration analysis tool

Combines and compares many modularity hypothesis to a covariance matrix.
Comparison values are adjusted to the number of zeros in the hypothesis
using a linear regression. Best hypothesis can be assessed using a
jack-knife procedure.

## Usage

``` r
MINT(
  c.matrix,
  modularity.hypot,
  significance = FALSE,
  sample.size = NULL,
  iterations = 1000
)

JackKnifeMINT(
  ind.data,
  modularity.hypot,
  n = 1000,
  leave.out = floor(dim(ind.data)[1]/10),
  ...,
  parallel = FALSE
)
```

## Arguments

- c.matrix:

  Correlation or covariance matrix, or a posterior sample of them (a
  traits x traits x draws array such as
  `stanimal::fit_draws(fit)$corrG`, or an `mcmc_sample`). See Details.

- modularity.hypot:

  Matrix of hypothesis. Each line represents a trait and each column a
  module. if modularity.hypot\[i,j\] == 1, trait i is in module j.

- significance:

  Logical. Indicates if goodness of fit test should be performed. If
  TRUE, the output has two extra columns, `sig` and `p.value`. See
  Details.

- sample.size:

  sample size in goodness of fit simulations via MonteCarlo

- iterations:

  number os goodness of fit simulations

- ind.data:

  Matrix of residuals or individual measurements

- n:

  number of jackknife samples

- leave.out:

  number of individuals to be left out of each jackknife, default is 10%

- ...:

  currently ignored

- parallel:

  if TRUE the jackknife samples are computed in parallel. Some foreach
  back-end must be registered, like doParallel.

## Value

Dataframe with ranked hypothesis, ordered by the corrected gamma value
Jackknife will return the best hypothesis for each sample. For a
posterior sample, a list with

- `gamma_rank`: long data frame with one row per draw and hypothesis
  combination (columns `draw`, `.id`, `.n`, `rank`, `corrected.gamma`,
  `raw.gamma`), ordered by draw and then by corrected gamma, so that
  `rank` is the rank within the draw.

- `corrected.gamma`, `raw.gamma`: draws x hypotheses matrices, the
  columns named by combination and in the order of `.n`.

- `best_per_draw`: the best combination in each draw.

- `best_summary`: one row per combination (`.id`, `.n`, `prob_best` the
  fraction of draws in which it is best, `mean_rank`,
  `mean_corrected.gamma`), ordered by `prob_best`.

- `Modularity_hypothesis`: the hypothesis matrix of the most frequently
  best combination (the identity, with a warning, if that is the null).

If there is a single hypothesis vector, a numeric vector with the gamma
of each draw.

## Details

When `significance = TRUE` two goodness of fit measures are returned for
each hypothesis, both based on Monte Carlo simulations of `iterations`
samples of size `sample.size` drawn from the hypothesised covariance
matrix:

- `sig`: the fraction of simulated gammas that are *below* the observed
  gamma. Values near 1 mean the observed matrix is farther from the
  hypothesis than most simulated ones, that is, a poor fit.

- `p.value`: (number of simulated gammas \>= observed gamma +
  1)/(`iterations` + 1). High values mean the data are consistent with
  the hypothesis, low values reject it. Simulated and observed matrices
  are both compared on the correlation scale.

If the best hypothesis is the null (no modules, identity matrix) a
warning is issued and `Modularity_hypothesis` is the identity matrix
(each trait in its own module). For a posterior sample, MINT is run on
every draw (the hypotheses are combined once) and the output is
organised so that the posterior of the ranking is easy to summarise, see
Value. `significance = TRUE` is an error for a sample: the goodness of
fit test simulates `sample.size` individuals from the hypothesised
matrix of each matrix, and `sample.size` has no meaning for a posterior
draw, which is not an estimate from a finite sample of individuals. The
corrected gamma regression is done separately in each draw. Covariance
matrices are not converted, as for a single matrix.

## Note

Hypothesis can be named as column names, and these will be used to make
labels in the output.

## References

Marquez, E.J. 2008. A statistical framework for testing modularity in
multidimensional data. Evolution 62:2688-2708.

Parsons, K.J., Marquez, E.J., Albertson, R.C. 2012. Constraint and
opportunity: the genetic basis and evolution of modularity in the
cichlid mandible. The American Naturalist 179:64-78.

http://www-personal.umich.edu/~emarquez/morph/doc/mint_man.pdf

## Examples

``` r
# Creating a modular matrix:
modules = matrix(c(rep(c(1, 0, 0), each = 5),
                 rep(c(0, 1, 0), each = 5),
                 rep(c(0, 0, 1), each = 5)), 15)
                 
cor.hypot = CreateHypotMatrix(modules)[[4]]
hypot.mask = matrix(as.logical(cor.hypot), 15, 15)
mod.cor = matrix(NA, 15, 15)
mod.cor[ hypot.mask] = runif(length(mod.cor[ hypot.mask]), 0.8, 0.9) # within-modules
mod.cor[!hypot.mask] = runif(length(mod.cor[!hypot.mask]), 0.1, 0.2) # between-modules
diag(mod.cor) = 1
mod.cor = (mod.cor + t(mod.cor))/2 # correlation matrices should be symmetric

# True hypothesis and a bunch of random ones.
hypothetical.modules = cbind(modules, matrix(sample(c(1, 0), 4*15, replace=TRUE), 15, 4))

# if hypothesis columns are not named they are assigned numbers
colnames(hypothetical.modules) <- letters[1:7]
 
MINT(mod.cor, hypothetical.modules)
#> $gamma_rank
#>          .id .n rank corrected.gamma  raw.gamma
#> 1      a_b_c 61    1   -0.4030173752  3.4772525
#> 2      b_c_d 45    2   -0.3047369908  9.5033247
#> 3    a_b_c_g 62    3   -0.2684223192  2.4843587
#> 4      b_c_f 39    4   -0.2138806988  2.2600153
#> 5        a_b 57    5   -0.1726431160 17.8204918
#> 6        a_c 53    6   -0.1723772589 17.8330146
#> 7    b_c_d_g 46    7   -0.1701419349  8.5104310
#> 8        b_c 37    8   -0.1602447639 18.4044976
#> 9    a_b_c_e 63    9   -0.1463115767  1.6017712
#> 10   b_c_f_g 40   10   -0.1316656782  1.5932831
#> 11   b_c_d_e 47   11   -0.1226478398  3.0655966
#> 12       c_f 15   12   -0.1201095198  8.0736883
#> 13     a_c_g 54   13   -0.1089181530 12.4418270
#> 14 a_b_c_e_g 64   14   -0.1073567581  1.3415961
#> 15     a_b_g 58   15   -0.1063086292 12.5647447
#> 16 b_c_d_e_g 48   16   -0.0836930212  2.8054215
#> 17     c_f_g 16   17   -0.0835388278  4.5585873
#> 18       b_d 33   18   -0.0743627317 23.8465641
#> 19       c_d 21   19   -0.0740968745 23.8590869
#> 20     a_b_e 59   20   -0.0570206816  7.2044071
#> 21     b_c_e 41   21   -0.0537323769  7.3592977
#> 22   b_c_e_f 43   22   -0.0476008414  1.0136838
#> 23     b_c_g 38   23   -0.0467824755 16.0669960
#> 24   b_c_e_g 42   24   -0.0359103258  5.7545147
#> 25     b_d_e 35   25   -0.0333569447  8.6682324
#> 26 b_c_e_f_g 44   26   -0.0287992900  0.8517609
#> 27   a_b_e_g 60   27   -0.0180658629  6.9442319
#> 28     c_d_g 22   28   -0.0106377686 18.4678993
#> 29     b_d_g 34   29   -0.0080282449 18.5908170
#> 30     c_e_f 19   30    0.0005260089  3.9789879
#> 31   b_d_e_g 36   31    0.0055978739  8.4080573
#> 32     a_c_e 55   32    0.0131925895 11.5592395
#> 33       b_f 27   33    0.0164935604 16.6032547
#> 34   c_e_f_g 20   34    0.0193275604  3.8170651
#> 35     b_f_g 28   35    0.0304480118 11.6736692
#> 36       b_e 29   36    0.0355585182 12.9619336
#> 37     c_d_e 23   37    0.0368563264 13.0230649
#> 38     b_e_f 31   38    0.0416900537  6.6163196
#> 39   a_c_e_g 56   39    0.0521474082 11.2990644
#> 40       a_g 50   40    0.0531955370 22.5222130
#> 41     b_e_g 30   41    0.0533805693 11.3571506
#> 42         a 49   42    0.0579970003 32.1762540
#> 43   b_e_f_g 32   43    0.0604916051  6.4543968
#> 44         b 25   44    0.0701294953 32.7477370
#> 45         c 13   45    0.0703953525 32.7602598
#> 46   c_d_e_g 24   46    0.0758111450 12.7628898
#> 47       f_g  4   47    0.0785748622 14.6389734
#> 48       e_f  7   48    0.0898169040  9.5816238
#> 49       a_e 51   49    0.1024834846 17.1618754
#> 50       c_e 17   50    0.1057717894 17.3167661
#> 51     e_f_g  8   51    0.1086184555  9.4197010
#> 52         f  3   52    0.1102647394 22.4169276
#> 53       c_g 14   53    0.1127216908 26.0244643
#> 54       b_g 26   54    0.1153312145 26.1473820
#> 55     c_e_g 18   55    0.1235938404 15.7119831
#> 56       d_e 11   56    0.1261472215 18.6257008
#> 57     a_e_g 52   57    0.1414383033 16.9017003
#> 58       d_g 10   58    0.1514759214 28.5482853
#> 59         d  9   59    0.1562773846 38.2023263
#> 60     d_e_g 12   60    0.1651020401 18.3655256
#> 61         e  5   61    0.1950626845 22.9194019
#> 62       e_g  6   62    0.2128847355 21.3146189
#> 63         g  2   63    0.2748353808 36.1048503
#> 64      null  1   64    0.3007696116 47.1034992
#> 
#> $Modularity_hypothesis
#>       a b c
#>  [1,] 1 0 0
#>  [2,] 1 0 0
#>  [3,] 1 0 0
#>  [4,] 1 0 0
#>  [5,] 1 0 0
#>  [6,] 0 1 0
#>  [7,] 0 1 0
#>  [8,] 0 1 0
#>  [9,] 0 1 0
#> [10,] 0 1 0
#> [11,] 0 0 1
#> [12,] 0 0 1
#> [13,] 0 0 1
#> [14,] 0 0 1
#> [15,] 0 0 1
#> 

# A posterior sample (traits x traits x draws) gives the posterior of the ranking
sample.cor <- array(replicate(5, mod.cor), c(15, 15, 5))
MINT(sample.cor, hypothetical.modules)$best_summary
#>          .id .n prob_best mean_rank mean_corrected.gamma
#> 1      a_b_c 61         1         1        -0.4030173752
#> 2      b_c_d 45         0         2        -0.3047369908
#> 3    a_b_c_g 62         0         3        -0.2684223192
#> 4      b_c_f 39         0         4        -0.2138806988
#> 5        a_b 57         0         5        -0.1726431160
#> 6        a_c 53         0         6        -0.1723772589
#> 7    b_c_d_g 46         0         7        -0.1701419349
#> 8        b_c 37         0         8        -0.1602447639
#> 9    a_b_c_e 63         0         9        -0.1463115767
#> 10   b_c_f_g 40         0        10        -0.1316656782
#> 11   b_c_d_e 47         0        11        -0.1226478398
#> 12       c_f 15         0        12        -0.1201095198
#> 13     a_c_g 54         0        13        -0.1089181530
#> 14 a_b_c_e_g 64         0        14        -0.1073567581
#> 15     a_b_g 58         0        15        -0.1063086292
#> 16 b_c_d_e_g 48         0        16        -0.0836930212
#> 17     c_f_g 16         0        17        -0.0835388278
#> 18       b_d 33         0        18        -0.0743627317
#> 19       c_d 21         0        19        -0.0740968745
#> 20     a_b_e 59         0        20        -0.0570206816
#> 21     b_c_e 41         0        21        -0.0537323769
#> 22   b_c_e_f 43         0        22        -0.0476008414
#> 23     b_c_g 38         0        23        -0.0467824755
#> 24   b_c_e_g 42         0        24        -0.0359103258
#> 25     b_d_e 35         0        25        -0.0333569447
#> 26 b_c_e_f_g 44         0        26        -0.0287992900
#> 27   a_b_e_g 60         0        27        -0.0180658629
#> 28     c_d_g 22         0        28        -0.0106377686
#> 29     b_d_g 34         0        29        -0.0080282449
#> 30     c_e_f 19         0        30         0.0005260089
#> 31   b_d_e_g 36         0        31         0.0055978739
#> 32     a_c_e 55         0        32         0.0131925895
#> 33       b_f 27         0        33         0.0164935604
#> 34   c_e_f_g 20         0        34         0.0193275604
#> 35     b_f_g 28         0        35         0.0304480118
#> 36       b_e 29         0        36         0.0355585182
#> 37     c_d_e 23         0        37         0.0368563264
#> 38     b_e_f 31         0        38         0.0416900537
#> 39   a_c_e_g 56         0        39         0.0521474082
#> 40       a_g 50         0        40         0.0531955370
#> 41     b_e_g 30         0        41         0.0533805693
#> 42         a 49         0        42         0.0579970003
#> 43   b_e_f_g 32         0        43         0.0604916051
#> 44         b 25         0        44         0.0701294953
#> 45         c 13         0        45         0.0703953525
#> 46   c_d_e_g 24         0        46         0.0758111450
#> 47       f_g  4         0        47         0.0785748622
#> 48       e_f  7         0        48         0.0898169040
#> 49       a_e 51         0        49         0.1024834846
#> 50       c_e 17         0        50         0.1057717894
#> 51     e_f_g  8         0        51         0.1086184555
#> 52         f  3         0        52         0.1102647394
#> 53       c_g 14         0        53         0.1127216908
#> 54       b_g 26         0        54         0.1153312145
#> 55     c_e_g 18         0        55         0.1235938404
#> 56       d_e 11         0        56         0.1261472215
#> 57     a_e_g 52         0        57         0.1414383033
#> 58       d_g 10         0        58         0.1514759214
#> 59         d  9         0        59         0.1562773846
#> 60     d_e_g 12         0        60         0.1651020401
#> 61         e  5         0        61         0.1950626845
#> 62       e_g  6         0        62         0.2128847355
#> 63         g  2         0        63         0.2748353808
#> 64      null  1         0        64         0.3007696116

random_var = runif(15, 1, 10)
mod.data = matrix(rnorm(100*15), 100) %*% chol(sqrt(outer(random_var, random_var)) * mod.cor)
out_jack = JackKnifeMINT(mod.data, hypothetical.modules, n = 20)

library(ggplot2)

ggplot(out_jack, aes(rank, corrected.gamma)) + geom_point() + 
       geom_errorbar(aes(ymin = lower.corrected, ymax = upper.corrected))
```
