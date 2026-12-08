# PC Score Correlation Test

Given a set of covariance matrices and means for terminals, test the
hypothesis that observed divergence is larger/smaller than expected by
drift alone using the correlation on principal component scores.

## Usage

``` r
PCScoreCorrelation(
  means,
  cov.matrix,
  taxons = names(means),
  show.plots = FALSE
)
```

## Arguments

- means:

  list or array of species means being compared. array must have means
  in the rows.

- cov.matrix:

  ancestral covariance matrix for all populations. It can also be a
  posterior sample of the matrix, either a traits x traits x draws array
  (as in `stanimal::fit_draws(fit)$G`) or an `mcmc_sample`.

- taxons:

  names of taxons being compared. Must be in the same order of the
  means.

- show.plots:

  Logical. If TRUE, scatterplots of the scores of each pair of principal
  components of the ancestral matrix are also returned. Ignored (with a
  warning) for a posterior sample: no plots are made per draw.

## Value

list of results containing:

correlation matrix of principal component scores and p.values for each
correlation. Lower triangle of output are correlations, and upper
triangle are p.values.

if show.plots is TRUE, a list with the correlation matrix and a list of
scatterplots of all pairs of the first n-1 PC scores, where n is the
number of taxons.

For a posterior sample, the correlation and p-value matrices of all
draws, in the layout of the input: a (taxons - 1) x (taxons - 1) x draws
array for a traits x traits x draws array, and an `mcmc_sample` for an
`mcmc_sample`.

## Details

For a posterior sample the principal components of every draw are
computed separately and the means are projected on them. Principal
components have an arbitrary sign and their order can change between
draws, when eigenvalues are close. No attempt is made to align them
across draws, so a correlation of PC i is the correlation of the i-th
largest axis of that draw, whose sign can flip from draw to draw. The
p-values do not depend on the sign. Each p-value is the test of one
correlation within one draw. The p-values of the draws are not a
posterior probability. The posterior of the correlations is the quantity
to summarise.

## References

Marroig, G., and Cheverud, J. M. (2004). Did natural selection or
genetic drift produce the cranial diversification of neotropical
monkeys? The American Naturalist, 163(3), 417-428. doi:10.1086/381693

## Author

Ana Paula Assis, Diogo Melo

## Examples

``` r
#Input can be an array with means in each row or a list of mean vectors
means = array(rnorm(40*10), c(10, 40)) 
cov.matrix = RandomMatrix(40, 1, 1, 10)
taxons = LETTERS[1:10]
PCScoreCorrelation(means, cov.matrix, taxons)
#>             [,1]        [,2]         [,3]       [,4]        [,5]       [,6]
#>  [1,]  1.0000000  0.02926995  0.187360383  0.5048358  0.63867407 0.16109418
#>  [2,] -0.6836716  1.00000000  0.758929012  0.6969643  0.54206474 0.31498682
#>  [3,]  0.4541287 -0.11158282  1.000000000  0.1745054  0.82373660 0.03966361
#>  [4,] -0.2396579  0.14131925 -0.466125825  1.0000000  0.09914326 0.37600612
#>  [5,]  0.1700065 -0.21963359 -0.081109041 -0.5505106  1.00000000 0.93738625
#>  [6,]  0.4792163 -0.35441073  0.655402643 -0.3145806 -0.02864693 1.00000000
#>  [7,]  0.4868344 -0.47268729  0.004074846 -0.2040721  0.31091399 0.52047659
#>  [8,]  0.2283193  0.12178854  0.425958913  0.3627358 -0.54319664 0.02298733
#>  [9,]  0.2365533 -0.19252930  0.093889070 -0.1102503  0.18511099 0.12030189
#>              [,7]       [,8]      [,9]
#>  [1,]  0.15358402  0.5257833 0.5105362
#>  [2,]  0.16770301  0.7375041 0.5941093
#>  [3,]  0.99108642  0.2196689 0.7964186
#>  [4,]  0.57172322  0.3029358 0.7617376
#>  [5,]  0.38189605  0.1046535 0.6086621
#>  [6,]  0.12298646  0.9497418 0.7406153
#>  [7,]  1.00000000  0.9141127 0.3310100
#>  [8,] -0.03932352  1.0000000 0.1593320
#>  [9,] -0.34359563 -0.4809842 1.0000000


# a posterior sample of the matrix: one result per draw
cov.sample <- array(replicate(20, RandomMatrix(40, 1, 1, 10)), c(40, 40, 20))
dim(PCScoreCorrelation(means, cov.sample, taxons))
#> [1]  9  9 20

if (FALSE) { # \dontrun{
##Plots list can be displayed using plot_grid()
library(cowplot)
pc.score.output <- PCScoreCorrelation(means, cov.matrix, taxons, TRUE)
plot_grid(plotlist = pc.score.output$plots)
} # }
```
