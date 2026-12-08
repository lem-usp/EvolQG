# Test drift hypothesis

Given a set of covariance matrices and means for terminals, test the
hypothesis that observed divergence is larger/smaller than expected by
drift alone using a regression of the between-group variances on the
within-group eigenvalues.

## Usage

``` r
DriftTest(
  means,
  cov.matrix,
  show.plot = TRUE,
  sample.sizes = NULL,
  tol = NULL,
  plot = TRUE
)
```

## Arguments

- means:

  list or array of species means being compared. array must have means
  in the rows.

- cov.matrix:

  ancestral covariance matrix for all populations. It can also be a
  posterior sample of the matrix, either a traits x traits x draws array
  (as in `stanimal::fit_draws(fit)$G`) or an `mcmc_sample`. See Details.

- show.plot:

  Logical. If TRUE, plot of eigenvalues of ancestral matrix by between
  group variance is showed.

- sample.sizes:

  Optional vector with the number of individuals used to estimate each
  mean, in the same order as `means`. If supplied, the expected sampling
  variance of the means along each eigenvector (eigenvalue times the
  average of 1/sample.sizes) is subtracted from the between group
  variances before the regression. See Details.

- tol:

  Optional numeric. If supplied, axes whose ancestral matrix eigenvalue
  is below `tol` are dropped from the regression (their log values are
  set to NA). Eigenvalues close to zero have very large negative logs
  and become high-leverage points in the regression. Default is NULL, no
  axes are dropped.

- plot:

  Logical. If FALSE the ggplot is not built and the `plot` element of
  the result is NULL, which is much faster (building the plot takes most
  of the time of the function). Default is TRUE.

## Value

For a single matrix, a list of results containing:

regression: the linear regression between the log of the eigenvalues of
the ancestral matrix and the log of the between group variance
(projected on the eigenvectors of the ancestral matrix)

coefficient_CI_95: confidence intervals for the regression coefficients

log.between_group_variance: log of the between group variance (projected
on the ancestral matrix eigenvectors), corrected for sampling variance
if sample.sizes is supplied (NA for axes with non-positive corrected
variance)

log.W_eVals: log of the ancestral matrix eigenvalues

plot: plot of the regression using ggplot2

For a posterior sample, a list with: `coefficients`, a draws x 4 matrix
with columns `intercept`, `slope`, `slope_lower_95` and `slope_upper_95`
(the regression slope and its 95% confidence interval, one row per
draw); `drift_rejected`, a logical vector with one element per draw (the
5% test of a slope different from one); `results`, a list with the full
single-matrix result of every draw (with `plot = NULL`, and `NULL` for a
failed draw); and `n_failed`, the number of failed draws.

## Details

Non-positive eigenvalues of `cov.matrix` (matrices that are not positive
definite) have no logarithm; the corresponding axes are excluded from
the regression and a warning is issued. Use `tol` to also exclude
near-zero eigenvalues.

Means estimated from samples carry sampling variance proportional to the
within-group matrix (W/n), so when divergence among groups is small
relative to W/n the between group variances are dominated by sampling
error and the slope tends to one regardless of the process that produced
the divergence. If `sample.sizes` is supplied, this expected sampling
variance is subtracted. Axes whose corrected variance is not positive
(no detectable divergence beyond sampling error) are set to NA, excluded
from the regression, and reported with a warning. The corrected slope is
a less attenuated estimate of the scaling between divergence and
within-group variation, but it is also noisier, so the test based on it
is not more powerful than the uncorrected test; it is most useful for
estimating the slope and for checking whether divergence along each axis
exceeds sampling error. When sample.sizes is NULL (default) the results
are identical to previous versions.

For a posterior sample of `cov.matrix` one regression is done per draw,
against the same means. No plot is drawn or built for a sample
(`show.plot` and `plot` are ignored). Warnings raised in the draws
(dropped axes, non-positive eigenvalues) are collapsed into a single
warning that gives their number. A draw that fails (for example fewer
than 3 axes left after the correction for `sample.sizes`) gives `NA` for
that draw and does not stop the others; one warning says how many draws
failed. Only draws where the whole regression could be fitted are
tested, so the proportion of draws rejecting drift is
`mean(drift_rejected, na.rm = TRUE)`. That proportion is not a posterior
probability of selection: `drift_rejected` is the 5% test of the
regression within one draw, and the uncertainty in the means is not part
of the posterior. The posterior of the slope, in `coefficients`, is the
quantity to summarise.

## Note

If the regression coefficient is significantly different to one, the
null hypothesis of drift is rejected.

## References

Marroig, G., and Cheverud, J. M. (2004). Did natural selection or
genetic drift produce the cranial diversification of neotropical
monkeys? The American Naturalist, 163(3), 417-428. doi:10.1086/381693

Proa, M., O'Higgins, P. and Monteiro, L. R. (2013), Type I error rates
for testing genetic drift with phenotypic covariance matrices: A
simulation study. Evolution, 67: 185-195. doi:
10.1111/j.1558-5646.2012.01746.x

## Author

Ana Paula Assis, Diogo Melo

## Examples

``` r

#Input can be an array with means in each row or a list of mean vectors
means = array(rnorm(40*10), c(10, 40)) 
cov.matrix = RandomMatrix(40, 1, 1, 10)
DriftTest(means, cov.matrix)

#> $regression
#> 
#> Call:
#> lm(formula = log.B_variance ~ log.W_eVals)
#> 
#> Coefficients:
#> (Intercept)  log.W_eVals  
#>   -0.042281    -0.002778  
#> 
#> 
#> $coefficient_CI_95
#>                   2.5 %     97.5 %
#> (Intercept) -0.25503558 0.17047289
#> log.W_eVals -0.03023717 0.02468095
#> 
#> $log.between_group_variance
#>  [1] -0.220206785 -0.340212563  0.542571873 -1.095064588  0.544602811
#>  [6] -0.896255645  0.669711188 -0.346358876  0.236069708  0.684793639
#> [11]  0.713281489  0.297657027 -0.775585951 -0.019114334 -0.114074997
#> [16]  0.079986146 -0.102634163 -0.235730050  0.160914458 -0.205054968
#> [21] -0.757201509  0.605973009 -0.165427533 -0.593000973 -0.046162842
#> [26] -0.539641971 -0.446962380 -0.350386762 -0.054901072  0.727482820
#> [31]  0.448217521 -0.629753163  0.261098319  0.133805684  0.838700300
#> [36]  0.007970183 -0.052360082 -0.192550769  0.346542804 -0.234349989
#> 
#> $log.W_eVals
#>  [1]   4.2118668   3.9342648   3.0352478   2.8608939   2.4866637   2.3037469
#>  [7]   1.5915615   1.0261857   0.4628124   0.1095323  -0.5567053  -0.8153355
#> [13]  -1.4695953  -2.0371980  -3.7336138  -4.4535449  -4.6845991  -4.8864526
#> [19]  -6.1217418  -6.3293430  -6.5770922  -6.6430447  -6.6679414  -6.8291389
#> [25]  -7.0910496  -7.3889469  -7.5449820  -7.7513254  -8.0478676  -8.4175047
#> [31]  -8.6724358  -8.8459607  -9.2830458  -9.5064307 -10.1508899 -10.5674343
#> [37] -13.2333003 -14.3813795 -15.9733820 -21.2871774
#> 
#> $drift_rejected
#>  5 % 
#> TRUE 
#> 
#> $plot

#> 

# a posterior sample of the matrix: one regression per draw
k <- 6
sample.W <- array(replicate(20, RandomMatrix(k, 1, 1, 10)), c(k, k, 20))
DriftTest(array(rnorm(10*k), c(10, k)), sample.W)$coefficients[1:3, ]
#>        intercept        slope slope_lower_95 slope_upper_95
#> [1,] -0.08765079 -0.002048934     -0.2218811      0.2177833
#> [2,] -0.06810045  0.013847163     -0.1116004      0.1392947
#> [3,] -0.08518525  0.024326436     -0.1454522      0.1941051
```
