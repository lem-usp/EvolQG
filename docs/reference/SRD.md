# Compare matrices via Selection Response Decomposition

Based on Random Skewers technique, selection response vectors are
expanded in direct and indirect components by trait and compared via
vector correlations.

## Usage

``` r
SRD(cov.x, cov.y, ...)

# Default S3 method
SRD(cov.x, cov.y, iterations = 1000, skewers = NULL, parallel = FALSE, ...)

# S3 method for class 'list'
SRD(
  cov.x,
  cov.y = NULL,
  iterations = 1000,
  parallel = FALSE,
  skewers = NULL,
  ...
)

# S3 method for class 'SRD'
plot(x, matrix.label = "", ...)
```

## Arguments

- cov.x:

  Covariance matrix being compared. cov.x can be a matrix or a list.

- cov.y:

  Covariance matrix being compared. Ignored (with a warning) if cov.x is
  a list.

- ...:

  additional parameters passed to other methods

- iterations:

  Number of random vectors used in comparison

- skewers:

  optional size x iterations matrix of random vectors (one per column)
  to use instead of drawing new ones. For posterior samples one set is
  drawn once and shared by all draws.

- parallel:

  if TRUE computations are done in parallel. Some foreach back-end must
  be registered, like doParallel or doMC.

- x:

  Output from SRD function, used in plotting

- matrix.label:

  Plot label

## Value

List of SRD scores means, confidence intervals, standard deviations,
centered means e centered standard deviations

pc1 scored along the pc1 of the mean/SD correlation matrix

model List of linear model results from mean/SD correlation. Quantiles,
interval and divergent traits

## Details

Output can be plotted using PlotSRD function

## Note

If input is a list, output is a symmetric list array with pairwise
comparisons. The list must have at least two matrices. With fewer than
40 iterations the 2.5% and 97.5% limits use the smallest and largest
values.

## Posterior samples

If `cov.x` or `cov.y` is a posterior sample (a traits x traits x draws
array from
[`stanimal::fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.html),
or an `mcmc_sample`), every draw is a full SRD comparison. Two samples
are paired draw by draw and need the same number of draws, a sample and
a single matrix reuse the matrix for every draw. The random vectors are
drawn once and shared by all draws, so differences between draws come
from the matrices. The result has class `c("SRD_sample", "SRD")` and is
a list with

- `scores`, `lower`, `upper`, `sd`: draws x traits matrices with the
  mean SRD score of each trait (the "ARC" column of a single
  comparison), its 2.5% and 97.5% limits over the random vectors, and
  its standard deviation over them.

- `pc1`, `divergent`: draws x traits matrices with the standardised PC1
  score and the 0/1 divergence code of each draw. Both are relative to
  the other traits of the same draw (the mean and SD scores are centred
  over traits and the critical value is taken from that draw's own PC1),
  so `colMeans(divergent)` is the posterior probability that a trait is
  among the divergent ones.

- `summary`: traits x (posterior mean, 2.5%, median and 97.5% limits and
  SD of the score, and `prob.divergent`).

- `draws`: a list with one SRD object per draw.

- `output`, `model`: the posterior summaries in the layout of a single
  SRD object, with posterior limits of the score as the interval and
  `code` equal to 1 when `prob.divergent` is above 0.5.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of the result
  uses them, so it shows posterior intervals and the traits that are
  divergent in most draws.

For a list of samples (one per population, same number of draws) the
list method is run once per draw with shared random vectors, and a list
with one element per draw is returned.

## References

Marroig, G., Melo, D., Porto, A., Sebastiao, H., and Garcia, G. (2011).
Selection Response Decomposition (SRD): A New Tool for Dissecting
Differences and Similarities Between Matrices. Evolutionary Biology,
38(2), 225-241. doi:10.1007/s11692-010-9107-2

## See also

[`RandomSkewers`](https://diogro.github.io/evolqg/reference/RandomSkewers.md)

## Author

Diogo Melo, Guilherme Garcia

## Examples

``` r
cov.matrix.1 <- cov(matrix(rnorm(30*10), 30, 10))
cov.matrix.2 <- cov(matrix(rnorm(30*10), 30, 10))
colnames(cov.matrix.1) <- colnames(cov.matrix.2) <- sample(letters, 10)
rownames(cov.matrix.1) <- rownames(cov.matrix.2) <- colnames(cov.matrix.1)
srd.output <- SRD(cov.matrix.1, cov.matrix.2)

#lists
m.list <- RandomMatrix(10, 4)
srd.array.result = SRD(m.list, iterations = 100)

#divergent traits
colnames(cov.matrix.1)[as.logical(srd.output$model$code)]
#> [1] "c"

#Plot
plot(srd.output)


# posterior samples: traits x traits x draws arrays, as from stanimal::fit_draws(fit)$G
sims <- array(replicate(20, RandomMatrix(10, 1, 1, 10)), c(10, 10, 20))
sims2 <- array(replicate(20, RandomMatrix(10, 1, 1, 10)), c(10, 10, 20))
srd.post <- SRD(sims, sims2, iterations = 100)
srd.post$summary
#>             ARC         IC-    median       IC+        SD prob.divergent
#>  [1,] 0.1865774 -0.21116240 0.1760756 0.5275080 0.2396498           0.25
#>  [2,] 0.4332164  0.00150512 0.4954384 0.7098496 0.2057210           0.15
#>  [3,] 0.3382052 -0.05139498 0.3647786 0.6684095 0.2179672           0.35
#>  [4,] 0.3395694 -0.10219715 0.3065878 0.7398673 0.2551503           0.20
#>  [5,] 0.3817738 -0.07848457 0.3591221 0.7636925 0.2536875           0.10
#>  [6,] 0.3298614 -0.15838087 0.2874415 0.7716775 0.2687122           0.20
#>  [7,] 0.3046353 -0.05036320 0.3094592 0.6787036 0.2142224           0.25
#>  [8,] 0.2187671 -0.31584858 0.2305820 0.6953588 0.2904302           0.40
#>  [9,] 0.1921047 -0.27703172 0.1803791 0.8368050 0.3057870           0.55
#> [10,] 0.3092369 -0.15595121 0.2521094 0.6977419 0.2415193           0.25
plot(srd.post)


## For the array generated by SRD(m.list) you must index the idividual positions for plotting:
plot(srd.array.result[1,2][[1]])

plot(srd.array.result[3,4][[1]])


if (FALSE) { # \dontrun{
#Multiple threads can be used with some foreach backend library, like doParallel
library(doParallel)
registerDoParallel(cores = 2)
SRD(m.list, parallel = TRUE)
} # }
```
