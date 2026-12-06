# Compare matrices via Mantel Correlation

Calculates correlation matrix correlation and significance via Mantel
test.

## Usage

``` r
MantelCor(cor.x, cor.y, ...)

# Default S3 method
MantelCor(
  cor.x,
  cor.y,
  permutations = 1000,
  ...,
  landmark.dim = NULL,
  withinLandmark = FALSE,
  mod = FALSE
)

# S3 method for class 'list'
MantelCor(
  cor.x,
  cor.y = NULL,
  permutations = 1000,
  repeat.vector = NULL,
  parallel = FALSE,
  baseline = TRUE,
  ...
)

# S3 method for class 'mcmc_sample'
MantelCor(cor.x, cor.y, ..., parallel = FALSE, baseline = TRUE)

MatrixCor(cor.x, cor.y, ...)

# Default S3 method
MatrixCor(cor.x, cor.y, ...)

# S3 method for class 'list'
MatrixCor(
  cor.x,
  cor.y = NULL,
  permutations = 1000,
  repeat.vector = NULL,
  parallel = FALSE,
  baseline = TRUE,
  ...
)

# S3 method for class 'mcmc_sample'
MatrixCor(cor.x, cor.y, ..., parallel = FALSE, baseline = TRUE)
```

## Arguments

- cor.x:

  Single correlation matrix or list of correlation matrices.

  If single matrix is supplied, it is compared to cor.y.

  If list is supplied and no cor.y is supplied, all matrices are
  compared.

  If cor.y is supplied, all matrices in list are compared to it.

- cor.y:

  First argument is compared to cor.y. Optional if cor.x is a list.

- ...:

  additional arguments passed to other methods

- permutations:

  Number of permutations used in significance calculation.

- landmark.dim:

  Used if permutations should be performed maintaining landmark
  structure in geometric morphometric data. Either 2 for 2d data or 3
  for 3d data. Default is NULL for non geometric morphomotric data.

- withinLandmark:

  Logical. If TRUE within-landmark correlations are also used in the
  calculation of matrix correlation (all lower triangle elements are
  used). Only used if landmark.dim is passed, default is FALSE.

- mod:

  Set TRUE to use mantel in testing modularity hypothesis. Should only
  be used in MantelModTest.

- repeat.vector:

  Vector of repeatabilities for correlation correction.

- parallel:

  if TRUE computations are done in parallel. Some foreach back-end must
  be registered, like doParallel or doMC.

- baseline:

  Only used when both arguments are posterior samples. If TRUE (the
  default) the same comparison is also done within each sample, every
  draw against another draw of its own sample, and the result is a
  [`posterior_comparison`](https://diogro.github.io/evolqg/reference/posterior_comparison.md)
  that holds this baseline. If FALSE a plain numeric vector is returned.
  For a list of samples the baseline of each sample fills the diagonal
  of every comparison matrix, unless `repeat.vector` is given.

## Value

If cor.x and cor.y are passed, returns matrix Pearson correlation
coefficient and significance via Mantel permutations.

If cor.x is a list of matrices and cor.y is passed, same as above, but
for all matrices in cor.x.

If only cor.x is passed, a matrix of MantelCor average values and
probabilities of all comparisons. If repeat.vector is passed, comparison
matrix is corrected above diagonal and repeatabilities returned in
diagonal.

For two samples, a numeric vector with one correlation per draw, of
class
[`posterior_comparison`](https://diogro.github.io/evolqg/reference/posterior_comparison.md).
For a sample and a single matrix, a data frame with one row per draw (a
`.id` column and `correlations`). For a list of m samples and no cor.y,
an m x m x draws array of the matrix correlations (comparisons in the
lower triangle, repeatabilities on the diagonal if repeat.vector is
given, list names as dimnames). The probabilities are dropped because no
permutation test is run. For a list of samples and a matrix or sample
cor.y, a draws x m matrix, columns named after the list.

## Details

MantelCor computes the Pearson correlation between the elements of the
lower triangles (excluding the diagonal) of the two matrices. Its
significance comes from a permutation test: the rows and columns of
`cor.x` are permuted together, the correlation with `cor.y` is
recomputed for each permutation, and these correlations form the null
distribution. The p-value (reported as `Probability`) is (sum(null \>=
observed) + 1)/(permutations + 1), so it is never 0. Values equal to the
observed correlation up to floating point error count as equal. If there
are fewer than 5040 distinct permutations (7 traits or fewer), or more
permutations are requested than exist, all distinct permutations
(without the identity) are enumerated instead of sampled; if there are
more of them than `permutations`, a random subset of that size is used,
and the number of permutations in the formula above is the number
actually used.

If `landmark.dim` is given, the traits are grouped in landmarks of 2 or
3 consecutive coordinates, and the permutations shuffle whole landmarks
(keeping the coordinates of a landmark together); these permutations are
always sampled at random. By default (`withinLandmark = FALSE`) only
correlations between traits of different landmarks are used, both for
the observed correlation and for the null distribution. With
`withinLandmark = TRUE` all elements of the lower triangle are used,
including those between coordinates of the same landmark (the diagonal
is always excluded).

**Posterior samples.** `cor.x` and `cor.y` can also be a posterior
sample: an `mcmc_sample` (draws x traits x traits) or a numeric traits x
traits x draws array, as returned by `stanimal::fit_draws(fit)$corrG`.
Both layouts give the same numbers and can be mixed. Two samples are
compared draw by draw (the i-th draw of each) and must have the same
number of draws. A sample and a single matrix, in either order, compare
every draw with the matrix. A plain list of samples (one per population)
is compared draw by draw. Passing a whole fit instead of one of its
matrix samples is an error.

For a sample, `MantelCor` does *not* run the permutation test: it
returns the same matrix correlation as `MatrixCor`, one per draw, with
no probability, and `permutations`, `landmark.dim`, `withinLandmark` and
`mod` are ignored. Every draw is converted to a correlation matrix with
`cov2cor` first, so covariance samples are accepted, and the warning
about matrices that are not correlation matrices does not apply to
samples. A permutation p-value per draw would need `permutations`
correlations for each of thousands of draws and has no natural summary
across the posterior.

## Note

If the significance is not needed, MatrixCor provides the correlation
and skips the permutations, so it is much faster.

## Reading the posterior of a comparison

Each draw of a posterior carries estimation error, so the similarity
between two draws is lower than the similarity between the matrices they
estimate. Two samples from the same posterior do not give 1. For two
samples the result therefore includes a baseline: the same comparison
within each sample, every draw against another draw of its own sample,
which shows the values expected when the two matrices are the same.
Printing the result shows the between-sample values, the two baselines
and their difference, see
[`posterior_comparison`](https://diogro.github.io/evolqg/reference/posterior_comparison.md).
A sample compared with a single matrix has no baseline.

## References

Mantel, N. (1967). The detection of disease clustering and a generalized
regression approach. Cancer Research 27(2): 209-220.

## See also

[`KrzCor`](https://diogro.github.io/evolqg/reference/KrzCor.md),[`RandomSkewers`](https://diogro.github.io/evolqg/reference/RandomSkewers.md),[`RandomSkewers`](https://diogro.github.io/evolqg/reference/RandomSkewers.md),[`TestModularity`](https://diogro.github.io/evolqg/reference/TestModularity.md),
[`MantelModTest`](https://diogro.github.io/evolqg/reference/MantelModTest.md)

## Author

Diogo Melo, Guilherme Garcia

## Examples

``` r
c1 <- RandomMatrix(10, 1, 1, 10)
c2 <- RandomMatrix(10, 1, 1, 10)
c3 <- RandomMatrix(10, 1, 1, 10)
MantelCor(cov2cor(c1), cov2cor(c2))
#>         rho Probability 
#>   0.1760913   0.1238761 

cov.list <- list(c1, c2, c3)
cor.list <- lapply(list(c1, c2, c3), cov2cor)

MantelCor(cor.list)
#> $correlations
#>           1           2 3
#> 1 0.0000000  0.00000000 0
#> 2 0.1760913  0.00000000 0
#> 3 0.3395891 -0.01711578 0
#> 
#> $probabilities
#>            1         2 3
#> 1 0.00000000 0.0000000 0
#> 2 0.11588412 0.0000000 0
#> 3 0.04695305 0.4515485 0
#> 

# For repeatabilities we can use MatrixCor, which skips the significance calculation
reps <- unlist(lapply(cov.list, MonteCarloRep, 10, MatrixCor, correlation = TRUE))
MantelCor(cor.list, repeat.vector = reps)
#> $correlations
#>           1           2           3
#> 1 0.8671965  0.20159528  0.39432711
#> 2 0.1760913  0.87982715 -0.01973148
#> 3 0.3395891 -0.01711578  0.85521757
#> 
#> $probabilities
#>            1         2 3
#> 1 0.00000000 0.0000000 0
#> 2 0.10889111 0.0000000 0
#> 3 0.03896104 0.4625375 0
#> 

c4 <- RandomMatrix(10)
MantelCor(cor.list, c4)
#>           rho Probability
#> 1 -0.08420045   0.6663337
#> 2 -0.12957362   0.8371628
#> 3 -0.12396505   0.7572428

# posterior samples: traits x traits x draws arrays, like stanimal::fit_draws(fit)$corrG
S1 <- array(replicate(5, cov2cor(RandomMatrix(4, 1, 1, 5))), c(4, 4, 5))
S2 <- array(replicate(5, cov2cor(RandomMatrix(4, 1, 1, 5))), c(4, 4, 5))
MantelCor(S1, S2)     # matrix correlation per draw, no permutation test
#> MatrixCor between two posterior samples, 5 draws
#>              mean median   2.5%  97.5%
#> between     0.086 -0.170 -0.348  0.846
#> within.x   -0.380 -0.295 -0.785 -0.076
#> within.y   -0.141 -0.044 -0.440  0.141
#> difference  0.346  0.142 -0.001  1.142
#> within: each sample against its own draws in another order, the values expected
#> when the two matrices are the same. difference: between minus the mean of the two.
#> Proportion of draws with a lower similarity between than within: 0.2
MatrixCor(list(pop1 = S1, pop2 = S2))
#> , , 1
#> 
#>            pop1       pop2
#> pop1 -0.2945846  0.0000000
#> pop2 -0.3665771 -0.4166863
#> 
#> , , 2
#> 
#>            pop1       pop2
#> pop1 -0.6036904  0.0000000
#> pop2  0.9140431 -0.0443214
#> 
#> , , 3
#> 
#>            pop1       pop2
#> pop1 -0.1247723 0.00000000
#> pop2  0.2343097 0.04822405
#> 
#> , , 4
#> 
#>            pop1      pop2
#> pop1 -0.8051895 0.0000000
#> pop2 -0.1845470 0.1515143
#> 
#> , , 5
#> 
#>             pop1       pop2
#> pop1 -0.07030953  0.0000000
#> pop2 -0.16961643 -0.4428269
#> 

if (FALSE) { # \dontrun{
#Multiple threads can be used with some foreach backend library, like doParallel or doMC
library(doParallel)
registerDoParallel(cores = 2)
MantelCor(cor.list, parallel = TRUE)
} # }
```
