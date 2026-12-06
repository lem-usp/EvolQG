# Calculate Mahalonabis distance for many vectors

Calculates the Mahalanobis distance between a list of species mean,
using a global covariance matrix

## Usage

``` r
MultiMahalanobis(means, cov.matrix, parallel = FALSE)
```

## Arguments

- means:

  list or array of species means being compared. array must have means
  in the rows.

- cov.matrix:

  a single covariance matrix defining the scale (or metric tensor) to be
  used in the distance calculation. It can also be a posterior sample of
  the matrix, either a traits x traits x draws array (as in
  `stanimal::fit_draws(fit)$G`) or an `mcmc_sample`.

- parallel:

  Deprecated and ignored. Distances are computed in a single vectorised
  step.

## Value

returns a matrix of species-species (non-squared) Mahalanobis distances.
If there is a single mean, a 1 x 1 matrix with a zero is returned. For a
posterior sample of `cov.matrix` it returns a sample of distance
matrices, one per draw, in the layout of the input: a groups x groups x
draws array for a traits x traits x draws array, and an `mcmc_sample`
(draws x groups x groups) for an `mcmc_sample`.

## Details

The Mahalanobis distance between two means x and y is d(x, y) =
sqrt((x - y)' S^-1 (x - y)), where S is the covariance matrix given in
`cov.matrix` and S^-1 is its inverse. It is the euclidean distance after
rescaling the trait space by S. The function computes this distance (not
squared) for all pairs of means, using the same shared covariance matrix
S for every pair.

## References

Mahalanobis, P. C. (1936). On the generalised distance in statistics.
Proceedings of the National Institute of Sciences of India 2: 49-55.

## See also

[`mahalanobis`](https://rdrr.io/r/stats/mahalanobis.html)

## Author

Diogo Melo

## Examples

``` r
mean.1 <- colMeans(matrix(rnorm(30*10), 30, 10))
mean.2 <- colMeans(matrix(rnorm(30*10), 30, 10))
mean.3 <- colMeans(matrix(rnorm(30*10), 30, 10))
mean.list <- list(mean.1, mean.2, mean.3)

# If cov.matrix is the identity, calculated distance is euclidian:
euclidian <- MultiMahalanobis(mean.list, diag(10))
# Using a matrix with half the variance will give twice the distance between each mean:
half.euclidian  <- MultiMahalanobis(mean.list, diag(10)/2)

# Other covariance matrices will give different distances, measured in the scale of the matrix
non.euclidian <- MultiMahalanobis(mean.list, RandomMatrix(10))

#Input can be an array with means in each row
mean.array = array(1:36, c(9, 4))
mat = RandomMatrix(4)
MultiMahalanobis(mean.array, mat)
#>          1        2        3        4        5        6        7        8
#> 1  0.00000 10.40386 20.80772 31.21159 41.61545 52.01931 62.42317 72.82703
#> 2 10.40386  0.00000 10.40386 20.80772 31.21159 41.61545 52.01931 62.42317
#> 3 20.80772 10.40386  0.00000 10.40386 20.80772 31.21159 41.61545 52.01931
#> 4 31.21159 20.80772 10.40386  0.00000 10.40386 20.80772 31.21159 41.61545
#> 5 41.61545 31.21159 20.80772 10.40386  0.00000 10.40386 20.80772 31.21159
#> 6 52.01931 41.61545 31.21159 20.80772 10.40386  0.00000 10.40386 20.80772
#> 7 62.42317 52.01931 41.61545 31.21159 20.80772 10.40386  0.00000 10.40386
#> 8 72.82703 62.42317 52.01931 41.61545 31.21159 20.80772 10.40386  0.00000
#> 9 83.23090 72.82703 62.42317 52.01931 41.61545 31.21159 20.80772 10.40386
#>          9
#> 1 83.23090
#> 2 72.82703
#> 3 62.42317
#> 4 52.01931
#> 5 41.61545
#> 6 31.21159
#> 7 20.80772
#> 8 10.40386
#> 9  0.00000

# a posterior sample of the matrix gives one distance matrix per draw
mat.sample <- array(replicate(10, RandomMatrix(4)), c(4, 4, 10))
dim(MultiMahalanobis(mean.array, mat.sample))
#> [1]  9  9 10
```
