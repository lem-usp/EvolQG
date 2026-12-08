# Project Covariance Matrix

This function projects a given covariance matrix into the basis provided
by an eigentensor decomposition.

## Usage

``` r
ProjectMatrix(matrix, etd)
```

## Arguments

- matrix:

  A symmetric covariance matrix for k traits, or a posterior sample of
  covariance matrices (a traits x traits x draws array such as
  `stanimal::fit_draws(fit)$G`, or an `mcmc_sample`).

- etd:

  Eigentensor decomposition of m covariance matrices for k traits
  (obtained from
  [`EigenTensorDecomposition`](https://diogro.github.io/evolqg/reference/EigenTensorDecomposition.md))

## Value

For a sample, a draws x eigentensors matrix with the scores of each
draw, in draw order and with the eigentensors as column names. Each row
equals the vector returned for that draw's matrix. Otherwise, vector of
scores of given covariance matrix onto eigentensor basis. The scores are
the Frobenius products of the eigentensors with the log-centered matrix,
as in the `projection` of
[`EigenTensorDecomposition`](https://diogro.github.io/evolqg/reference/EigenTensorDecomposition.md),
and
[`RevertMatrix`](https://diogro.github.io/evolqg/reference/RevertMatrix.md)
is its inverse.

## Details

The mean, its inverse square root and the eigentensors are prepared once
and reused for every draw. No random numbers are used.

## References

Basser P. J., Pajevic S. 2007. Spectral decomposition of a 4th-order
covariance tensor: Applications to diffusion tensor MRI. Signal
Processing. 87:220-236.

Hine E., Chenoweth S. F., Rundle H. D., Blows M. W. 2009. Characterizing
the evolution of genetic variance using genetic covariance tensors.
Philosophical transactions of the Royal Society of London. Series B,
Biological sciences. 364:1567-78.

## See also

[`EigenTensorDecomposition`](https://diogro.github.io/evolqg/reference/EigenTensorDecomposition.md),
[`RevertMatrix`](https://diogro.github.io/evolqg/reference/RevertMatrix.md)

## Author

Guilherme Garcia, Diogo Melo

## Examples

``` r
# a posterior sample projected onto the eigentensors of three populations
k <- 4; n <- 10
draws <- function() array(replicate(n, RandomMatrix(k, 1, 1, 5)), c(k, k, n))
pops <- list(popA = draws(), popB = draws(), popC = draws())
etd <- EigenTensorDecomposition(simplify2array(lapply(pops, function(x) MeanMatrix(x))))
dim(ProjectMatrix(pops$popA, etd))
#> [1] 10  2

# this function is useful for projecting posterior samples for a set of 
# covariance matrices onto the eigentensor decomposition done 
# on their estimated means
# \donttest{
data(dentus)

dentus.models <- dlply(dentus, .(species), lm, 
                       formula = cbind(humerus, ulna, femur, tibia) ~ 1)

dentus.matrices <- llply(dentus.models, BayesianCalculateMatrix, samples = 100)

dentus.post.vcv <- laply(dentus.matrices, function (L) L $ Ps)
dentus.post.vcv <- aperm(dentus.post.vcv, c(3, 4, 1, 2))

dentus.mean.vcv <- aaply(dentus.post.vcv, 3, MeanMatrix)
dentus.mean.vcv <- aperm(dentus.mean.vcv, c(2, 3, 1))

dentus.mean.etd <- EigenTensorDecomposition(dentus.mean.vcv)
dentus.mean.proj <- data.frame('species' = LETTERS [1:5], dentus.mean.etd $ projection)

dentus.post.proj <- adply(dentus.post.vcv, c(3, 4), ProjectMatrix, etd = dentus.mean.etd)
colnames(dentus.post.proj) [1:2] <- c('species', 'sample')
levels(dentus.post.proj $ species) <- LETTERS[1:5]

require(ggplot2)
ggplot() +
  geom_point(aes(x = ET1, y = ET2, color = species), 
     data = dentus.mean.proj, shape = '+', size = 8) +
  geom_point(aes(x = ET1, y = ET2, color = species), 
     data = dentus.post.proj, shape = '+', size = 3) +
  theme_bw()

# }
```
