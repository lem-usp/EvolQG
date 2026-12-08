# Eigentensor Decomposition

This function performs eigentensor decomposition on a set of covariance
matrices.

## Usage

``` r
EigenTensorDecomposition(matrices, return.projection = TRUE, ...)

# S3 method for class 'list'
EigenTensorDecomposition(matrices, return.projection = TRUE, ...)

# Default S3 method
EigenTensorDecomposition(matrices, return.projection = TRUE, ...)
```

## Arguments

- matrices:

  k x k x m array of m covariance matrices with k traits, a list of m
  matrices, an `mcmc_sample`, or a list of posterior samples (see
  Details);

- return.projection:

  Should we project covariance matrices into estimated eigentensors?
  Defaults to TRUE

- ...:

  additional arguments for methods, passed to
  [`MeanMatrix`](https://diogro.github.io/evolqg/reference/MeanMatrix.md).
  For a list of posterior samples, `parallel = TRUE` runs the draws in
  parallel (a foreach backend must be registered).

## Value

List with the following components:

mean mean covariance matrices used to center the sample (obtained from
[`MeanMatrix`](https://diogro.github.io/evolqg/reference/MeanMatrix.md))

mean.sqrt square root of mean matrix (saved for use in other functions,
such as
[`ProjectMatrix`](https://diogro.github.io/evolqg/reference/ProjectMatrix.md)
and
[`RevertMatrix`](https://diogro.github.io/evolqg/reference/RevertMatrix.md))

values vector of ordered eigenvalues associated with eigentensors;

matrices array of eigentensor in matrix form;

projection matrix of unstandardized projected covariance matrices over
eigentensors.

For a list of posterior samples, a list with `draws`, a list with one
decomposition (the list above) per draw, and `values`, the draws x
tensors matrix of their eigenvalues (`NULL` if the number of tensors
differs between draws).

## Details

The number of estimated eigentensors is the minimum between the number
of data points (m) minus one and the number of independent variables
(k(k + 1)/2), in a similar manner to the usual principal component
analysis.

All computations are done in the affine-invariant (log-Euclidean) space
around the Riemannian mean of the matrices: each matrix A is mapped to
\\\log(M^{-1/2} A M^{-1/2})\\, with M the mean from
[`MeanMatrix`](https://diogro.github.io/evolqg/reference/MeanMatrix.md),
and the covariance tensor Sigma of these log-centered matrices is
decomposed. The eigentensors are therefore orthonormal (Frobenius norm)
symmetric matrices in this space, the eigenvalues are the variances of
the projections, and the projections are uncorrelated PCA-like scores
(they have mean zero, since the mean is the Karcher mean).
[`ProjectMatrix`](https://diogro.github.io/evolqg/reference/ProjectMatrix.md)
and
[`RevertMatrix`](https://diogro.github.io/evolqg/reference/RevertMatrix.md)
move between matrices and scores in this same space. (Versions before
1.0 built Sigma from the raw matrix elements, but projected log-centered
matrices, so values, tensors and scores did not correspond to each
other.)

**Posterior samples.** A k x k x m array is the layout of a posterior
sample from stanimal, and it always meant m matrices to decompose
together. That is unchanged: a single sample, such as
`stanimal::fit_draws(fit)$G`, gives one decomposition of its draws, a
legitimate way to describe the variation of one posterior. An
`mcmc_sample` (draws first) is treated the same way, as its draws.

To compare populations, pass a named list with one sample per population
(arrays or `mcmc_sample` objects, all with the same number of draws).
Draw i of every population is decomposed together, so each draw gives a
decomposition of the populations. The result is a list with `draws`, the
decompositions in draw order, and `values`, the draws x tensors matrix
of eigenvalues. Eigentensors have an arbitrary sign and can swap order
between draws when eigenvalues are close, and they are not aligned
across draws, so compare the eigenvalues, or sign-invariant quantities,
not individual eigentensors. Each decomposition equals the one obtained
by calling the function on the list of that draw's matrices. No random
numbers are used.

## References

Basser P. J., Pajevic S. 2007. Spectral decomposition of a 4th-order
covariance tensor: Applications to diffusion tensor MRI. Signal
Processing. 87:220-236.

Hine E., Chenoweth S. F., Rundle H. D., Blows M. W. 2009. Characterizing
the evolution of genetic variance using genetic covariance tensors.
Philosophical transactions of the Royal Society of London. Series B,
Biological sciences. 364:1567-78.

## See also

[`ProjectMatrix`](https://diogro.github.io/evolqg/reference/ProjectMatrix.md),
[`RevertMatrix`](https://diogro.github.io/evolqg/reference/RevertMatrix.md)

## Author

Guilherme Garcia, Diogo Melo

## Examples

``` r
data(dentus)

dentus.vcv <- daply (dentus, .(species), function(x) cov(x[,-5]))

dentus.vcv <- aperm(dentus.vcv, c(2, 3, 1))

dentus.etd <- EigenTensorDecomposition(dentus.vcv, TRUE)

# Plot some results
oldpar <- par(mfrow = c(1,2))  
plot(dentus.etd $ values, pch = 20, type = 'b', ylab = 'Eigenvalue')
plot(dentus.etd $ projection [, 1:2], pch = 20, 
     xlab = 'Eigentensor 1', ylab = 'Eigentensor 2')
text(dentus.etd $ projection [, 1:2],
     labels = rownames (dentus.etd $ projection), pos = 2)

par(oldpar)  

# a posterior sample for each of three populations: one decomposition per draw
k <- 4; n <- 10
draws <- function() array(replicate(n, RandomMatrix(k, 1, 1, 5)), c(k, k, n))
post <- list(popA = draws(), popB = draws(), popC = draws())
etd.post <- EigenTensorDecomposition(post)
dim(etd.post$values)
#> [1] 10  2

# \donttest{
# we can also deal with posterior samples of covariance matrices using plyr

dentus.models <- dlply(dentus, .(species), 
                       lm, formula = cbind(humerus, ulna, femur, tibia) ~ 1)

dentus.matrices <- llply(dentus.models, BayesianCalculateMatrix, samples = 100)

dentus.post.vcv <- laply(dentus.matrices, function (L) L $ Ps)

dentus.post.vcv <- aperm(dentus.post.vcv, c(3, 4, 1, 2))

# this will perform one eigentensor decomposition for each set of posterior samples
dentus.post.etd <- alply(dentus.post.vcv, 4, EigenTensorDecomposition)

# which would allow us to observe the posterior 
# distribution of associated eigenvalues, for example
dentus.post.eval <- laply (dentus.post.etd, function (L) L $ values)

boxplot(dentus.post.eval, xlab = 'Index', ylab = 'Value', 
        main = 'Posterior Eigenvalue Distribution')

# }
```
