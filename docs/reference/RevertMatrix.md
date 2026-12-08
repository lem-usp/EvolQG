# Revert Matrix

Constructs a covariance matrix based on scores over covariance matrix
eigentensors.

## Usage

``` r
RevertMatrix(values, etd, scaled = TRUE)
```

## Arguments

- values:

  vector of values to build matrix, each value corresponding to a score
  on the ordered set of eigentensors (up to the maximum number of
  eigentensors on the target decomposition); if there are less values
  than eigentensors provided in etd (see below), the function will
  assume zero as the value for the score in remaining eigentensors. A
  matrix with one row per draw and one column per eigentensor (such as
  the output of
  [`ProjectMatrix`](https://diogro.github.io/evolqg/reference/ProjectMatrix.md)
  on a posterior sample) gives a sample of matrices. A matrix with a
  single row is read as one vector of scores.

- etd:

  Eigentensor decomposition of m covariance matrices for k traits
  (obtained from
  [`EigenTensorDecomposition`](https://diogro.github.io/evolqg/reference/EigenTensorDecomposition.md))

- scaled:

  should we treat each score as a value given in standard deviations for
  each eigentensor? Defaults to TRUE

## Value

For a matrix `values` with several rows, a sample of covariance matrices
in the layout of stanimal, a k x k x draws array (one matrix per row, in
row order, with the trait names of the eigentensors). Each matrix equals
the one returned for that row of values. Otherwise, a symmetric
covariance matrix with k traits. It is the exact inverse of
[`ProjectMatrix`](https://diogro.github.io/evolqg/reference/ProjectMatrix.md):
`ProjectMatrix(RevertMatrix(scores, etd, scaled = FALSE), etd)` returns
`scores`.

## References

Basser P. J., Pajevic S. 2007. Spectral decomposition of a 4th-order
covariance tensor: Applications to diffusion tensor MRI. Signal
Processing. 87:220-236.

Hine E., Chenoweth S. F., Rundle H. D., Blows M. W. 2009. Characterizing
the evolution of genetic variance using genetic covariance tensors.
Philosophical transactions of the Royal Society of London. Series B,
Biological sciences. 364:1567-78.

## Examples

``` r

## we can use RevertMatrix to represent eigentensors using SRD to compare two matrices
## which differ with respect to their projections on a single directions

data(dentus)

dentus.vcv <- daply (dentus, .(species), function(x) cov(x[,-5]))

dentus.vcv <- aperm(dentus.vcv, c(2, 3, 1))

dentus.etd <- EigenTensorDecomposition(dentus.vcv, TRUE)

## a matrix of scores with one row per draw gives a sample of matrices (k x k x draws)
dim(RevertMatrix(matrix(c(-1, 0, 1, 0, 1, -1), 3), dentus.etd))
#> [1] 4 4 3

## calling RevertMatrix with a single value will use this value as the score
## on the first eigentensor and use zero as the value of remaining scores

low.et1 <- RevertMatrix(-1.96, dentus.etd, TRUE)
upp.et1 <- RevertMatrix(1.96, dentus.etd, TRUE)

srd.et1 <- SRD(low.et1, upp.et1)
 
plot(srd.et1)


## we can also look at the second eigentensor, by providing each call 
## of RevertMatrix with a vector of two values, the first being zero

low.et2 <- RevertMatrix(c(0, -1.96), dentus.etd, TRUE)
upp.et2 <- RevertMatrix(c(0, 1.96), dentus.etd, TRUE)

srd.et2 <- SRD(low.et2, upp.et2)
 
plot(srd.et2)

```
