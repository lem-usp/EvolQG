# Print Matrix to file

Print a matrix or a list of matrices to file

## Usage

``` r
PrintMatrix(x, ...)

# Default S3 method
PrintMatrix(x, output.file, ...)

# S3 method for class 'list'
PrintMatrix(x, output.file, ...)
```

## Arguments

- x:

  Matrix, list of matrices, or a posterior sample of matrices (a traits
  x traits x draws array or an `mcmc_sample`). A sample is written like
  a list of matrices, one block per draw, labelled "1", "2", ...

- ...:

  Additional parameters

- output.file:

  Output file

## Value

Prints coma separated matrices, with labels

## Author

Diogo Melo

## Examples

``` r
m.list <- RandomMatrix(10, 4)
tmp = file.path(tempdir(), "matrix.csv")
PrintMatrix(m.list, output.file = tmp )

sample <- array(replicate(3, RandomMatrix(4, 1, 1, 5)), c(4, 4, 3))
PrintMatrix(sample, output.file = tmp)
```
