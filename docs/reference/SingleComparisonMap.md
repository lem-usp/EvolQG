# Generic Single Comparison Map functions for creating parallel list methods Internal functions for making efficient comparisons.

Generic Single Comparison Map functions for creating parallel list
methods Internal functions for making efficient comparisons.

## Usage

``` r
SingleComparisonMap(
  matrix.list,
  y.mat,
  MatrixCompFunc,
  ...,
  parallel = FALSE,
  check.dim = TRUE
)
```

## Arguments

- matrix.list:

  list of matrices being compared

- y.mat:

  single matrix being compared to list

- MatrixCompFunc:

  Function used to compare pair of matrices, must output a vector:
  comparisons and probabilities

- ...:

  Additional arguments to MatrixCompFunc

- parallel:

  if TRUE computations are done in parallel. Some foreach back-end must
  be registered, like doParallel or doMC.

- check.dim:

  if TRUE (default) check that every matrix in the list has the same
  dimensions as y.mat.

## Value

Data frame with one row per matrix in the list, and a `.id` column if
the list is named.

## See also

[`MantelCor`](https://diogro.github.io/evolqg/reference/MantelCor.md),
[`KrzCor`](https://diogro.github.io/evolqg/reference/KrzCor.md),[`RandomSkewers`](https://diogro.github.io/evolqg/reference/RandomSkewers.md)

## Author

Diogo Melo
