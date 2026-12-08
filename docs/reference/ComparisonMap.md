# Generic Comparison Map functions for creating parallel list methods Internal functions for making eficient comparisons.

Generic Comparison Map functions for creating parallel list methods
Internal functions for making eficient comparisons.

## Usage

``` r
ComparisonMap(
  matrix.list,
  MatrixCompFunc,
  ...,
  repeat.vector = NULL,
  parallel = FALSE
)
```

## Arguments

- matrix.list:

  list of matrices being compared

- MatrixCompFunc:

  Function used to compare pair of matrices, must output a vector:
  comparisons and probabilities

- ...:

  Aditional arguments to MatrixCompFunc

- repeat.vector:

  Vector of repeatabilities for correlation correction.

- parallel:

  if TRUE computations are done in parallel. Some foreach backend must
  be registered, like doParallel or doMC.

## Value

Matrix of comparisons, matrix of probabilities.

## Details

Unnamed lists get the names 1, 2, ...; empty names are filled with their
position and duplicated names are made unique with
[`make.unique`](https://rdrr.io/r/base/make.unique.html). A list with a
single matrix returns 1x1 matrices.

## See also

[`MantelCor`](https://diogro.github.io/evolqg/reference/MantelCor.md),
[`KrzCor`](https://diogro.github.io/evolqg/reference/KrzCor.md),[`RandomSkewers`](https://diogro.github.io/evolqg/reference/RandomSkewers.md)

## Author

Diogo Melo
