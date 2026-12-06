# Local Shape Variables

Calculates the local shape variables of a set of landmarks using the
sequence: - TPS transform between all shapes and the mean shape -
Jacobian of the TPS transforms at the centroid of rows of the landmarks
in the tesselation argument - Take the log determinant of the
jacobians - Mean center the log determinants (equivalent to centering
the jacobians on their Karcher mean)

## Usage

``` r
LocalShapeVariables(
  gpa = NULL,
  cs = NULL,
  landmarks = NULL,
  tesselation,
  run_parallel = FALSE,
  verbose = TRUE
)
```

## Arguments

- gpa:

  Procustes aligned landmarks.

- cs:

  Centoid sizes

- landmarks:

  unaligned landmarks. Ignored if gpa is passed. If both gpa and cs are
  NULL, a generalized Procrustes analysis is run on the landmarks
  (requires the Morpho package).

- tesselation:

  matrix of rows of the landmarks. The centroid of each row is used to
  mark the position of the jacobians

- run_parallel:

  Logical. If computation should be paralleled. Use with caution, can
  make things worse. Requires that at parallel back-end like doParallel
  be registered

- verbose:

  Logical. If TRUE, progress messages are shown.

## Value

List with TPS functions, jacobian matrices, local shape variables, mean
shape, centroid sizes and individual IDs

## Author

Guilherme Garcia

Diogo Melo
