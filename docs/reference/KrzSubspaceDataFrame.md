# Extract confidence intervals from KrzSubspaceBootstrap

Returns the HPD intervals and their midpoints from the object produced
by the KrzSubspaceBootstrap() function. Mainly used for ploting using
PlotKrzSubspace. See example in the KrzSubspaceBootstrap function.

## Usage

``` r
KrzSubspaceDataFrame(x, n = ncol(observed), prob = 0.95)
```

## Arguments

- x:

  output from KrzSubspaceBootstrap function.

- n:

  number of eigenvalues to use

- prob:

  Posterior probability interval. Default is 95%.

## Value

Data frame with the posterior HPD interval (`lower`, `upper`) for the
eigenvalues of the H matrix in the KrzSubspace comparison, for the
observed and random (null) distributions. The `mean` column is the
midpoint of the HPD interval, not the posterior mean.

## See also

[`KrzSubspaceBootstrap`](https://diogro.github.io/evolqg/reference/KrzSubspaceBootstrap.md),
[`PlotKrzSubspace`](https://diogro.github.io/evolqg/reference/PlotKrzSubspace.md)
