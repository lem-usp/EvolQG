# Calculates the ICV of a covariance matrix.

Calculates the coefficient of variation of the eigenvalues of a
covariance matrix, a measure of integration comparable to the R^2 in
correlation matrices.

## Usage

``` r
CalcICV(cov.matrix)
```

## Arguments

- cov.matrix:

  Covariance matrix, or a posterior sample of covariance matrices (a
  traits x traits x draws array or an `mcmc_sample`). A sample returns a
  numeric vector with one ICV per draw, and the deprecation warning (and
  any warning about correlation matrices) is given once, not once per
  draw.

## Value

coefficient of variation of the eigenvalues of a covariance matrix

## Details

Warning: CalcEigenVar is strongly preferred and should probably be used
in place of this function.

## References

Shirai, Leila T, and Gabriel Marroig. 2010. "Skull Modularity in
Neotropical Marsupials and Monkeys: Size Variation and Evolutionary
Constraint and Flexibility." Journal of Experimental Zoology Part B:
Molecular and Developmental Evolution 314 B (8): 663-83.
doi:10.1002/jez.b.21367.

Porto, Arthur, Leila Teruko Shirai, Felipe Bandoni de Oliveira, and
Gabriel Marroig. 2013. "Size Variation, Growth Strategies, and the
Evolution of Modularity in the Mammalian Skull." Evolution 67 (July):
3305-22. doi:10.1111/evo.12177.

## See also

[`CalcR2`](https://diogro.github.io/evolqg/reference/CalcR2.md)

## Author

Diogo Melo

## Examples

``` r
cov.matrix <- RandomMatrix(10, 1, 1, 10)
CalcICV(cov.matrix)
#> Warning: CalcICV is deprecated. CalcEigenVar is strongly preferred and should be used instead.
#> [1] 1.794494

# a posterior sample, one value per draw
G <- array(replicate(5, RandomMatrix(4, 1, 1, 5)), c(4, 4, 5))
CalcICV(G)
#> Warning: CalcICV is deprecated. CalcEigenVar is strongly preferred and should be used instead.
#> [1] 1.2091050 0.9583761 0.8909459 1.1934904 1.2770431
```
