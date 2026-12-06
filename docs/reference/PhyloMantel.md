# Mantel test with phylogenetic permutations

Performs a matrix correlation with significance given by a phylogenetic
Mantel Test. Pairs of rows and columns are permuted with probability
proportional to their phylogenetic distance.

## Usage

``` r
PhyloMantel(
  tree,
  matrix.1,
  matrix.2,
  ...,
  permutations = 1000,
  ComparisonFunc = function(x, y) cor(x[lower.tri(x)], y[lower.tri(y)]),
  k = 1
)
```

## Arguments

- tree:

  phylogenetic tree. Tip labels must match row and column names of the
  input matrices; matrices are reordered to match `tree$tip.label`.

- matrix.1:

  pair-wise comparison/distance matrix

- matrix.2:

  pair-wise comparison/distance matrix

- ...:

  additional parameters, currently ignored

- permutations:

  Number of permutations used in significance calculation

- ComparisonFunc:

  comparison function taking two matrices, used for both the observed
  value and the permutations. Default is the correlation between the
  lower triangles.

- k:

  determines the influence of the phylogeny. 1 is strong influence, and
  larger values converge to a traditional mantel test.

## Value

returns a vector with the comparison value and the proportion of
permutations with a comparison at least as large as the observed one,
computed as (number of permuted values \>= observed + 1)/(permutations +
1).

## Note

Triangular input (e.g. the output of `MatrixCor` on a list) is
symmetrised before permuting.

This method should only be used when there is no option other than
representing data as pair-wise. It suffers from low power, and
alternatives should be used when available.

## References

Harmon, L. J., & Glor, R. E. (2010). Poor statistical performance of the
Mantel test in phylogenetic comparative analyses. Evolution, 64(7),
2173-2178.

Lapointe, F. J., & Garland, Jr, T. (2001). A generalized permutation
model for the analysis of cross-species data. Journal of Classification,
18(1), 109-127.

## Author

Diogo Melo, adapted from Harmon & Glor 2010

## Examples

``` r
data(dentus)
data(dentus.tree)
tree = dentus.tree
cor.matrices = dlply(dentus, .(species), function(x) cor(x[-5]))
comparisons = MatrixCor(cor.matrices)

sp.means = dlply(dentus, .(species), function(x) colMeans(x[-5]))
mh.dist = MultiMahalanobis(means = sp.means, cov.matrix = PhyloW(dentus.tree, cor.matrices)$'6')
PhyloMantel(dentus.tree, comparisons, mh.dist, k = 10000, permutations = 100)
#>         rho Probability 
#>  0.48913379  0.08910891 

#similar to MantelCor for large k:
if (FALSE) { # \dontrun{
PhyloMantel(dentus.tree, comparisons, mh.dist, k = 10000)
MantelCor(comparisons, mh.dist)
} # }
```
