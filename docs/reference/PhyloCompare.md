# Compares sister groups

Calculates the comparison of some statistic between sister groups along
a phylogeny

## Usage

``` r
PhyloCompare(tree, node.data, ComparisonFunc = PCAsimilarity, ...)
```

## Arguments

- tree:

  phylogenetic tree

- node.data:

  list of node data. It can also be a list of posterior samples, one per
  node (for example the output of
  [`PhyloW`](https://diogro.github.io/evolqg/reference/PhyloW.md) on a
  list of samples), all with the same number of draws and layout (traits
  x traits x draws arrays or `mcmc_sample` objects).

- ComparisonFunc:

  comparison function, default is PCAsimilarity

- ...:

  Additional arguments passed to ComparisonFunc

## Value

list with a data.frame of calculated comparisons for each node, using
labels or numbers from tree; and a list of comparisons for plotting
using phytools (see examples)

If `node.data` is a list of samples, a list with one element per draw,
each the result described above for the matrices of that draw.
`ComparisonFunc` is applied to single matrices, draw i of one node
against draw i of its sister, so it does not need to support samples.
Warnings raised by `ComparisonFunc` in the draws are collapsed into one.

## Note

Phylogeny must be fully resolved (binary); an error is raised otherwise.
`node.data` must be named by node, as returned by
[`PhyloW`](https://diogro.github.io/evolqg/reference/PhyloW.md); nodes
are looked up by name, not by position.

## Author

Diogo Melo

## Examples

``` r
library(ape)
data(bird.orders)
tree <- bird.orders
mat.list <- RandomMatrix(5, length(tree$tip.label))
names(mat.list) <- tree$tip.label
sample.sizes <- runif(length(tree$tip.label), 15, 20)
phylo.state <- PhyloW(tree, mat.list, sample.sizes)

phylo.comparisons <- PhyloCompare(tree, phylo.state)

# plotting results on a phylogeny:
if (FALSE) { # \dontrun{
library(phytools)
plotBranchbyTrait(tree, phylo.comparisons[[2]])
} # }
```
