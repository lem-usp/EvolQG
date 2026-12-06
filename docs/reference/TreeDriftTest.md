# Drift test along phylogeny

Performs a regression drift test along a phylogeny using DriftTest
function.

## Usage

``` r
TreeDriftTest(
  tree,
  mean.list,
  cov.matrix.list,
  sample.sizes = NULL,
  plot = TRUE
)
```

## Arguments

- tree:

  phylogenetic tree

- mean.list:

  list of tip node means. Names must match tip node labels.

- cov.matrix.list:

  list of tip node covariance matrices. Names must match tip node
  labels. It can also be a list of posterior samples of the tip
  matrices, one per tip, all with the same number of draws and layout
  (traits x traits x draws arrays or `mcmc_sample` objects). The
  ancestral matrices are then computed per draw with
  [`PhyloW`](https://diogro.github.io/evolqg/reference/PhyloW.md).

- sample.sizes:

  vector of tip nodes sample sizes

- plot:

  Logical. If FALSE the per-node plots are not built (their `plot`
  element is NULL), which is much faster. Default is TRUE.

## Value

A list of regression drift tests performed in nodes with at least 4
descendant tips, named by node label (or node number when the tree has
no usable node labels). For a list of posterior samples each element is
the posterior result of
[`DriftTest`](https://diogro.github.io/evolqg/reference/DriftTest.md)
for that node (`coefficients`, `drift_rejected`, `results`, `n_failed`),
with no plots (`plot` is ignored). Warnings from all nodes and draws are
collapsed into one.

## See also

DriftTest PlotTreeDriftTest

## Author

Diogo Melo

## Examples

``` r
library(ape)
data(bird.orders)

tree <- bird.orders
mean.list <- llply(tree$tip.label, function(x) rnorm(5))
names(mean.list) <- tree$tip.label
cov.matrix.list <- RandomMatrix(5, length(tree$tip.label))
names(cov.matrix.list) <- tree$tip.label
sample.sizes <- runif(length(tree$tip.label), 15, 20)

test.list <- TreeDriftTest(tree, mean.list, cov.matrix.list, sample.sizes)

#Ancestral node plot:
test.list[[length(test.list)]]$plot
```
