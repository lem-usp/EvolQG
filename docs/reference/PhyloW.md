# Calculates ancestral states of some statistic

Calculates weighted average of covariances matrices along a phylogeny,
returning a withing-group covariance matrice for each node.

## Usage

``` r
PhyloW(tree, tip.data, tip.sample.size = NULL)
```

## Arguments

- tree:

  phylogenetic tree

- tip.data:

  list of tip nodes covariance matrices (or vectors or numbers). It can
  also be a list of posterior samples, one per tip, all with the same
  number of draws and the same layout: traits x traits x draws arrays,
  as in `stanimal::fit_draws(fit)$G`, or `mcmc_sample` objects.

- tip.sample.size:

  vector of tip nodes sample sizes. If named, names must match the tip
  labels (order does not matter); if unnamed, it must be in the same
  order as `tip.data`.

## Value

list with calculated within-group matrices, using labels or numbers from
tree. If `tip.data` is a list of posterior samples, each element is a
sample in the layout and class of the input, holding the weighted
average of the tips draw by draw (draw i of a node is the average of
draw i of its descendants).

## Details

The weighted average is linear, so for samples it is computed on the
whole arrays at once and gives exactly what a loop over the draws gives.

## Note

Internal node names are taken from `tree$node.label`. If these are
missing, empty, repeated (e.g. bootstrap support values) or repeat a tip
label, they cannot identify nodes, so a warning is issued and all
internal nodes are named by their node numbers instead.

## Examples

``` r
library(ape)
data(dentus)
data(dentus.tree)
tree <- dentus.tree
mat.list <- dlply(dentus, 'species', function(x) cov(x[,1:4]))
sample.sizes <- runif(length(tree$tip.label), 15, 20)
PhyloW(tree, mat.list, sample.sizes)
#> $A
#>           humerus      ulna     femur     tibia
#> humerus 0.8564279 0.7757185 0.2162784 0.2754821
#> ulna    0.7757185 1.0863048 0.3172945 0.3577048
#> femur   0.2162784 0.3172945 1.0039593 0.7962791
#> tibia   0.2754821 0.3577048 0.7962791 1.0678113
#> 
#> $B
#>           humerus       ulna      femur     tibia
#> humerus 1.0890625 0.44145759 0.17321563 0.1971403
#> ulna    0.4414576 0.95318347 0.03739387 0.1376643
#> femur   0.1732156 0.03739387 0.92121709 0.6792800
#> tibia   0.1971403 0.13766425 0.67928003 1.0532711
#> 
#> $C
#>            humerus       ulna      femur     tibia
#> humerus 0.98569270 0.75790946 0.01627433 0.3289341
#> ulna    0.75790946 0.93666780 0.08537023 0.3363819
#> femur   0.01627433 0.08537023 1.19527238 0.1735237
#> tibia   0.32893410 0.33638186 0.17352372 0.9117107
#> 
#> $D
#>           humerus      ulna     femur     tibia
#> humerus 0.9946989 0.7761668 0.5626162 0.5584096
#> ulna    0.7761668 0.9981447 0.7903109 0.6367767
#> femur   0.5626162 0.7903109 1.1932873 0.6057237
#> tibia   0.5584096 0.6367767 0.6057237 0.9119679
#> 
#> $E
#>             humerus        ulna      femur     tibia
#> humerus  0.96983460 -0.09642127 0.02096006 0.3606990
#> ulna    -0.09642127  0.64114545 0.01036461 0.1279602
#> femur    0.02096006  0.01036461 0.91131380 0.2485472
#> tibia    0.36069899  0.12796018 0.24854724 1.0041185
#> 
#> $`9`
#>           humerus      ulna     femur     tibia
#> humerus 0.9192605 0.7759223 0.3736600 0.4040490
#> ulna    0.7759223 1.0462434 0.5322410 0.4845197
#> femur   0.3736600 0.5322410 1.0899931 0.7096876
#> tibia   0.4040490 0.4845197 0.7096876 0.9969935
#> 
#> $`8`
#>            humerus       ulna      femur     tibia
#> humerus 1.03849823 0.59625281 0.09644641 0.2616084
#> ulna    0.59625281 0.94510468 0.06086193 0.2348687
#> femur   0.09644641 0.06086193 1.05527365 0.4318849
#> tibia   0.26160838 0.23486872 0.43188487 0.9840256
#> 
#> $`7`
#>           humerus      ulna     femur     tibia
#> humerus 0.9782362 0.6870566 0.2365484 0.3335970
#> ulna    0.6870566 0.9962195 0.2990939 0.3610407
#> femur   0.2365484 0.2990939 1.0728206 0.5722846
#> tibia   0.3335970 0.3610407 0.5722846 0.9905795
#> 
#> $`6`
#>           humerus      ulna     femur     tibia
#> humerus 0.9763506 0.5112177 0.1881631 0.3396796
#> ulna    0.5112177 0.9165289 0.2342933 0.3087296
#> femur   0.1881631 0.2342933 1.0365730 0.4996270
#> tibia   0.3396796 0.3087296 0.4996270 0.9936181
#> 
#> attr(,"split_type")
#> [1] "data.frame"
#> attr(,"split_labels")
#>   species
#> 1       A
#> 2       B
#> 3       C
#> 4       D
#> 5       E
```
