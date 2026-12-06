# Defunct functions in evolqg

These functions have been removed from evolqg and now signal an error
when called.

## Usage

``` r
LModularity(...)
```

## Arguments

- ...:

  ignored.

## Value

No return value; always signals an error.

## Details

`LModularity` was removed in evolqg 1.0. Modularity maximisation is
unreliable as a way of finding trait modules (see
<https://skewed.de/tiago/blog/modularity-harmful>). Use
[`igraph::cluster_optimal`](https://r.igraph.org/reference/cluster_optimal.html)
directly if you need it, or test explicit hypotheses with
[`TestModularity`](https://diogro.github.io/evolqg/reference/TestModularity.md)
or [`MINT`](https://diogro.github.io/evolqg/reference/MINT.md).

## See also

[`TestModularity`](https://diogro.github.io/evolqg/reference/TestModularity.md),
[`MINT`](https://diogro.github.io/evolqg/reference/MINT.md),
[`Defunct`](https://rdrr.io/r/base/Defunct.html)
