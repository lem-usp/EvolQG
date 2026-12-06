# Normalize and Norm

Norm returns the euclidian norm of a vector, Normalize returns a vector
with unit norm.

## Usage

``` r
Normalize(x)

Norm(x)
```

## Arguments

- x:

  Numeric vector

## Value

Normalized vector or inpout vector norm.

## Author

Diogo Melo, Guilherme Garcia

## Examples

``` r
x <- rnorm(10)
n.x <- Normalize(x)
Norm(x)
#> [1] 2.75383
Norm(n.x)
#> [1] 1
```
