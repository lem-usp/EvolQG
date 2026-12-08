# Parametric per trait repeatabilities

Estimates the variance in the sample not due to measurement error

## Usage

``` r
CalcRepeatability(ID, ind.data)
```

## Arguments

- ID:

  identity of individuals

- ind.data:

  individual measurements (matrix, data.frame or a vector for a single
  trait)

## Value

vector of repeatabilities

## Note

Requires at least two observations per individual. The among-individual
variance is computed with the coefficient n0 of Lessells and Boag
(1987), so unbalanced designs (different numbers of measurements per
individual) are handled. For exactly two measurements per individual n0
is 2.

## References

Lessels, C. M., and Boag, P. T. (1987). Unrepeatable repeatabilities: a
common mistake. The Auk, 2(January), 116-121.

## Author

Guilherme Garcia

## Examples

``` r
num.ind = length(iris[,1])
ID = rep(1:num.ind, 2)
ind.data = rbind(iris[,1:4], iris[,1:4]+array(rnorm(num.ind*4, 0, 0.1), dim(iris[,1:4])))
CalcRepeatability(ID, ind.data)
#> Sepal.Length  Sepal.Width Petal.Length  Petal.Width 
#>    0.9923180    0.9730116    0.9984014    0.9919890 
```
