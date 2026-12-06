# Create binary hypothesis

Takes a vetor describing a trait partition and returns a binary matrix
of the partitions where each line represents a trait and each column a
module. In the output matrix, if modularity.hypot\[i,j\] == 1, trait i
is in module j.

## Usage

``` r
Partition2HypotMatrix(x)
```

## Arguments

- x:

  vector of trait partition. Each partition receive the same symbol.

## Value

Matrix of hypothesis. Each line represents a trait and each column a
module. if modularity.hypot\[i,j\] == 1, trait i is in module j.

## Examples

``` r
x = sample(c(1, 2, 3), 10, replace = TRUE)
Partition2HypotMatrix(x) 
#>       [,1] [,2]
#>  [1,]    1    0
#>  [2,]    0    1
#>  [3,]    1    0
#>  [4,]    1    0
#>  [5,]    0    1
#>  [6,]    0    1
#>  [7,]    1    0
#>  [8,]    0    1
#>  [9,]    0    1
#> [10,]    1    0
```
