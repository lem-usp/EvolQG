# Creates binary correlation matrices

Takes a binary vector or column matrix and generates list of binary
correlation matrices representing the partition in the vectors.

## Usage

``` r
CreateHypotMatrix(modularity.hypot)
```

## Arguments

- modularity.hypot:

  Matrix of hypothesis. Each line represents a trait and each column a
  module. if modularity.hypot\[i,j\] == 1, trait i is in module j.

## Value

binary matrix or list of binary matrices. If a matrix is passed, all the
vectors are combined in the last binary matrix (total hypothesis of full
integration hypothesis).

## Examples

``` r
rand.hypots <- matrix(sample(c(1, 0), 30, replace=TRUE), 10, 3)
CreateHypotMatrix(rand.hypots) 
#> $`1`
#>       [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10]
#>  [1,]    1    1    0    1    1    0    0    0    0     0
#>  [2,]    1    1    0    1    1    0    0    0    0     0
#>  [3,]    0    0    0    0    0    0    0    0    0     0
#>  [4,]    1    1    0    1    1    0    0    0    0     0
#>  [5,]    1    1    0    1    1    0    0    0    0     0
#>  [6,]    0    0    0    0    0    0    0    0    0     0
#>  [7,]    0    0    0    0    0    0    0    0    0     0
#>  [8,]    0    0    0    0    0    0    0    0    0     0
#>  [9,]    0    0    0    0    0    0    0    0    0     0
#> [10,]    0    0    0    0    0    0    0    0    0     0
#> 
#> $`2`
#>       [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10]
#>  [1,]    1    0    1    0    0    0    0    1    0     1
#>  [2,]    0    0    0    0    0    0    0    0    0     0
#>  [3,]    1    0    1    0    0    0    0    1    0     1
#>  [4,]    0    0    0    0    0    0    0    0    0     0
#>  [5,]    0    0    0    0    0    0    0    0    0     0
#>  [6,]    0    0    0    0    0    0    0    0    0     0
#>  [7,]    0    0    0    0    0    0    0    0    0     0
#>  [8,]    1    0    1    0    0    0    0    1    0     1
#>  [9,]    0    0    0    0    0    0    0    0    0     0
#> [10,]    1    0    1    0    0    0    0    1    0     1
#> 
#> $`3`
#>       [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10]
#>  [1,]    1    0    0    1    1    1    0    1    0     0
#>  [2,]    0    0    0    0    0    0    0    0    0     0
#>  [3,]    0    0    0    0    0    0    0    0    0     0
#>  [4,]    1    0    0    1    1    1    0    1    0     0
#>  [5,]    1    0    0    1    1    1    0    1    0     0
#>  [6,]    1    0    0    1    1    1    0    1    0     0
#>  [7,]    0    0    0    0    0    0    0    0    0     0
#>  [8,]    1    0    0    1    1    1    0    1    0     0
#>  [9,]    0    0    0    0    0    0    0    0    0     0
#> [10,]    0    0    0    0    0    0    0    0    0     0
#> 
#> [[4]]
#>       [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10]
#>  [1,]    1    1    1    1    1    1    0    1    0     1
#>  [2,]    1    1    0    1    1    0    0    0    0     0
#>  [3,]    1    0    1    0    0    0    0    1    0     1
#>  [4,]    1    1    0    1    1    1    0    1    0     0
#>  [5,]    1    1    0    1    1    1    0    1    0     0
#>  [6,]    1    0    0    1    1    1    0    1    0     0
#>  [7,]    0    0    0    0    0    0    0    0    0     0
#>  [8,]    1    0    1    1    1    1    0    1    0     1
#>  [9,]    0    0    0    0    0    0    0    0    0     0
#> [10,]    1    0    1    0    0    0    0    1    0     1
#> 
```
