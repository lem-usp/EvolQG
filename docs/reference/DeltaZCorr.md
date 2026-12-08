# Compare matrices via the correlation between response vectors

Compares the expected response to selection for two matrices for a
specific set of selection gradients (not random gradients like in the
RandomSkewers method)

## Usage

``` r
DeltaZCorr(cov.x, cov.y, skewers, ...)

# Default S3 method
DeltaZCorr(cov.x, cov.y, skewers, ...)

# S3 method for class 'list'
DeltaZCorr(cov.x, cov.y = NULL, skewers, parallel = FALSE, ...)
```

## Arguments

- cov.x:

  Single covariance matrix or list of covariance matrices. If single
  matrix is supplied, it is compared to cov.y. If list is supplied and
  no cov.y is supplied, all matrices are compared. If cov.y is supplied,
  all matrices in list are compared to it.

- cov.y:

  First argument is compared to cov.y. Optional if cov.x is a list.

- skewers:

  matrix of column vectors to be used as gradients (k columns). A single
  vector is treated as a matrix with one column. Must have as many rows
  as the matrices have traits.

- ...:

  additional arguments passed to other methods.

- parallel:

  if TRUE computations are done in parallel. Some foreach back-end must
  be registered, like doParallel or doMC.

## Value

For two matrices, a vector with the correlation between the expected
responses of the two matrices for each supplied vector, named with the
column names of `skewers`.

For a list and a single matrix `cov.y`, a data.frame with one row per
matrix in the list (and a `.id` column if the list is named) and one
column per skewer.

For a list only (all pairwise comparisons): with one skewer, a list with
the matrices `correlations` and `probabilities`, as in the other
comparison methods (the probabilities are not defined for this method
and are `NA`). With more than one skewer, an array of dimensions n x n x
k, with dimnames (matrix names, matrix names, skewer names), where the
correlation between matrices i and j (j \> i) for each skewer is in
`[j, i, ]`; the diagonal and upper triangle are 0.

Posterior samples (a traits x traits x draws array from
[`stanimal::fit_draws()`](https://diogro.github.io/stanimal/reference/fit_draws.html),
or an `mcmc_sample`) are compared draw by draw. Two samples are paired
draw by draw and need the same number of draws, a sample and a single
matrix reuse the matrix for every draw. With one skewer the result is a
numeric vector with one correlation per draw, with several it is a draws
x skewers matrix. The skewers are supplied by the user, so every draw is
compared with the same ones.

A plain list of samples (one per population, same number of draws) is
passed to the list method once per draw. The result is a list with one
element per draw, each element being what the list method returns for
that draw.

## References

Cheverud, J. M., and Marroig, G. (2007). Comparing covariance matrices:
Random skewers method compared to the common principal components model.
Genetics and Molecular Biology, 30, 461-469.

## See also

[`KrzCor`](https://diogro.github.io/evolqg/reference/KrzCor.md),[`MantelCor`](https://diogro.github.io/evolqg/reference/MantelCor.md),[`RandomSkewers`](https://diogro.github.io/evolqg/reference/RandomSkewers.md)

## Author

Diogo Melo, Guilherme Garcia

## Examples

``` r
x <- RandomMatrix(10, 1, 1, 10)
y <- RandomMatrix(10, 1, 1, 10)

n_skewers = 10
skewers = matrix(rnorm(10*n_skewers), 10, n_skewers)
DeltaZCorr(x, y, skewers)
#>  [1]  0.694710083 -0.214423097  0.688028532 -0.011840592  0.458753073
#>  [6] -0.031769944  0.725897534  0.730096562 -0.005781376  0.798577354

# all pairs in a list, one 10 x 10 matrix of correlations per skewer
DeltaZCorr(list(x, y, RandomMatrix(10)), skewers = skewers)
#> , , V1
#> 
#>           1         2 3
#> 1 0.0000000 0.0000000 0
#> 2 0.6947101 0.0000000 0
#> 3 0.4227217 0.2626208 0
#> 
#> , , V2
#> 
#>            1         2 3
#> 1  0.0000000 0.0000000 0
#> 2 -0.2144231 0.0000000 0
#> 3  0.0796308 0.1366015 0
#> 
#> , , V3
#> 
#>            1          2 3
#> 1  0.0000000 0.00000000 0
#> 2  0.6880285 0.00000000 0
#> 3 -0.1175710 0.06544644 0
#> 
#> , , V4
#> 
#>             1         2 3
#> 1  0.00000000 0.0000000 0
#> 2 -0.01184059 0.0000000 0
#> 3  0.35136516 0.3391323 0
#> 
#> , , V5
#> 
#>           1         2 3
#> 1 0.0000000 0.0000000 0
#> 2 0.4587531 0.0000000 0
#> 3 0.2370502 0.1856636 0
#> 
#> , , V6
#> 
#>             1         2 3
#> 1  0.00000000 0.0000000 0
#> 2 -0.03176994 0.0000000 0
#> 3  0.10063643 0.4048455 0
#> 
#> , , V7
#> 
#>           1         2 3
#> 1 0.0000000 0.0000000 0
#> 2 0.7258975 0.0000000 0
#> 3 0.2193399 0.2049261 0
#> 
#> , , V8
#> 
#>           1         2 3
#> 1 0.0000000 0.0000000 0
#> 2 0.7300966 0.0000000 0
#> 3 0.2466701 0.3125094 0
#> 
#> , , V9
#> 
#>              1         2 3
#> 1  0.000000000 0.0000000 0
#> 2 -0.005781376 0.0000000 0
#> 3  0.170016709 0.2419934 0
#> 
#> , , V10
#> 
#>           1         2 3
#> 1 0.0000000 0.0000000 0
#> 2 0.7985774 0.0000000 0
#> 3 0.3237326 0.1696091 0
#> 

# posterior samples: traits x traits x draws arrays, as from stanimal::fit_draws(fit)$G
sims <- array(replicate(20, RandomMatrix(10, 1, 1, 10)), c(10, 10, 20))
sims2 <- array(replicate(20, RandomMatrix(10, 1, 1, 10)), c(10, 10, 20))
DeltaZCorr(sims, sims2, skewers)     # draws x skewers
#>              [,1]        [,2]        [,3]        [,4]       [,5]        [,6]
#>  [1,]  0.56136879  0.59029606  0.35626022  0.39728656  0.5432371  0.45999330
#>  [2,]  0.65669349  0.59271167  0.27335813  0.43193869  0.5867801  0.49452402
#>  [3,]  0.46559173  0.39519888  0.45838219 -0.04262475  0.7146286 -0.16320701
#>  [4,]  0.27311862 -0.02934424  0.10236134  0.51876803  0.5587649  0.38766119
#>  [5,]  0.65908577  0.82830114  0.47179777  0.91606255  0.3496704  0.82478297
#>  [6,] -0.06019751  0.53143981  0.72753160  0.41399113  0.6944634  0.61052371
#>  [7,]  0.82254402  0.38894585  0.09631005  0.53871407  0.3330054  0.43189490
#>  [8,] -0.18688152  0.17893957  0.11511200  0.70301943  0.4184483  0.40862168
#>  [9,]  0.27167702  0.43980266  0.81168111  0.67760191  0.4909365 -0.11810527
#> [10,]  0.27498055  0.71575394  0.55065083  0.46973230  0.3306258  0.65999097
#> [11,]  0.36603455  0.25489681  0.34629109  0.37018608 -0.3589256  0.18693308
#> [12,]  0.21877814  0.37627272  0.28076458  0.40569013  0.4260070  0.50380579
#> [13,]  0.14300475  0.61559073  0.32214692  0.11673086  0.2007996  0.26518773
#> [14,]  0.67552900  0.24850342  0.31218263  0.16116711  0.3890721  0.24342814
#> [15,] -0.23403177  0.34605583  0.34039658  0.40453406 -0.1157428  0.38060831
#> [16,]  0.30869793  0.42097454  0.54010233  0.21722563  0.2316210  0.38808964
#> [17,]  0.16500038  0.27626100  0.48050342  0.17978619  0.4452017  0.26599015
#> [18,]  0.23882814  0.02835280  0.27986089  0.04376248  0.2165857  0.09995731
#> [19,] -0.14501060  0.35082202 -0.31358545  0.33968686  0.4530238 -0.17589601
#> [20,]  0.68775040  0.26105213  0.38947477  0.53135014  0.3703242  0.61793021
#>              [,7]        [,8]         [,9]       [,10]
#>  [1,]  0.05242409  0.45985121  0.554721400  0.51906693
#>  [2,]  0.38546017  0.62502036  0.003921643  0.64065386
#>  [3,]  0.31491448  0.55478996  0.646870778  0.63905675
#>  [4,]  0.08161258  0.10530520  0.002303882  0.28326697
#>  [5,]  0.44427792  0.66590563  0.789286225  0.94372765
#>  [6,]  0.56835357  0.84600938  0.516278214  0.06796474
#>  [7,]  0.38801774  0.70956482  0.306571150  0.34123987
#>  [8,]  0.38554078  0.11828109  0.700024184  0.65538982
#>  [9,]  0.62600309  0.12935471  0.220084046  0.21798663
#> [10,]  0.10374389  0.17368520  0.436247088  0.63757536
#> [11,]  0.51873341  0.08370114  0.555490292 -0.12197395
#> [12,]  0.37954928  0.31082619  0.314058923  0.43326671
#> [13,]  0.63483223  0.61454610  0.236737082  0.33779457
#> [14,]  0.34248492  0.70835864  0.414843722  0.66787864
#> [15,]  0.01428955 -0.16266719 -0.154281654  0.04815351
#> [16,]  0.09202502  0.40760153  0.507321864  0.35734646
#> [17,]  0.10427736  0.26443615  0.632511522  0.25156957
#> [18,]  0.24110343  0.30580588  0.061096855 -0.26973061
#> [19,] -0.23837204 -0.16295249  0.176335741  0.20057892
#> [20,]  0.55284142  0.34430033  0.137193697  0.40393416
DeltaZCorr(sims, y, skewers[, 1])    # one value per draw
#>  [1] 0.43466304 0.33520514 0.58376987 0.66215397 0.62905574 0.43220098
#>  [7] 0.18076237 0.09703871 0.23519882 0.18989129 0.22445578 0.42430345
#> [13] 0.76249393 0.61552157 0.05525963 0.45421842 0.44105434 0.67719252
#> [19] 0.52447759 0.21587509
```
