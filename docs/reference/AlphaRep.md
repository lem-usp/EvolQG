# Alpha repeatability

Calculates the matrix repeatability using the equation in Cheverud 1996
Quantitative genetic analysis of cranial morphology in the cotton-top
(Saguinus oedipus) and saddle-back (S. fuscicollis) tamarins. Journal of
Evolutionary Biology 9, 5-42.

## Usage

``` r
AlphaRep(cor.matrix, sample.size, method = c("cheverud", "squared", "exact"))
```

## Arguments

- cor.matrix:

  Correlation matrix

- sample.size:

  Sample size used in matrix estimation

- method:

  How the expected sampling variance of the correlations is estimated.
  One of `"cheverud"` (default), `"squared"` or `"exact"`. See Details.

## Value

Alpha repeatability for correlation matrix

## Details

The repeatability is `(var(r) - e) / var(r)`, where `r` are the
off-diagonal correlations and `e` is the variance in `r` expected from
sampling error alone with `N = sample.size`. The three methods differ in
how `e` is estimated:

- `"cheverud"`:

  `(1 - mean(r)^2) / (N - 2)`. The equation used in Cheverud (1996), and
  the default so previous results are kept.

- `"squared"`:

  `(1 - mean(r^2)) / (N - 2)`. Averages the squared correlations instead
  of squaring the average correlation, which does not cancel out
  correlations of different signs.

- `"exact"`:

  `mean((1 - r^2)^2) / (N - 1)`. Averages the usual large-sample
  sampling variance of a correlation coefficient,
  `(1 - r^2)^2 / (N - 1)`, over all correlations.

## References

Cheverud 1996 Quantitative genetic analysis of cranial morphology in the
cotton-top (Saguinus oedipus) and saddle-back (S. fuscicollis) tamarins.
Journal of Evolutionary Biology 9, 5-42.

## See also

[`MonteCarloStat`](https://diogro.github.io/evolqg/reference/MonteCarloStat.md),
[`BootstrapRep`](https://diogro.github.io/evolqg/reference/BootstrapRep.md)

## Author

Diogo Melo, Guilherme Garcia

## Examples

``` r
#For single matrices
cor.matrix <- RandomMatrix(10)
AlphaRep(cor.matrix, 10)
#> [1] 0.6607175
AlphaRep(cor.matrix, 100)
#> [1] 0.9723035
AlphaRep(cor.matrix, 100, method = "exact")
#> [1] 0.9868673

#For many matrices
mat.list <- RandomMatrix(10, 100)
sample.sizes <- floor(runif(100, 20, 50))
unlist(Map(AlphaRep, mat.list, sample.sizes))
#>   [1] 0.8746416 0.8348230 0.8094143 0.8917118 0.9325635 0.9140642 0.8578568
#>   [8] 0.9084698 0.8075664 0.8620411 0.8978988 0.7790775 0.9002886 0.9116063
#>  [15] 0.8729924 0.8550546 0.8624616 0.8738766 0.9061519 0.8933285 0.9385176
#>  [22] 0.8904246 0.7160834 0.7908410 0.8804415 0.8559173 0.9330191 0.7912050
#>  [29] 0.9100352 0.8502979 0.8685897 0.8940756 0.8596859 0.9349242 0.8697729
#>  [36] 0.8893301 0.9240187 0.9159675 0.9095297 0.8818242 0.8460302 0.7740390
#>  [43] 0.8886739 0.6809017 0.8330657 0.8584055 0.7597965 0.8723587 0.8942629
#>  [50] 0.7722693 0.8808089 0.8941143 0.8653087 0.8724018 0.9101683 0.7832137
#>  [57] 0.8212096 0.8954809 0.8645810 0.8450167 0.8782243 0.8630722 0.6660426
#>  [64] 0.9291018 0.8638466 0.8575170 0.8818884 0.8521833 0.8471928 0.8701918
#>  [71] 0.8615838 0.8965135 0.7789737 0.9132511 0.8925141 0.8857684 0.8319400
#>  [78] 0.9409179 0.8950141 0.8366318 0.9114123 0.8270326 0.8767154 0.8533707
#>  [85] 0.8787993 0.9451354 0.9060195 0.9337581 0.9182085 0.8652584 0.7700697
#>  [92] 0.8360504 0.7343603 0.8518392 0.9287159 0.9232270 0.9009354 0.9006585
#>  [99] 0.9024369 0.7636544
```
