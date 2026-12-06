# Comparison of two posterior samples of matrices

The comparison functions
([`KrzCor`](https://diogro.github.io/evolqg/reference/KrzCor.md),
[`PCAsimilarity`](https://diogro.github.io/evolqg/reference/PCAsimilarity.md),
[`RandomSkewers`](https://diogro.github.io/evolqg/reference/RandomSkewers.md),
[`MatrixCor`](https://diogro.github.io/evolqg/reference/MantelCor.md),
[`MantelCor`](https://diogro.github.io/evolqg/reference/MantelCor.md),
[`KrzProjection`](https://diogro.github.io/evolqg/reference/KrzProjection.md),
[`RiemannDist`](https://diogro.github.io/evolqg/reference/RiemannDist.md),
[`OverlapDist`](https://diogro.github.io/evolqg/reference/OverlapDist.md)
and
[`MatrixDistance`](https://diogro.github.io/evolqg/reference/MatrixDistance.md))
return an object of class `posterior_comparison` when both arguments are
posterior samples of matrices.

## Usage

``` r
# S3 method for class 'posterior_comparison'
summary(object, probs = c(0.025, 0.975), ...)

# S3 method for class 'posterior_comparison'
print(x, digits = 3, ...)

# S3 method for class 'posterior_comparison'
x[i]
```

## Arguments

- probs:

  the two probabilities of the interval

- ...:

  ignored

- x, object:

  a `posterior_comparison` object

- digits:

  number of digits to print

- i:

  elements to extract

## Value

`summary` returns a matrix with the rows `between`, `within.x`,
`within.y` and `difference`. Subsetting returns a plain numeric vector,
without the baseline.

## Details

The object is a numeric vector with one value per draw: the comparison
of draw i of the first sample with draw i of the second. It can be used
as any numeric vector (`mean`, `quantile`, `hist`).

Each draw of a posterior carries estimation error, so the similarity
between two draws is lower than the similarity between the matrices they
estimate, and a distance is larger. Two samples of the same posterior do
not give a similarity of 1 or a distance of 0. The object therefore also
holds a baseline in the attributes `within.x` and `within.y`: the same
comparison between each sample and its own draws in another order (draw
i against draw i + n/2). These are the values expected when the two
matrices are the same.

`summary` gives the mean, median and 95% interval of the between-sample
values, of the two baselines and of their difference, which for every
draw is the between-sample value minus the mean of the two within-sample
values. A difference whose interval excludes zero shows that the two
matrices differ by more than the uncertainty in each of them. The
attribute `prob` of the summary is the proportion of draws in which the
two samples are less alike than each is to itself (a difference below
zero for a similarity, above zero for a distance).

Use `baseline = FALSE` in the comparison function to skip the baseline,
which takes two more comparisons per draw, and get a plain numeric
vector.

## Examples

``` r
x <- array(replicate(40, RandomMatrix(6, 1, 1, 5)), c(6, 6, 40))
y <- array(replicate(40, RandomMatrix(6, 1, 1, 5)), c(6, 6, 40))
krz <- KrzCor(x, y)
krz
#> KrzCor between two posterior samples, 40 draws
#>              mean median   2.5% 97.5%
#> between     0.306  0.251  0.012 0.640
#> within.x    0.391  0.392  0.127 0.827
#> within.y    0.306  0.305  0.064 0.559
#> difference -0.042 -0.092 -0.448 0.356
#> within: each sample against its own draws in another order, the values expected
#> when the two matrices are the same. difference: between minus the mean of the two.
#> Proportion of draws with a lower similarity between than within: 0.65
summary(krz)
#>                   mean      median        2.5%     97.5%
#> between     0.30622331  0.25116471  0.01179028 0.6400156
#> within.x    0.39120300  0.39152227  0.12711647 0.8274205
#> within.y    0.30576957  0.30471826  0.06433541 0.5593994
#> difference -0.04226298 -0.09173447 -0.44845711 0.3564126
#> attr(,"prob")
#> [1] 0.65
#> attr(,"type")
#> [1] "similarity"
mean(krz)
#> [1] 0.3062233
KrzCor(x, y, baseline = FALSE)[1:5]
#> [1] 0.271119552 0.004732146 0.396412203 0.191032709 0.116576106
```
