# Corrected integration value

Calculates the Young correction for integration, using bootstrap
resampling Warning: CalcEigenVar is strongly preferred and should
probably be used in place of this function..

## Usage

``` r
CalcR2CvCorrected(ind.data, ...)

# Default S3 method
CalcR2CvCorrected(
  ind.data,
  cv.level = 0.06,
  iterations = 1000,
  parallel = FALSE,
  ...
)

# S3 method for class 'lm'
CalcR2CvCorrected(
  ind.data,
  cv.level = 0.06,
  iterations = 1000,
  parallel = FALSE,
  ...
)
```

## Arguments

- ind.data:

  Matrix of individual measurments, or adjusted linear model

- ...:

  additional arguments passed to other methods

- cv.level:

  Coefficient of variation level chosen for integration index adjustment
  in linear model. Defaults to 0.06.

- iterations:

  Number of resamples to take

- parallel:

  if TRUE computations are done in parallel. Some foreach backend must
  be registered, like doParallel or doMC.

## Value

List with adjusted integration indexes, fitted models and simulated
distributions of integration indexes and mean coefficient of variation.

## Details

For linear models with more than one predictor, individuals are grouped
by the combination (interaction) of all the factors in the model.
Resamples in which some group has a single individual are drawn again
(up to 100 times in a row).

## References

Young, N. M., Wagner, G. P., and Hallgrimsson, B. (2010). Development
and the evolvability of human limbs. Proceedings of the National Academy
of Sciences of the United States of America, 107(8), 3400-5.
doi:10.1073/pnas.0911856107

## See also

[`MeanMatrixStatistics`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md),
[`CalcR2`](https://diogro.github.io/evolqg/reference/CalcR2.md)

## Author

Diogo Melo, Guilherme Garcia

## Examples

``` r
integration.dist = CalcR2CvCorrected(iris[,1:4], iterations = 100)

#adjusted values
integration.dist[[1]]
#>        r2  eVals_cv 
#> 0.3189117 1.6376938 

if (FALSE) { # \dontrun{
#ploting models
library(ggplot2)
ggplot(integration.dist$dist, aes(r2, mean_cv)) + geom_point() +
       geom_smooth(method = 'lm', color= 'black') + theme_bw()

ggplot(integration.dist$dist, aes(eVals_cv, mean_cv)) + geom_point() +
       geom_smooth(method = 'lm', color= 'black') + theme_bw()
} # }
```
