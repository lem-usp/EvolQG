# Test single modularity hypothesis using Mantel correlation

Calculates the correlation and Mantel significance test between a
hypothetical binary modularity matrix and a correlation matrix. Also
gives mean correlation within- and between-modules. This function is
usually only called by TestModularity.

## Usage

``` r
MantelModTest(cor.hypothesis, cor.matrix, ...)

# Default S3 method
MantelModTest(
  cor.hypothesis,
  cor.matrix,
  permutations = NULL,
  MHI = FALSE,
  ...,
  landmark.dim = NULL,
  withinLandmark = FALSE,
  perm.matrix = NULL
)

# S3 method for class 'list'
MantelModTest(
  cor.hypothesis,
  cor.matrix,
  permutations = NULL,
  MHI = FALSE,
  landmark.dim = NULL,
  withinLandmark = FALSE,
  ...,
  parallel = FALSE
)
```

## Arguments

- cor.hypothesis:

  Hypothetical correlation matrix, with 1s within-modules and 0s between
  modules.

- cor.matrix:

  Observed empirical correlation matrix, or a posterior sample of
  correlation matrices (a traits x traits x draws array such as
  `stanimal::fit_draws(fit)$corrG`, or an `mcmc_sample`). The hypothesis
  stays a single matrix (or a list of them) and is used for every draw.

- ...:

  additional arguments passed to MantelCor

- permutations:

  Number of permutations used in significance calculation. The default,
  `NULL`, means 1000 for a single matrix and 0 for a posterior sample
  (see Details).

- MHI:

  Indicates if Modularity Hypothesis Index should be calculated instead
  of AVG Ratio.

- landmark.dim:

  Used if permutations should be performed maintaining landmark
  structure in geometric morphometric data. Either 2 for 2d data or 3
  for 3d data. Default is NULL for non geometric morphometric data.

- withinLandmark:

  Logical. If TRUE within-landmark correlation are used in calculation
  of correlation. Only used if landmark.dim is passed, default is FALSE.

- perm.matrix:

  Optional matrix of permutations (one per row, as built internally for
  the list method) used for the Mantel test instead of drawing new ones.
  Ignored if `landmark.dim` is given.

- parallel:

  if TRUE computations are done in parallel. Some foreach back-end must
  be registered, like doParallel or doMC.

## Value

For a single matrix, a vector with the matrix correlation, significance
via Mantel, within- and between module correlation. For a posterior
sample, a draws x statistics matrix with one row per draw and the
columns `rho`, (`Probability` only if `permutations > 0`) and the AVG
statistics. For a list of hypotheses and a posterior sample, a named
list (one element per hypothesis) of such draws x statistics matrices.

## Details

CalcAVG can be used when a significance test is not required.

A posterior sample is analysed draw by draw, and the quantity of
interest is the posterior of the matrix correlation and of AVG+, AVG-
and the ratio (or MHI), not a p-value per draw. So for a sample
`permutations` defaults to 0: no permutations are done and there is no
`Probability` column. If `permutations > 0` the column is added. It is,
for each draw, the Mantel probability of that draw's correlation against
the same set of permutations, shared by all draws and by all hypotheses
(this is fast, and differences between draws reflect the matrices and
not the permutations). It is the permutation probability given that
draw, not a posterior probability. Extra arguments in `...` are only
used with `landmark.dim` and a single matrix. Covariance matrices are
not converted, as for a single matrix.

The list method uses the same set of permutations for every hypothesis
(except when `landmark.dim` is given, where
[`MantelCor`](https://diogro.github.io/evolqg/reference/MantelCor.md) is
called for each one). Hypotheses with no within-module pairs (all-zero,
or modules with a single trait) or with all trait pairs within modules
give an undefined correlation, and a warning is issued.

## References

Porto, Arthur, Felipe B. Oliveira, Leila T. Shirai, Valderes Conto, and
Gabriel Marroig. 2009. "The Evolution of Modularity in the Mammalian
Skull I: Morphological Integration Patterns and Magnitudes."
Evolutionary Biology 36 (1): 118-35. doi:10.1007/s11692-008-9038-3.

Modularity and Morphometrics: Error Rates in Hypothesis Testing
Guilherme Garcia, Felipe Bandoni de Oliveira, Gabriel Marroig bioRxiv
030874; doi: http://dx.doi.org/10.1101/030874

## See also

[`MantelCor`](https://diogro.github.io/evolqg/reference/MantelCor.md),[`CalcAVG`](https://diogro.github.io/evolqg/reference/CalcAVG.md),[`TestModularity`](https://diogro.github.io/evolqg/reference/TestModularity.md)

## Author

Diogo Melo, Guilherme Garcia

## Examples

``` r
# Create a single modularity hypothesis:
hypot = rep(c(1, 0), each = 6)
cor.hypot = CreateHypotMatrix(hypot)

# First with an unstructured matrix:
un.cor = RandomMatrix(12)
MantelModTest(cor.hypot, un.cor)
#>          rho  Probability         AVG+         AVG-    AVG Ratio 
#> -0.083769390  0.638361638  0.007111975  0.099342319  0.071590590 

# Now with a modular matrix:
hypot.mask = matrix(as.logical(cor.hypot), 12, 12)
mod.cor = matrix(NA, 12, 12)
mod.cor[ hypot.mask] = runif(length(mod.cor[ hypot.mask]), 0.8, 0.9) # within-modules
mod.cor[!hypot.mask] = runif(length(mod.cor[!hypot.mask]), 0.3, 0.4) # between-modules
diag(mod.cor) = 1
mod.cor = (mod.cor + t(mod.cor))/2 # correlation matrices should be symmetric

MantelModTest(cor.hypot, mod.cor)
#>         rho Probability        AVG+        AVG-   AVG Ratio 
#> 0.995852717 0.003996004 0.854048181 0.349005520 2.447090751 

# A posterior sample (traits x traits x draws): the posterior of rho and of the AVG statistics
sample.cor <- array(replicate(5, mod.cor), c(12, 12, 5))
MantelModTest(cor.hypot, sample.cor)
#>            rho      AVG+      AVG- AVG Ratio
#> [1,] 0.9958527 0.8540482 0.3490055  2.447091
#> [2,] 0.9958527 0.8540482 0.3490055  2.447091
#> [3,] 0.9958527 0.8540482 0.3490055  2.447091
#> [4,] 0.9958527 0.8540482 0.3490055  2.447091
#> [5,] 0.9958527 0.8540482 0.3490055  2.447091
```
