# Using evolqg — guide for agents

`evolqg` works on covariance and correlation matrices that already
exist: it compares them, summarises their integration and modularity,
estimates how repeatable they are, and tests drift along a phylogeny. It
does not fit quantitative-genetic models. A matrix comes from
[`CalculateMatrix()`](https://diogro.github.io/evolqg/reference/CalculateMatrix.md)
on an [`lm()`](https://rdrr.io/r/stats/lm.html) fit, from
[`cov()`](https://rdrr.io/r/stats/cor.html), or from another package,
such as the posterior of a `stanimal` model.

This file is the interface guide: what to call, what comes back, and how
far to trust it. Worked examples are in each help page, rendered at
<https://diogro.github.io/evolqg/>. If you are changing the package
itself, read `DEVELOPMENT.md`.

## Quick decision table

| Goal | Call |
|----|----|
| P-matrix from a linear model, fixed effects removed | `CalculateMatrix(lm_fit)` |
| The same with a conjugate posterior sample | `BayesianCalculateMatrix(lm_fit, samples = 1000)` |
| Are two matrices similar? | `RandomSkewers(x, y)`, `KrzCor(x, y)`, `PCAsimilarity(x, y)`, `MantelCor(cor.x, cor.y)` |
| All four at once | `MatrixCompare(x, y)` |
| Which traits make two matrices differ? | `SRD(x, y)`, then [`plot()`](https://rdrr.io/r/graphics/plot.default.html) |
| A distance, not a similarity | `MatrixDistance(x, y, distance = "RiemannDist")` or `"OverlapDist"` |
| Subspace shared by several matrices | `KrzSubspace(list)`, [`KrzSubspaceBootstrap()`](https://diogro.github.io/evolqg/reference/KrzSubspaceBootstrap.md), [`EigenTensorDecomposition()`](https://diogro.github.io/evolqg/reference/EigenTensorDecomposition.md) |
| Overall integration | `CalcEigenVar(x)` |
| Evolvability, autonomy, flexibility, … | `MeanMatrixStatistics(x)` |
| Does a modularity hypothesis fit? | `TestModularity(cor.matrix, hypot)`; several at once, [`MINT()`](https://diogro.github.io/evolqg/reference/MINT.md) |
| How repeatable is a matrix at this sample size? | `BootstrapRep(data, RandomSkewers)`, `MonteCarloRep(x, n, RandomSkewers)`, `AlphaRep(cor.matrix, n)` |
| How many individuals are enough? | `Rarefaction(data, RandomSkewers)`, then [`PlotRarefaction()`](https://diogro.github.io/evolqg/reference/PlotRarefaction.md) |
| Repeatability of each trait from repeated measures | `CalcRepeatability(ID, data)` |
| Is divergence compatible with drift? | `DriftTest(means, W)`, `TreeDriftTest(tree, means, matrices)`, [`MultivDriftTest()`](https://diogro.github.io/evolqg/reference/MultivDriftTest.md) |
| Ancestral (pooled) matrices on a tree | `PhyloW(tree, tip.matrices, tip.sample.size)` |
| Remove size from a matrix | `RemoveSize(x)` |
| Noise-controlled matrix before inverting | `ExtendMatrix(x)$ExtMat` |
| Random matrices for a null or a test | `RandomMatrix(num.traits)` |

## Conventions

- **Matrices in, not data.** Most functions take a covariance or
  correlation matrix. Only the resampling functions
  ([`BootstrapRep()`](https://diogro.github.io/evolqg/reference/BootstrapRep.md),
  [`BootstrapStat()`](https://diogro.github.io/evolqg/reference/BootstrapStat.md),
  [`Rarefaction()`](https://diogro.github.io/evolqg/reference/Rarefaction.md),
  [`CalcRepeatability()`](https://diogro.github.io/evolqg/reference/CalcRepeatability.md),
  [`KrzSubspaceBootstrap()`](https://diogro.github.io/evolqg/reference/KrzSubspaceBootstrap.md))
  take individuals by traits.
- **Traits are matched by position.** No function reorders by row or
  column name. Two matrices with the same traits in a different order
  are compared as they are and return a number without complaint.
  [`PhyloMantel()`](https://diogro.github.io/evolqg/reference/PhyloMantel.md)
  is the exception: it matches matrices to the tips by name.
- **Covariance or correlation.**
  [`MantelCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md),
  [`MatrixCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md),
  [`TestModularity()`](https://diogro.github.io/evolqg/reference/TestModularity.md),
  [`MantelModTest()`](https://diogro.github.io/evolqg/reference/MantelModTest.md)
  and
  [`AlphaRep()`](https://diogro.github.io/evolqg/reference/AlphaRep.md)
  expect correlation matrices. Given a covariance matrix,
  [`MantelCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md)
  warns and
  [`TestModularity()`](https://diogro.github.io/evolqg/reference/TestModularity.md)
  does not. The other comparison functions work on covariances, and
  their answer changes with the scale of the traits.
- **[`library(evolqg)`](https://github.com/diogro/evolqg) attaches
  `plyr`.** This is deliberate, for old scripts. Loading `dplyr`
  afterwards masks `summarise`, `mutate` and others.
- **Data sets need [`data()`](https://rdrr.io/r/utils/data.html).**
  `dentus`, `dentus.tree` and `ratones` are not lazy-loaded.

### Three kinds of input

Every comparison function dispatches on its first argument.

- **Two matrices.** `RandomSkewers(x, y)` returns a named vector
  (`correlation`, `probability`, `correlation_sd`).
  [`KrzCor()`](https://diogro.github.io/evolqg/reference/KrzCor.md) and
  [`PCAsimilarity()`](https://diogro.github.io/evolqg/reference/PCAsimilarity.md)
  return one number.
  [`MantelCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md)
  returns `rho` and `Probability`.
- **A list of matrices.** All pairwise comparisons, in a square matrix
  named after the list, with the values **below** the diagonal and zeros
  elsewhere.
  [`RandomSkewers()`](https://diogro.github.io/evolqg/reference/RandomSkewers.md)
  and
  [`MantelCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md)
  return a list with `$correlations` and `$probabilities` in that
  layout. A list with a second matrix, `RandomSkewers(list, y)`,
  compares each element with `y` and returns a data frame with an `.id`
  column.
- **A posterior sample.** See the next section.

`repeat.vector` (list input only) takes one repeatability per matrix.
The diagonal then holds the repeatabilities and the **upper** triangle
holds each value divided by the geometric mean of the two
repeatabilities. A corrected value can exceed 1 when the repeatabilities
are low. Report that as it is, and do not clip it.

## Posterior samples

Since 1.1-0, every function that takes a matrix also takes a posterior
sample of it and works draw by draw.

- **A sample is** a traits x traits x draws array, which is what
  `stanimal::fit_draws(fit)$G` returns, or the `mcmc_sample` (draws x
  traits x traits) in `BayesianCalculateMatrix(...)$Ps`. Both give the
  same results.
- **Pass one matrix sample, not a fit.** A `fit_draws` object, a Stan
  fit or a list of them is an error that names the element to pass
  (`$G`, `$P`, …).
- **What comes back.** One number per matrix becomes a vector with one
  value per draw. A named vector becomes a draws x statistics matrix. A
  matrix becomes a sample in the layout of the input.
- **Two samples are paired draw by draw** and need the same number of
  draws. One matrix against a sample is compared with every draw.
- **Several populations** go in a list with one sample per population
  ([`KrzSubspace()`](https://diogro.github.io/evolqg/reference/KrzSubspace.md),
  [`RSProjection()`](https://diogro.github.io/evolqg/reference/RSProjection.md),
  [`EigenTensorDecomposition()`](https://diogro.github.io/evolqg/reference/EigenTensorDecomposition.md),
  [`PhyloW()`](https://diogro.github.io/evolqg/reference/PhyloW.md),
  [`PhyloCompare()`](https://diogro.github.io/evolqg/reference/PhyloCompare.md),
  [`TreeDriftTest()`](https://diogro.github.io/evolqg/reference/TreeDriftTest.md)
  and the list methods).

### Two samples: read the baseline

Two draws of one posterior are not identical, so the similarity between
two samples is below 1 even when both estimate the same matrix.
[`KrzCor()`](https://diogro.github.io/evolqg/reference/KrzCor.md),
[`PCAsimilarity()`](https://diogro.github.io/evolqg/reference/PCAsimilarity.md),
[`MatrixCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md),
[`MantelCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md),
[`RandomSkewers()`](https://diogro.github.io/evolqg/reference/RandomSkewers.md),
[`KrzProjection()`](https://diogro.github.io/evolqg/reference/KrzProjection.md),
[`RiemannDist()`](https://diogro.github.io/evolqg/reference/RiemannDist.md),
[`OverlapDist()`](https://diogro.github.io/evolqg/reference/OverlapDist.md)
and
[`MatrixDistance()`](https://diogro.github.io/evolqg/reference/MatrixDistance.md)
therefore return a `posterior_comparison`: the between-sample values,
with each sample also compared against its own draws in another order.

``` r

k <- KrzCor(d1$G, d2$G)
k                   # between, within.x, within.y and their difference
summary(k)
as.numeric(k)       # the plain between-sample values
```

Judge two samples by `difference` (between minus within), not by the
between-sample value alone. A between-sample similarity of 0.8 with a
within of 0.8 is no evidence of a difference. `baseline = FALSE` skips
the baseline and returns the plain vector.

### What is not done for a sample

- [`ExtendMatrix()`](https://diogro.github.io/evolqg/reference/ExtendMatrix.md)
  and the `sample` argument of
  [`CalcEigenVar()`](https://diogro.github.io/evolqg/reference/CalcEigenVar.md)
  are errors. Both correct sampling error in a matrix estimated from
  data, and the draws already carry that uncertainty.
- No permutation tests unless asked.
  [`MantelCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md),
  [`MantelModTest()`](https://diogro.github.io/evolqg/reference/MantelModTest.md)
  and
  [`TestModularity()`](https://diogro.github.io/evolqg/reference/TestModularity.md)
  return the statistic of every draw, and run permutations only if
  `permutations` is given. `MINT(significance = TRUE)` is an error.
- Eigenvectors, eigentensors and principal component scores are not
  aligned across draws. Their sign and order can change from one draw to
  the next, so do not average them.
- A test done within one draw is not a posterior probability. This
  covers `drift_rejected` in
  [`DriftTest()`](https://diogro.github.io/evolqg/reference/DriftTest.md),
  the p-values of
  [`PCScoreCorrelation()`](https://diogro.github.io/evolqg/reference/PCScoreCorrelation.md)
  and the `probability` of
  [`RandomSkewers()`](https://diogro.github.io/evolqg/reference/RandomSkewers.md)
  for a sample against a matrix.

## Reading the results

- **[`RandomSkewers()`](https://diogro.github.io/evolqg/reference/RandomSkewers.md)
  `probability`** is the fraction of random vector pairs whose
  correlation is above the observed one. A small value means the two
  matrices are more similar than unrelated directions would be. It is a
  test against no similarity, not a test that the matrices are equal,
  and with many traits almost any pair of real matrices passes it.
- **Similarity is bounded by repeatability.** Two samples of the same
  population do not reach 1. Before reading a comparison, estimate each
  matrix’s repeatability with
  [`BootstrapRep()`](https://diogro.github.io/evolqg/reference/BootstrapRep.md)
  or
  [`MonteCarloRep()`](https://diogro.github.io/evolqg/reference/MonteCarloRep.md)
  using the same comparison function, and pass them as `repeat.vector`
  or report them beside the raw value.
- **Mantel p-values need traits.** With 4 traits there are 24
  permutations, so the smallest possible p-value is 0.04. The Mantel
  correlation also ignores the variances.
- **[`KrzCor()`](https://diogro.github.io/evolqg/reference/KrzCor.md)
  and
  [`PCAsimilarity()`](https://diogro.github.io/evolqg/reference/PCAsimilarity.md)
  depend on `ret.dim`.** The default keeps about half of the principal
  components (`max(1, round(n/2 - 1))`). State the value when reporting.
- **[`MeanMatrixStatistics()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md)**
  returns `pc1.percent`, `EigenSd`, `respondability`, `evolvability`,
  `conditional.evolvability`, `autonomy`, `flexibility` and
  `constraints`, averaged over random selection gradients. All but the
  first two change with the scale of the traits, so compare populations
  only on a common scale (mean-standardized or log).
- **[`CalcR2()`](https://diogro.github.io/evolqg/reference/CalcR2.md) is
  deprecated** and warns. Use
  [`CalcEigenVar()`](https://diogro.github.io/evolqg/reference/CalcEigenVar.md),
  which with its defaults gives the relative eigenvalue variance,
  between 0 and 1.
- **[`TestModularity()`](https://diogro.github.io/evolqg/reference/TestModularity.md)**
  adds a “Full Integration” row to the hypotheses. `AVG Ratio` above 1
  means higher correlations within the modules than between them.
  `Probability` is the Mantel test of that hypothesis.
- **[`DriftTest()`](https://diogro.github.io/evolqg/reference/DriftTest.md)**
  regresses the log between-group variance on the log eigenvalues of the
  within-group matrix. Drift predicts a slope of 1, and `drift_rejected`
  is `TRUE` when the 95% interval of the slope excludes 1. Pass
  `sample.sizes` to correct the between-group variances for the sampling
  error of the means.

## Reproducibility and speed

- Results that use random vectors or permutations change with the seed.
  Call [`set.seed()`](https://rdrr.io/r/base/Random.html) first, and
  report `num.vectors`, `iterations` or `permutations`.
- `parallel = TRUE` uses whatever `foreach` back-end is registered
  (`doParallel::registerDoParallel(cores = 4)`). Without one it runs
  serially with a warning. Bootstrap indices, Monte Carlo populations
  and rarefaction samples are drawn in the main process, so a parallel
  run gives the same resamples as a serial one. A comparison function
  that draws random numbers itself, such as `RandomSkewers`, still
  differs between workers.
- Results for a fixed seed are stable across versions unless `NEWS.md`
  lists the function under “Changes in results”. 1.0-0 changed several,
  each with its reason given there. Check that list before comparing
  with numbers from 0.4-3 or earlier.

## Anti-patterns

- **Do not invert a raw matrix estimated from few individuals.** The
  small eigenvalues are mostly noise and dominate the inverse. Use
  [`ExtendMatrix()`](https://diogro.github.io/evolqg/reference/ExtendMatrix.md)
  first when reconstructing selection gradients. It needs at least 7
  traits.
- **Do not read a high raw similarity as “the same matrix”**, or a low
  one as a difference, without the repeatabilities.
- **Do not compare `G` from one fit with `P` from another on the between
  value alone.** Use the `posterior_comparison` baseline.
- **Do not search for modules with this package.**
  [`LModularity()`](https://diogro.github.io/evolqg/reference/evolqg-defunct.md)
  is defunct, because modularity maximisation was unreliable. Test
  explicit hypotheses with
  [`TestModularity()`](https://diogro.github.io/evolqg/reference/TestModularity.md)
  or [`MINT()`](https://diogro.github.io/evolqg/reference/MINT.md).
- **Do not give
  [`MINT()`](https://diogro.github.io/evolqg/reference/MINT.md) many
  hypotheses.** It tests all 2^n combinations: it warns above 15 and
  stops above 20.
- **Do not interpret the sign of an eigenvector**, in
  [`KrzSubspace()`](https://diogro.github.io/evolqg/reference/KrzSubspace.md),
  [`RelativeEigenanalysis()`](https://diogro.github.io/evolqg/reference/RelativeEigenanalysis.md)
  or
  [`EigenTensorDecomposition()`](https://diogro.github.io/evolqg/reference/EigenTensorDecomposition.md).
  It is arbitrary.

## Where to look next

- The help pages, grouped by task at
  <https://diogro.github.io/evolqg/reference/>. Each has a runnable
  example.
- `NEWS.md` — every change in results since 0.4-3, and what the
  posterior sample support does and does not do.
- Melo D, Garcia G, Hubbe A, Assis AP, Marroig G (2016) EvolQG - An R
  package for evolutionary quantitative genetics. F1000Research 4:925,
  <doi:10.12688/f1000research.7082.3> — the methods and their
  references.
- `DEVELOPMENT.md` — **only if you are changing evolqg itself**:
  repository layout, build and test commands, and the packaging
  conventions.
