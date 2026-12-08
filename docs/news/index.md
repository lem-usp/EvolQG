# Changelog

## evolqg 1.1-1

- [`KrzSubspace()`](https://diogro.github.io/evolqg/reference/KrzSubspace.md)
  on a list of posterior samples now does the work of every draw in
  compiled code. With 10 traits and 4,000 draws this is about 6 times
  faster. From about 40 traits on the eigen decompositions dominate and
  the serial time is close to what it was.
- [`KrzSubspaceBootstrap()`](https://diogro.github.io/evolqg/reference/KrzSubspaceBootstrap.md)
  is faster: about 15 times with 4 traits, 4 times with 20 and 2.5 times
  with 40 to 100. Most of its time was spent drawing the P-matrices,
  which is now done in compiled code, with the scale matrix factorized
  once per group and not once per draw. Seeded results are the same up
  to rounding error.
- [`BayesianCalculateMatrix()`](https://diogro.github.io/evolqg/reference/BayesianCalculateMatrix.md)
  draws its posterior sample with the same code and is about 3 times
  faster. Seeded samples are the same up to rounding error.
- [`KrzSubspace()`](https://diogro.github.io/evolqg/reference/KrzSubspace.md)
  has a `parallel` argument for a list of posterior samples. It splits
  the draws into one block per worker of the registered foreach
  back-end, which is where the gain is with many traits (4 to 5 times
  faster on 8 cores with 100 traits).
- Results agree with 1.1-0 to rounding error. The eigenvectors in
  `k_eVec_H` can differ in sign, which was already arbitrary.

## evolqg 1.1-0

Every function that takes a covariance or correlation matrix now also
takes a posterior sample of that matrix and works on it draw by draw.

### Posterior samples

- **What a sample is.** A traits x traits x draws array, which is what
  `stanimal::fit_draws(fit)$G` (and `$E`, `$P`, `$corrG`, …) returns, or
  an `mcmc_sample` from
  [`BayesianCalculateMatrix()`](https://diogro.github.io/evolqg/reference/BayesianCalculateMatrix.md).
  Both give the same results. No conversion is needed:
  `CalcEigenVar(d$G)`, `KrzCor(d$G, d$E)`, `RemoveSize(d$G)`.
- **What comes back.** A statistic that is one number for a matrix is a
  vector with one value per draw. A named vector becomes a draws x
  statistics matrix. A function that returns a matrix returns a sample
  in the layout of its input. Functions with richer results return a
  list of stacked pieces, described in each help page.
- **Whole fits are refused.** A `fit_draws` object, a Stan fit, or a
  list of them is an error that says which element to pass (`$G`, `$P`,
  …).
- **Two samples are paired draw by draw** and need the same number of
  draws. A single matrix is compared with every draw of a sample.
- **Several populations.**
  [`KrzSubspace()`](https://diogro.github.io/evolqg/reference/KrzSubspace.md),
  [`RSProjection()`](https://diogro.github.io/evolqg/reference/RSProjection.md),
  [`EigenTensorDecomposition()`](https://diogro.github.io/evolqg/reference/EigenTensorDecomposition.md),
  [`PhyloW()`](https://diogro.github.io/evolqg/reference/PhyloW.md),
  [`PhyloCompare()`](https://diogro.github.io/evolqg/reference/PhyloCompare.md),
  [`TreeDriftTest()`](https://diogro.github.io/evolqg/reference/TreeDriftTest.md)
  and the list methods of the comparison functions take a list with one
  sample per population.
- **Random vectors are shared across draws** in
  [`MeanMatrixStatistics()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md),
  [`Evolvability()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md)
  and the related statistics,
  [`SRD()`](https://diogro.github.io/evolqg/reference/SRD.md),
  [`OverlapDist()`](https://diogro.github.io/evolqg/reference/OverlapDist.md)
  and
  [`MatrixCompare()`](https://diogro.github.io/evolqg/reference/MatrixCompare.md),
  so differences between draws reflect the matrices.
  [`RandomSkewers()`](https://diogro.github.io/evolqg/reference/RandomSkewers.md)
  for two samples keeps one set of vectors per draw unless
  `shared.vectors = TRUE`.
- **Functions covered:** `CalcEigenVar`, `CalcICV`, `CalcR2`,
  `Pc1Percent`, `MeanMatrixStatistics`, `Autonomy`,
  `ConditionalEvolvability`, `Constraints`, `Evolvability`,
  `Flexibility`, `Respondability`, `RemoveSize`, `MeanMatrix`,
  `RelativeEigenanalysis`, `MatrixCompare`, `PrintMatrix`, `KrzCor`,
  `MantelCor`, `MatrixCor`, `PCAsimilarity`, `RandomSkewers`,
  `KrzProjection`, `MatrixDistance`, `RiemannDist`, `OverlapDist`,
  `DeltaZCorr`, `SRD`, `CalcAVG`, `MantelModTest`, `TestModularity`,
  `MINT`, `KrzSubspace`, `EigenTensorDecomposition`, `ProjectMatrix`,
  `RevertMatrix`, `RSProjection`, `DriftTest`, `TreeDriftTest`,
  `MultivDriftTest`, `MultiMahalanobis`, `PCScoreCorrelation`, `PhyloW`
  and `PhyloCompare`.

### Comparisons of two samples carry a baseline

- Two draws of the same posterior are not identical, so the similarity
  between two samples is below 1, and a distance above 0, even when they
  estimate the same matrix.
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
  therefore also compare each sample with its own draws in another
  order, and return a `posterior_comparison`: the numeric vector of
  between-sample values with this baseline attached. Printing it shows
  the between-sample values, the two baselines and their difference. See
  [`?posterior_comparison`](https://diogro.github.io/evolqg/reference/posterior_comparison.md).
- `baseline = FALSE` skips the baseline and returns a plain numeric
  vector.
- For a list of samples the baseline of each sample is on the diagonal
  of every comparison matrix.
  [`MatrixCompare()`](https://diogro.github.io/evolqg/reference/MatrixCompare.md)
  returns it in the columns `within.x` and `within.y`.

### What is not done for a sample

- [`ExtendMatrix()`](https://diogro.github.io/evolqg/reference/ExtendMatrix.md)
  and the `sample` argument of
  [`CalcEigenVar()`](https://diogro.github.io/evolqg/reference/CalcEigenVar.md)
  are errors for a posterior sample. Both correct the sampling error of
  a matrix estimated from data, and the draws of a posterior already
  carry that uncertainty.
- No permutation tests by default.
  [`MantelCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md)
  returns the matrix correlation of every draw.
  [`MantelModTest()`](https://diogro.github.io/evolqg/reference/MantelModTest.md)
  and
  [`TestModularity()`](https://diogro.github.io/evolqg/reference/TestModularity.md)
  return the correlation and the AVG statistics of every draw, and run
  permutations only if `permutations` is given.
  [`MatrixCompare()`](https://diogro.github.io/evolqg/reference/MatrixCompare.md)
  returns the four correlations without probabilities.
  `MINT(significance = TRUE)` is an error.
- Eigenvectors, eigentensors and principal component scores are not
  aligned across draws. Their sign and order can change from one draw to
  the next.
- A test done within one draw (`drift_rejected` in
  [`DriftTest()`](https://diogro.github.io/evolqg/reference/DriftTest.md),
  the p-values of
  [`PCScoreCorrelation()`](https://diogro.github.io/evolqg/reference/PCScoreCorrelation.md),
  the probability of
  [`RandomSkewers()`](https://diogro.github.io/evolqg/reference/RandomSkewers.md)
  for a sample against a matrix) is not a posterior probability.

### Changes to existing behaviour

- [`KrzCor()`](https://diogro.github.io/evolqg/reference/KrzCor.md),
  [`PCAsimilarity()`](https://diogro.github.io/evolqg/reference/PCAsimilarity.md),
  [`MatrixCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md),
  [`MantelCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md)
  and
  [`RandomSkewers()`](https://diogro.github.io/evolqg/reference/RandomSkewers.md)
  with two `mcmc_sample` objects return a `posterior_comparison` instead
  of a plain numeric vector. The values are the same. Use
  `baseline = FALSE` or
  [`as.numeric()`](https://rdrr.io/r/base/numeric.html) for the plain
  vector.
- [`MantelModTest()`](https://diogro.github.io/evolqg/reference/MantelModTest.md)
  and
  [`TestModularity()`](https://diogro.github.io/evolqg/reference/TestModularity.md):
  the default of `permutations` is now `NULL`, which means 1000 for a
  single matrix, as before, and 0 for a posterior sample.
- [`RevertMatrix()`](https://diogro.github.io/evolqg/reference/RevertMatrix.md)
  with a matrix of scores with several rows returns one matrix per row,
  as a traits x traits x draws array. Before, the matrix was read as one
  long vector of scores, with a warning.
- [`RSProjection()`](https://diogro.github.io/evolqg/reference/RSProjection.md)
  and
  [`PlotRSprojection()`](https://diogro.github.io/evolqg/reference/RSProjection.md)
  failed for an array without population names. The populations are now
  named 1, 2, …
- New arguments, which do not change results when left at their
  defaults: `skewers` and `parallel` in
  [`SRD()`](https://diogro.github.io/evolqg/reference/SRD.md), `z` in
  [`OverlapDist()`](https://diogro.github.io/evolqg/reference/OverlapDist.md),
  `parallel` in
  [`KrzProjection()`](https://diogro.github.io/evolqg/reference/KrzProjection.md),
  `shared.vectors` in
  [`RandomSkewers()`](https://diogro.github.io/evolqg/reference/RandomSkewers.md)
  for samples.
- Results for a single matrix, a list of matrices, and an `mcmc_sample`
  against a single matrix are the same as in 1.0-0 (checked with fixed
  seeds).

## evolqg 1.0-0

CRAN release: 2026-11-28

This release fixes a long list of bugs found in a review of the whole
package, makes many functions much faster, and cuts the dependencies
roughly in half.

### Read this first

- **Some results change.** Every function whose output differs from
  0.4-3 for the same input and seed is listed under “Changes in results”
  below, with the reason. Most are bug fixes. Functions not listed there
  give the same results as before (checked against 0.4-3 with fixed
  seeds).
- **Fewer dependencies.** evolqg no longer imports vegan, coda,
  MCMCpack, igraph, reshape2, expm, numDeriv, mvtnorm or Morpho. Morpho
  is now only suggested, for
  [`LocalShapeVariables()`](https://diogro.github.io/evolqg/reference/LocalShapeVariables.md)
  when no Procrustes alignment is supplied. The functions taken from
  these packages are reimplemented internally and give the same results,
  including the same random numbers for a given seed (Mantel tests,
  inverse Wishart draws, multivariate normal draws, HPD intervals). A
  fresh install now needs 25 other packages instead of 79, and no longer
  pulls in rgl and its system libraries.
- **plyr is still attached** by
  [`library(evolqg)`](https://github.com/diogro/evolqg), so scripts that
  use plyr functions without loading it keep working. `parallel = TRUE`
  still runs through whatever foreach backend you register
  (e.g. `doParallel`).
- **[`LModularity()`](https://diogro.github.io/evolqg/reference/evolqg-defunct.md)
  is defunct** (see
  [`?"evolqg-defunct"`](https://diogro.github.io/evolqg/reference/evolqg-defunct.md)).
- **Requires R \>= 4.2.0** (was 4.1.0): current ggplot2 cannot be
  installed on older versions of R.
- Tests use testthat 3rd edition; repository moved to
  <https://github.com/diogro/evolqg>.

### Changes in results

- [`RandomSkewers()`](https://diogro.github.io/evolqg/reference/RandomSkewers.md),
  [`KrzCor()`](https://diogro.github.io/evolqg/reference/KrzCor.md),
  [`PCAsimilarity()`](https://diogro.github.io/evolqg/reference/PCAsimilarity.md)
  and
  [`MatrixCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md)
  (and
  [`MantelCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md)
  for samples) called with two `mcmc_sample` objects returned n^2 values
  (the whole first sample list compared against each sample of the
  second) or failed. They now compare sample i of the first with sample
  i of the second and return n values.
- [`MatrixCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md)
  for an `mcmc_sample` against a single matrix now converts the samples
  (and the matrix) to correlations with `cov2cor`, as the
  sample-vs-sample method already did. Before, covariance samples were
  compared uncorrected.
- `MantelCor(landmark.dim = , withinLandmark = TRUE)` included the
  diagonal of the correlation matrices in the correlation
  (`lower.tri(x, diag = landmark.dim)`). The diagonal is now excluded;
  all other lower-triangle elements are used.
- [`MantelCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md)
  with `landmark.dim` computed the p-value as
  `sum(null > observed)/permutations`, which could be 0. It is now
  `(sum(null >= observed) + 1)/(permutations + 1)`, the same as without
  landmarks.
- [`MantelCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md)
  no longer prints vegan’s “complete enumeration” messages; the p-values
  and the random stream of the non-landmark test are unchanged.
- [`KrzCor()`](https://diogro.github.io/evolqg/reference/KrzCor.md) and
  [`KrzProjection()`](https://diogro.github.io/evolqg/reference/KrzProjection.md)
  with 2 or 3 traits: the default `ret.dim` (`round(n/2 - 1)`) was 0,
  giving `Inf` and an error. The default is now
  `max(1, round(n/2 - 1))`; it is unchanged for 4 or more traits.
- [`RandomSkewers()`](https://diogro.github.io/evolqg/reference/RandomSkewers.md)
  on a list: the random vectors are now drawn once per call and shared
  by all pairwise comparisons (and the null distribution for the
  probabilities is computed once). Results for a given seed differ from
  earlier versions; they are statistically equivalent.
  [`RandomSkewers()`](https://diogro.github.io/evolqg/reference/RandomSkewers.md)
  for a single pair of matrices keeps its random stream.
- [`OverlapDist()`](https://diogro.github.io/evolqg/reference/OverlapDist.md)
  could return `NaN` for very similar matrices (`sqrt` of a tiny
  negative number); it now returns 0 in that case.
  [`RiemannDist()`](https://diogro.github.io/evolqg/reference/RiemannDist.md)
  is computed from a symmetric problem (Cholesky whitening) and can no
  longer return complex values; results agree with the old ones to about
  1e-12.
- [`MatrixDistance()`](https://diogro.github.io/evolqg/reference/MatrixDistance.md)
  (default method) now passes `...` (e.g. `iterations`) to the distance
  function.
- [`DeltaZCorr()`](https://diogro.github.io/evolqg/reference/DeltaZCorr.md)
  on a list: with more than one skewer, `$probabilities` held the
  correlations of skewer 2 and skewers 3 and up were dropped. With no
  `cov.y` it now returns an n x n x k array (dimnames: matrix names,
  matrix names, skewer names; entry `[j, i, ]` compares matrices j and
  i, j \> i). With one skewer the old list (`correlations`,
  `probabilities`) is kept. With `cov.y` it returns a data.frame with
  one column per skewer (plus `.id` for named lists) and no longer adds
  a column of `NA`.
- [`DeltaZCorr()`](https://diogro.github.io/evolqg/reference/DeltaZCorr.md)
  accepts a vector as skewer and checks the dimensions of the skewers
  and matrices.
- [`KrzProjection()`](https://diogro.github.io/evolqg/reference/KrzProjection.md)
  on lists with duplicated or missing names now makes the names unique
  (as `ComparisonMap` did) instead of returning a matrix of counts;
  [`ComparisonMap()`](https://diogro.github.io/evolqg/reference/ComparisonMap.md)
  accepts partially named lists and lists with a single matrix (1x1
  result).
- Comparison methods for lists check that `cov.y` is a matrix with the
  same dimensions as the elements of the list.
- [`Rarefaction()`](https://diogro.github.io/evolqg/reference/Rarefaction.md)
  now passes `replace` to
  [`RarefactionStat()`](https://diogro.github.io/evolqg/reference/RarefactionStat.md).
  Before, `replace = TRUE` was silently ignored and samples were always
  drawn without replacement. Results for `replace = TRUE` change.
- [`CalcRepeatability()`](https://diogro.github.io/evolqg/reference/CalcRepeatability.md)
  estimates the among-individual variance with the Lessells &
  Boag (1987) coefficient n0 = (N - sum(n_i^2)/N)/(a - 1) instead of a
  hardcoded 2. For two measurements per individual n0 = 2 and results
  are unchanged; for unbalanced designs or more than two measurements
  the repeatabilities change. A single-column or vector `ind.data` is
  now accepted.
- [`RarefactionStat()`](https://diogro.github.io/evolqg/reference/RarefactionStat.md)
  and
  [`Rarefaction()`](https://diogro.github.io/evolqg/reference/Rarefaction.md)
  now pass `...` to `ComparisonFunc`, as documented (previously
  dropped).
- `CalcEigenVar(sd = TRUE, sample = n)` returns `NA` with a warning,
  instead of `NaN`, when the observed variance is below its expected
  value. With `keep.positive = TRUE` the number of eigenvalues used
  throughout is the number of positive eigenvalues (now documented;
  unchanged).
- [`BootstrapStat()`](https://diogro.github.io/evolqg/reference/BootstrapStat.md),
  [`BootstrapRep()`](https://diogro.github.io/evolqg/reference/BootstrapRep.md)
  and
  [`MonteCarloStat()`](https://diogro.github.io/evolqg/reference/MonteCarloStat.md)
  with `iterations = 0` return zero rows (they returned 2 rows from
  `1:0`).
- [`EigenTensorDecomposition()`](https://diogro.github.io/evolqg/reference/EigenTensorDecomposition.md):
  results differ from 0.4. The covariance tensor Sigma was built from
  the raw matrix elements, while the projections were taken in the
  log-centred space (`logm(M^-1/2 A M^-1/2)`, M the Riemannian mean), so
  eigentensors, eigenvalues and projections did not describe the same
  thing. Everything now lives in the log-centred (affine-invariant)
  space: the eigentensors are orthonormal in that space, `values` are
  the variances of the `projection` columns, and the projections are
  uncorrelated, mean-zero PCA-like scores.
  [`ProjectMatrix()`](https://diogro.github.io/evolqg/reference/ProjectMatrix.md)
  and
  [`RevertMatrix()`](https://diogro.github.io/evolqg/reference/RevertMatrix.md)
  use the same space and are exact inverses of each other (with
  `scaled = FALSE`). Output names are unchanged; `mean.sqrt` now keeps
  the trait dimnames. With only two matrices the function no longer
  fails (“Invalid margin”).
- [`MeanMatrix()`](https://diogro.github.io/evolqg/reference/MeanMatrix.md):
  two typos relative to the Bini and Iannazzo (2013) algorithm were
  fixed (`beta` summed `ch` instead of `dh`, and `T + t(T)/2` instead of
  `(T + t(T))/2`). Results change at the level of the tolerance (about
  1e-10), and ill-conditioned inputs that took minutes now converge in
  milliseconds. When the iteration gradient grows the previous (better)
  iterate is returned; a single matrix (m = 1) is returned as is;
  unnamed input no longer gets spurious dimnames.
- `RandomMatrix(LKJ = TRUE)` / LKJ correlations: the old generator
  capped first-row correlations at \|r\| \<= 0.5 and used Beta(shape,
  shape) at every level, which is not an LKJ distribution. It now uses
  the vine method (Lewandowski et al. 2009) with `shape` as the LKJ
  parameter eta, so each correlation has a Beta(eta - 1 + n/2, eta - 1 +
  n/2) marginal on (-1, 1). Seeded LKJ output changes. The default
  partial-correlation method keeps exactly the same random stream and
  output.
- [`CalculateMatrix()`](https://diogro.github.io/evolqg/reference/CalculateMatrix.md):
  residuals are no longer re-centred, so models without an intercept
  give the correct matrix (`crossprod(residuals) / df.residual`).
  Identical (to 1e-16) for models with an intercept. A univariate `lm`
  returns a 1 x 1 matrix instead of `numeric(0)`.
- [`RelativeEigenanalysis()`](https://diogro.github.io/evolqg/reference/RelativeEigenanalysis.md):
  the eigenvalues are always real (the old
  `eigen(cov.x %*% solve(cov.y))` returned complex values for many pairs
  of 30-trait matrices). The eigenvalues are computed from a Cholesky
  whitening with symmetric
  [`eigen()`](https://rdrr.io/r/base/eigen.html), and the eigenvectors
  are back-transformed; they keep the old scaling (unit length, same
  direction as the eigenvectors of `cov.x %*% solve(cov.y)`), with
  arbitrary sign.
- [`MantelModTest()`](https://diogro.github.io/evolqg/reference/MantelModTest.md)
  /
  [`TestModularity()`](https://diogro.github.io/evolqg/reference/TestModularity.md):
  with `landmark.dim` supplied, `withinLandmark` is now honoured. It
  used to be hardcoded to `FALSE`, so the documented option did nothing.
  The check that hypotheses are binary now uses `!all()` instead of
  `!any()`, so matrices mixing 0/1 with other values are rejected. Extra
  arguments in `...` are now passed on by the list method. Hypotheses
  with no within-module pairs (all zeros, single-trait modules) or with
  all trait pairs in modules now give a warning, since their correlation
  or AVG ratio is undefined.
- [`MantelModTest()`](https://diogro.github.io/evolqg/reference/MantelModTest.md)
  /
  [`TestModularity()`](https://diogro.github.io/evolqg/reference/TestModularity.md)
  (list method, no `landmark.dim`): all hypotheses are now tested with
  one shared set of permutations, which is about 9 times faster. `rho`
  and the AVG columns are unchanged. The p-values (`Probability`) change
  under a fixed seed because the random stream is different and
  hypotheses now share permutations. A single hypothesis passed to
  [`MantelModTest()`](https://diogro.github.io/evolqg/reference/MantelModTest.md)
  gives the same p-value as before for the same seed.
- [`MINT()`](https://diogro.github.io/evolqg/reference/MINT.md): the
  best partition is now recovered from a stored column mask instead of
  splitting the hypothesis name on “*”. It no longer fails when
  hypothesis names contain ”*” or when the “null” hypothesis ranks first
  (it then warns and returns an identity hypothesis matrix). The `sig`
  column (fraction of Monte Carlo gammas below the observed gamma;
  values near 1 mean a poor fit) is unchanged. A new column `p.value` is
  added when `significance = TRUE`: (number of simulated gammas \>=
  observed + 1)/(`iterations` + 1), with simulated and observed matrices
  compared on the correlation scale. High values mean the data are
  consistent with the hypothesis. Both columns are documented.
- [`JackKnifeMINT()`](https://diogro.github.io/evolqg/reference/MINT.md):
  the upper limits (`upper.raw`, `upper.corrected`) used the 9.75%
  quantile (`0.0975`) instead of the 97.5% quantile. They are now
  correct.
- [`PhyloMantel()`](https://diogro.github.io/evolqg/reference/PhyloMantel.md):
  the permuted matrix is now matched to the tips by name, so matrices in
  a different order from `tree$tip.label` give correct results (matrices
  are reordered to the tree, and missing names are an error). The null
  distribution now uses the supplied `ComparisonFunc` (it always used
  `cor` of the lower triangles). Triangular input (such as the output of
  [`MatrixCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md)
  on a list) is symmetrised before permuting. The p-value is now (number
  of null values \>= observed + 1)/(`permutations` + 1) instead of
  count/`permutations`.
- [`MultivDriftTest()`](https://diogro.github.io/evolqg/reference/MultivDriftTest.md):
  draws are now vectorised, which is about 400 times faster. The random
  stream changes, so results under a fixed seed differ slightly. It no
  longer fails with a single trait.
- [`DriftTest()`](https://diogro.github.io/evolqg/reference/DriftTest.md):
  non-positive eigenvalues of the within-group matrix used to give NaN
  that was dropped silently from the regression. A warning is now given.
- [`TreeDriftTest()`](https://diogro.github.io/evolqg/reference/TreeDriftTest.md),
  [`PlotTreeDriftTest()`](https://diogro.github.io/evolqg/reference/PlotTreeDriftTest.md):
  documentation now says “at least 4” descendant tips, which is what the
  code always required.
- [`CreateHypotMatrix()`](https://diogro.github.io/evolqg/reference/CreateHypotMatrix.md),
  [`Partition2HypotMatrix()`](https://diogro.github.io/evolqg/reference/Partition2HypotMatrix.md):
  [`Partition2HypotMatrix()`](https://diogro.github.io/evolqg/reference/Partition2HypotMatrix.md)
  always returns a matrix (it returned a vector for a single trait or a
  single group) and errors on `NA`.
  [`MINT()`](https://diogro.github.io/evolqg/reference/MINT.md) and
  [`JackKnifeMINT()`](https://diogro.github.io/evolqg/reference/MINT.md)
  error above 20 hypotheses (the 32-bit mask used to break silently
  above 31) and warn above 15, because 2^n combinations are tested.
- [`LModularity()`](https://diogro.github.io/evolqg/reference/evolqg-defunct.md)
  was removed (see Dependencies).
- [`KrzSubspaceBootstrap()`](https://diogro.github.io/evolqg/reference/KrzSubspaceBootstrap.md):
  the null distribution is now a true permutation. In each replicate the
  pooled residuals are shuffled once and split into groups of the
  original sizes, so each residual is used exactly once. Before, each
  group drew its residuals independently from the pooled set, so one
  residual could land in several groups. The null P-matrices are now
  computed with the same residual degrees of freedom as the observed
  models (before they used `lm(~1)`, with a different df). `random`
  therefore changes; `observed` is unchanged for a given seed. The
  random stream also changes (all permutations are drawn first, in the
  master process, so parallel and serial runs use the same
  permutations).
- [`LocalShapeVariables()`](https://diogro.github.io/evolqg/reference/LocalShapeVariables.md)
  /
  [`Center2MeanJacobianFast()`](https://diogro.github.io/evolqg/reference/Center2MeanJacobianFast.md):
  the centring is now the Woods (2003) one,
  `logdet(J_i) - mean_i(logdet(J_i))`, which is the log determinant
  relative to the Karcher (log-Euclidean) mean. Before,
  [`MeanMatrix()`](https://diogro.github.io/evolqg/reference/MeanMatrix.md)
  used [`chol()`](https://rdrr.io/r/base/chol.html), which reads only
  the upper triangle of the (non-symmetric) TPS jacobians, so the output
  equalled `logdet(J_i) - mean_i(logdet(sym_upper(J_i)))`. Each local
  variable shifts by a constant per volume; its variance and the
  covariance between volumes are unchanged (to about 1e-11) and the
  means are now exactly zero.
- [`JacobianArray()`](https://diogro.github.io/evolqg/reference/JacobianArray.md):
  the jacobian of the TPS is now computed in closed form instead of with
  [`numDeriv::jacobian()`](https://rdrr.io/pkg/numDeriv/man/jacobian.html).
  Values change at about 1e-10 (the numerical error of the old method)
  and it is about 500 times faster. Arguments passed in `...` (for
  numDeriv) are ignored with a warning.
- [`KrzSubspace()`](https://diogro.github.io/evolqg/reference/KrzSubspace.md):
  with p = 2 or 3 traits the default `k` is now 1 (it was 0, which
  failed). `k_angles` for identical matrices is 0 instead of NaN.

### Bug fixes

- `MantelCor.mcmc_sample` passed `parallel` positionally into `...`; it
  is now passed by name.
- [`PrintMatrix()`](https://diogro.github.io/evolqg/reference/PrintMatrix.md)
  for lists no longer calls [`dump()`](https://rdrr.io/r/base/dump.html)
  and always closes the [`sink()`](https://rdrr.io/r/base/sink.html),
  also on error.
- Exact comparisons of floating point diagonals (to decide if a matrix
  is a correlation matrix) now use a tolerance.
- [`BootstrapStat()`](https://diogro.github.io/evolqg/reference/BootstrapStat.md),
  [`BootstrapRep()`](https://diogro.github.io/evolqg/reference/BootstrapRep.md),
  [`BootstrapR2()`](https://diogro.github.io/evolqg/reference/BootstrapR2.md),
  [`MonteCarloStat()`](https://diogro.github.io/evolqg/reference/MonteCarloStat.md),
  [`MonteCarloRep()`](https://diogro.github.io/evolqg/reference/MonteCarloRep.md)
  and
  [`MonteCarloR2()`](https://diogro.github.io/evolqg/reference/MonteCarloR2.md)
  no longer loop forever, hiding the error, when the comparison errors
  or returns NA (for example one NA in the data, or a bad extra
  argument). They stop up front if the observed statistic has NAs,
  redraw a failing sample up to 100 times (warning once if any were
  redrawn) and then stop with the last error message.
- [`RarefactionStat()`](https://diogro.github.io/evolqg/reference/RarefactionStat.md)
  and
  [`Rarefaction()`](https://diogro.github.io/evolqg/reference/Rarefaction.md)
  no longer loop forever when `StatFunc` always warns (a constant column
  with `correlation = TRUE`, or a deprecated function). The observed
  statistic is checked first (NA is an error; a warning there disables
  redraws), samples that warn are redrawn up to 100 times and then kept
  with one warning. Rarefaction needs at least 3 individuals (a clear
  error instead of a counting-down `3:n`); the documentation now says
  sizes start at 3, not 2.
- `parallel = TRUE` now gives the same populations as the serial run:
  bootstrap indices, Monte Carlo populations and rarefaction samples are
  all drawn in the main process in the serial order, and only the
  statistics are computed in parallel. Previously the draws happened in
  the workers and were not reproducible. Comparison functions that use
  random numbers themselves (e.g. `RandomSkewers`) still differ between
  workers.
- [`CalcR2CvCorrected()`](https://diogro.github.io/evolqg/reference/CalcR2CvCorrected.md)
  for `lm` models with more than one predictor failed (“object ‘fac.s’
  not found”). Individuals are now grouped by the interaction of all
  factors. Its `parallel` argument, silently ignored before, now works;
  bootstrap indices are drawn in the main process. A resample with a
  single-individual group is still redrawn, but now stops with an error
  after 100 attempts in a row.
- [`AlphaRep()`](https://diogro.github.io/evolqg/reference/AlphaRep.md),
  [`CalcICV()`](https://diogro.github.io/evolqg/reference/CalcICV.md)
  and
  [`MonteCarloStat()`](https://diogro.github.io/evolqg/reference/MonteCarloStat.md)
  test for a correlation matrix with a tolerance instead of exact
  floating-point equality of the diagonal.
- [`BootstrapRep()`](https://diogro.github.io/evolqg/reference/BootstrapRep.md)
  gained `...`, passed to `ComparisonFunc` like
  [`MonteCarloRep()`](https://diogro.github.io/evolqg/reference/MonteCarloRep.md).
- Internal use of the deprecated
  [`CalcR2()`](https://diogro.github.io/evolqg/reference/CalcR2.md)
  removed:
  [`BootstrapR2()`](https://diogro.github.io/evolqg/reference/BootstrapR2.md),
  [`MonteCarloR2()`](https://diogro.github.io/evolqg/reference/MonteCarloR2.md)
  and
  [`CalcR2CvCorrected()`](https://diogro.github.io/evolqg/reference/CalcR2CvCorrected.md)
  no longer emit one deprecation warning per iteration.
  [`CalcR2()`](https://diogro.github.io/evolqg/reference/CalcR2.md)
  itself stays deprecated.
- [`PlotRarefaction()`](https://diogro.github.io/evolqg/reference/PlotRarefaction.md)
  uses `aes(.data$...)` instead of the deprecated
  [`aes_string()`](https://ggplot2.tidyverse.org/reference/aes_.html).
- [`Autonomy()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md)
  and
  [`ConditionalEvolvability()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md):
  when the matrix was not positive definite and the `nearPD` fallback
  was used, the Cholesky factor of the nearest matrix was used instead
  of the matrix itself, giving nonsense (even negative conditional
  evolvabilities). The nearest positive definite matrix is now used, and
  numerically singular matrices that pass
  [`chol()`](https://rdrr.io/r/base/chol.html) are also sent through
  `nearPD`. A warning is still issued.
- [`MeanMatrixStatistics()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md):
  the critical value used `iterations` instead of the number of columns
  of a user-supplied `beta.mat` (printing `NA`); fixed. Matrices with
  one trait no longer error.
- [`BayesianCalculateMatrix()`](https://diogro.github.io/evolqg/reference/BayesianCalculateMatrix.md):
  a univariate `lm` no longer errors.
- [`ExtendMatrix()`](https://diogro.github.io/evolqg/reference/ExtendMatrix.md):
  matrices with fewer than 7 traits now give an error (they used to
  return junk), and a warning is given when no eigenvalue is extended
  because no gradient variance falls below `var.cut.off`.
- `RandomMatrix(1)` and `RandomMatrix(2)` (partial-correlation method)
  no longer fail.
- `maximum.norm()` (internal) had a typo that made it fail for vectors.
- Documentation of
  [`CalculateMatrix()`](https://diogro.github.io/evolqg/reference/CalculateMatrix.md),
  [`BayesianCalculateMatrix()`](https://diogro.github.io/evolqg/reference/BayesianCalculateMatrix.md)
  (the “MLE” is the unbiased residual estimator, MAP is S_N/(nu + N),
  which is not the mode of the sampled inverse Wishart) and
  `RandomMatrix(shape =)` corrected; the wiki reference was replaced by
  explanations in the help pages, which also point to the stanimal
  package for fully Bayesian models.
- [`PhyloCompare()`](https://diogro.github.io/evolqg/reference/PhyloCompare.md):
  children of each node were looked up by node number in `node.data`,
  but [`PhyloW()`](https://diogro.github.io/evolqg/reference/PhyloW.md)
  returns a list named by node in a different order (tips in `tip.data`
  order, then internal nodes in postorder). On the iris example tree the
  root was compared with itself (0.673 where the correct value is
  1.010). Children are now looked up by name. Polytomies used to compare
  only the first two children; trees that are not binary now give an
  error.
- [`PhyloW()`](https://diogro.github.io/evolqg/reference/PhyloW.md):
  node labels that were missing, empty or repeated (e.g. support values)
  made ancestral matrices overwrite each other silently. Internal nodes
  are now named by node number, with a warning, in that case. A named
  `tip.sample.size` keeps its names and is matched to the tips (it used
  to be renamed with `names(tip.data)`).
- [`TreeDriftTest()`](https://diogro.github.io/evolqg/reference/TreeDriftTest.md)
  /
  [`PlotTreeDriftTest()`](https://diogro.github.io/evolqg/reference/PlotTreeDriftTest.md)
  failed on trees with node labels. Nodes are now handled by number
  internally and named by label (or number).
- [`PhyloMantel()`](https://diogro.github.io/evolqg/reference/PhyloMantel.md),
  [`JackKnifeMINT()`](https://diogro.github.io/evolqg/reference/MINT.md),
  [`MINT()`](https://diogro.github.io/evolqg/reference/MINT.md),
  [`MantelModTest()`](https://diogro.github.io/evolqg/reference/MantelModTest.md),
  [`MultivDriftTest()`](https://diogro.github.io/evolqg/reference/MultivDriftTest.md):
  see “Changes in results”.
- The internal [`gamma()`](https://rdrr.io/r/base/Special.html) in MINT
  masked [`base::gamma()`](https://rdrr.io/r/base/Special.html) inside
  the package; it is now `.mint_gamma()` and computed with
  `sum((S - S0)^2)` (12 times faster).
- [`KrzSubspace()`](https://diogro.github.io/evolqg/reference/KrzSubspace.md):
  `k = 1` no longer errors; `k > p` gives a clear error; angles no
  longer return NaN from rounding above 1. The documented output name is
  `k_eVec_H`.
- [`KrzSubspaceBootstrap()`](https://diogro.github.io/evolqg/reference/KrzSubspaceBootstrap.md):
  the default is `k = 3`, documented. `KrzSubspaceDataFrame(n = 1)` no
  longer errors; the documentation now says `mean` is the midpoint of
  the HPD interval.
- [`RSProjection()`](https://diogro.github.io/evolqg/reference/RSProjection.md)
  and
  [`PlotRSprojection()`](https://diogro.github.io/evolqg/reference/RSProjection.md)
  work with two populations; a single population gives a clear error.
  The example uses `ncols`.
- [`SRD()`](https://diogro.github.io/evolqg/reference/SRD.md) works with
  fewer than 40 iterations.
  [`SRD()`](https://diogro.github.io/evolqg/reference/SRD.md) on a list
  with one matrix gives a clear error and a non-NULL `cov.y` with a list
  gives a warning. Only the pairwise comparisons run in parallel when
  `parallel = TRUE`.
- [`PCScoreCorrelation()`](https://diogro.github.io/evolqg/reference/PCScoreCorrelation.md)
  checks that `length(taxons)` equals the number of means.
- [`MultiMahalanobis()`](https://diogro.github.io/evolqg/reference/MultiMahalanobis.md)
  works with a single mean (returns a 1 x 1 zero matrix).
- [`LocalShapeVariables()`](https://diogro.github.io/evolqg/reference/LocalShapeVariables.md)
  computes `cs` when only `cs` is missing and gives clear messages when
  `gpa` is missing.

### Performance

- Loops that were slow in R now run in C++ (`src/fast_utils.cpp`).
  Random numbers are still drawn through R’s generators in the same
  order, so seeded results are unchanged:
  - [`RandomMatrix()`](https://diogro.github.io/evolqg/reference/RandomMatrix.md):
    both correlation generators (partial correlations, the default, and
    `LKJ = TRUE`) are 5-10 times faster. Values agree with earlier
    versions to about 1e-15; the old R loop’s last digits depended on
    the BLAS.
  - Mantel permutation tests
    ([`MantelCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md),
    with or without `landmark.dim`,
    [`MantelModTest()`](https://diogro.github.io/evolqg/reference/MantelModTest.md)
    and
    [`TestModularity()`](https://diogro.github.io/evolqg/reference/TestModularity.md))
    compute the correlation for every permutation in one C++ call, about
    2-2.5 times faster. Permutations and p-values are the same.
  - [`MINT()`](https://diogro.github.io/evolqg/reference/MINT.md) and
    [`JackKnifeMINT()`](https://diogro.github.io/evolqg/reference/MINT.md)
    build and deduplicate the combinations of hypotheses in C++ (about 5
    times faster with 13 hypotheses).
- [`KrzCor()`](https://diogro.github.io/evolqg/reference/KrzCor.md) and
  [`PCAsimilarity()`](https://diogro.github.io/evolqg/reference/PCAsimilarity.md)
  on lists compute the eigen decomposition once per matrix instead of
  once per pair (about 25x for 40 matrices of 10 traits).
- [`MatrixCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md)
  on lists computes all correlations in one call to
  [`cor()`](https://rdrr.io/r/stats/cor.html).
- [`KrzProjection()`](https://diogro.github.io/evolqg/reference/KrzProjection.md)
  (default) uses a single matrix product instead of nested `aaply`
  calls; the list method computes each eigen decomposition once and
  parallelises only the outer loop (about 100x for 40 matrices).
- [`RandomSkewers()`](https://diogro.github.io/evolqg/reference/RandomSkewers.md)
  on lists is about 7-10x faster (see above).
- [`ComparisonMap()`](https://diogro.github.io/evolqg/reference/ComparisonMap.md)
  /
  [`SingleComparisonMap()`](https://diogro.github.io/evolqg/reference/SingleComparisonMap.md)
  build their results directly instead of with `adply`/`acast`/`ldply`.
- The C++ functions `RS` and `delta_z_corr` take their arguments by
  const reference and check dimensions and `num_vectors`.
- [`MonteCarloStat()`](https://diogro.github.io/evolqg/reference/MonteCarloStat.md)
  computes the SVD of the covariance matrix once instead of at every
  iteration (about 2.5x faster for cheap statistics). Same random stream
  and bit-identical results.
- [`BootstrapStat()`](https://diogro.github.io/evolqg/reference/BootstrapStat.md)
  and
  [`RarefactionStat()`](https://diogro.github.io/evolqg/reference/RarefactionStat.md)
  convert the data to a matrix once (when `StatFunc` is `cov` or `cor`)
  and resample row indices with `lapply`, instead of `alply`/`ldply` on
  a data frame (about 3x faster). Same random stream and identical
  results; custom `StatFunc`s still receive data frames.
- [`CalcR2CvCorrected()`](https://diogro.github.io/evolqg/reference/CalcR2CvCorrected.md)
  computes group coefficients of variation with `rowsum` and uses
  `eigen(only.values = TRUE)`.
- [`MeanMatrixStatistics()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md)
  and
  [`Autonomy()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md),
  [`ConditionalEvolvability()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md),
  [`Evolvability()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md),
  [`Flexibility()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md),
  [`Constraints()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md),
  [`Respondability()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md),
  [`Pc1Percent()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md):
  no n x n intermediates, a single Cholesky with `backsolve`, and no
  `Matrix` coercion; values agree with 0.4 to about 1e-12 and the random
  stream is unchanged. `parallel = TRUE` still uses the registered
  foreach backend.
- [`MeanMatrix()`](https://diogro.github.io/evolqg/reference/MeanMatrix.md):
  base R symmetric eigendecompositions instead of plyr and
  [`Matrix::Schur`](https://rdrr.io/pkg/Matrix/man/Schur-methods.html)
  (about 20x), and many fewer iterations thanks to the typo fixes.
- [`EigenTensorDecomposition()`](https://diogro.github.io/evolqg/reference/EigenTensorDecomposition.md):
  tensor algebra instead of nested plyr calls.
- [`DriftTest()`](https://diogro.github.io/evolqg/reference/DriftTest.md)
  is about 20 times faster with `plot = FALSE`; `CombineHypot()` (used
  by [`MINT()`](https://diogro.github.io/evolqg/reference/MINT.md) and
  [`JackKnifeMINT()`](https://diogro.github.io/evolqg/reference/MINT.md))
  hashes the lower triangles instead of comparing every pair (about 10
  times faster at 10 hypotheses);
  [`MantelModTest()`](https://diogro.github.io/evolqg/reference/MantelModTest.md)
  list method shares permutations (about 9 times faster);
  [`MultivDriftTest()`](https://diogro.github.io/evolqg/reference/MultivDriftTest.md)
  is vectorised;
  [`PhyloMantel()`](https://diogro.github.io/evolqg/reference/PhyloMantel.md)
  computes the cophenetic distances once.
- [`MultiMahalanobis()`](https://diogro.github.io/evolqg/reference/MultiMahalanobis.md)
  is vectorised (about 1000 times faster, same values).
- [`SRD()`](https://diogro.github.io/evolqg/reference/SRD.md) iterations
  are vectorised (about 150 times faster, same values and random
  stream).
- [`RSProjection()`](https://diogro.github.io/evolqg/reference/RSProjection.md)
  no longer builds a num.vectors x num.vectors product per matrix (about
  75 times faster).
- [`KrzSubspaceBootstrap()`](https://diogro.github.io/evolqg/reference/KrzSubspaceBootstrap.md)
  computes only the shared matrix H per sample (about 40 times faster);
  the example now runs in seconds.
- [`TPS()`](https://diogro.github.io/evolqg/reference/TPS.md) builds the
  kernel matrix without per-element loops.

### Dependencies

- Code in these files no longer uses reshape2, vegan, mvtnorm or
  Matrix::bdiag (the Mantel test uses internal code with the same
  results and random stream).
- `reshape2` and `mvtnorm` are no longer used by these functions
  (`PlotRarefaction`, `Rarefaction`, `MonteCarloStat`, `BootstrapStat`).
  The `plyr` calls in these files were replaced by base R; `plyr` is
  still attached through Depends.
- `expm` is no longer used in
  [`EigenTensorDecomposition()`](https://diogro.github.io/evolqg/reference/EigenTensorDecomposition.md),
  [`ProjectMatrix()`](https://diogro.github.io/evolqg/reference/ProjectMatrix.md),
  [`RevertMatrix()`](https://diogro.github.io/evolqg/reference/RevertMatrix.md)
  and
  [`RelativeEigenanalysis()`](https://diogro.github.io/evolqg/reference/RelativeEigenanalysis.md)
  (internal symmetric matrix functions are used instead);
  [`MCMCpack::riwish`](https://rdrr.io/pkg/MCMCpack/man/InvWishart.html)
  is replaced by an internal draw with the same random stream;
  [`Matrix::Schur`](https://rdrr.io/pkg/Matrix/man/Schur-methods.html),
  [`Matrix::Matrix`](https://rdrr.io/pkg/Matrix/man/Matrix.html),
  `solve`, `chol` and `diag` are no longer imported (only `nearPD`).
- [`LModularity()`](https://diogro.github.io/evolqg/reference/evolqg-defunct.md)
  was removed because modularity maximisation is unreliable. It is now
  defunct and gives an error pointing to
  [`igraph::cluster_optimal()`](https://r.igraph.org/reference/cluster_optimal.html),
  [`TestModularity()`](https://diogro.github.io/evolqg/reference/TestModularity.md)
  and [`MINT()`](https://diogro.github.io/evolqg/reference/MINT.md).
  This removes the igraph dependency (documented in the `evolqg-defunct`
  help topic).
- vegan, mvtnorm and igraph are no longer used by the modularity, drift
  and phylogeny functions (`.mantel_test()` and `.rmvnorm()` replace
  them). `ape::` is used explicitly.
  [`ggplot2::aes_string()`](https://ggplot2.tidyverse.org/reference/aes_.html)
  was replaced by `aes(.data$x)`; `.data` is imported from ggplot2.
- Morpho is now only suggested:
  [`LocalShapeVariables()`](https://diogro.github.io/evolqg/reference/LocalShapeVariables.md)
  needs it only when both `gpa` and `cs` are NULL. `cSize` and
  `arrMean3` are computed in base R.
- numDeriv, expm (in these functions), coda and reshape2 are no longer
  used by `KrzSubspace*`, `RSProjection`, `PlotRSprojection`,
  `JacobianArray`, `Center2MeanJacobianFast`, `MultiMahalanobis`.
- [`aes_string()`](https://ggplot2.tidyverse.org/reference/aes_.html)
  replaced by `.data` in
  [`PCScoreCorrelation()`](https://diogro.github.io/evolqg/reference/PCScoreCorrelation.md)
  and
  [`PlotRSprojection()`](https://diogro.github.io/evolqg/reference/RSProjection.md).

### New arguments

- `AlphaRep(method = c("cheverud", "squared", "exact"))`, as the last
  argument. `"cheverud"` (default, unchanged result) uses
  `(1 - mean(r)^2)/(N - 2)`; `"squared"` uses `(1 - mean(r^2))/(N - 2)`;
  `"exact"` uses `mean((1 - r^2)^2)/(N - 1)`.
- `BootstrapRep(...)`: additional arguments passed to `ComparisonFunc`.
- [`CalcR2CvCorrected()`](https://diogro.github.io/evolqg/reference/CalcR2CvCorrected.md)
  for `lm` objects: `parallel`.
- [`DriftTest()`](https://diogro.github.io/evolqg/reference/DriftTest.md):
  `sample.sizes` (from a contributor, pull request
  [\#4](https://github.com/diogro/evolqg/issues/4)) corrects the
  between-group variances for sampling error of the means. When `NULL`
  (default) results are unchanged. `tol` drops eigenvalues below it from
  the regression (default `NULL`, none dropped), and `plot = FALSE`
  skips building the ggplot (default `TRUE`).
- [`TreeDriftTest()`](https://diogro.github.io/evolqg/reference/TreeDriftTest.md):
  `plot = FALSE` skips building the per-node plots (default `TRUE`).
- [`JackKnifeMINT()`](https://diogro.github.io/evolqg/reference/MINT.md):
  `parallel` runs the jackknife samples through a registered foreach
  backend. `...` is now ignored (it used to be passed to
  [`plyr::raply()`](https://rdrr.io/pkg/plyr/man/raply.html)).
- [`MantelModTest()`](https://diogro.github.io/evolqg/reference/MantelModTest.md):
  `perm.matrix` takes a precomputed permutation matrix.
- `LocalShapeVariables(verbose = TRUE)`: progress is reported with
  [`message()`](https://rdrr.io/r/base/message.html) (it used
  `cat`/`print` and an always-on progress bar).
- `MultiMahalanobis(parallel)` is kept but ignored.

## evolqg 0.4-3

CRAN release: 2026-09-24

- Use `\doi{}` markup in the `ratones` documentation.
