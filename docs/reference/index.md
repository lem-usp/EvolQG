# Package index

## Estimating matrices

- [`CalculateMatrix()`](https://diogro.github.io/evolqg/reference/CalculateMatrix.md)
  : Calculate Covariance Matrix from a linear model fitted with lm()
- [`BayesianCalculateMatrix()`](https://diogro.github.io/evolqg/reference/BayesianCalculateMatrix.md)
  : Calculate Covariance Matrix from a linear model fitted with lm()
  using different estimators
- [`MeanMatrix()`](https://diogro.github.io/evolqg/reference/MeanMatrix.md)
  : Mean Covariance Matrix
- [`ExtendMatrix()`](https://diogro.github.io/evolqg/reference/ExtendMatrix.md)
  : Control Inverse matrix noise with Extension
- [`RemoveSize()`](https://diogro.github.io/evolqg/reference/RemoveSize.md)
  : Remove Size Variation

## Comparing matrices

- [`MatrixCompare()`](https://diogro.github.io/evolqg/reference/MatrixCompare.md)
  : Matrix Compare
- [`RandomSkewers()`](https://diogro.github.io/evolqg/reference/RandomSkewers.md)
  : Compare matrices via RandomSkewers
- [`MantelCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md)
  [`MatrixCor()`](https://diogro.github.io/evolqg/reference/MantelCor.md)
  : Compare matrices via Mantel Correlation
- [`KrzCor()`](https://diogro.github.io/evolqg/reference/KrzCor.md) :
  Compare matrices via Krzanowski Correlation
- [`KrzProjection()`](https://diogro.github.io/evolqg/reference/KrzProjection.md)
  : Compare matrices via Modified Krzanowski Correlation
- [`PCAsimilarity()`](https://diogro.github.io/evolqg/reference/PCAsimilarity.md)
  : Compare matrices using PCA similarity factor
- [`SRD()`](https://diogro.github.io/evolqg/reference/SRD.md)
  [`plot(`*`<SRD>`*`)`](https://diogro.github.io/evolqg/reference/SRD.md)
  : Compare matrices via Selection Response Decomposition
- [`DeltaZCorr()`](https://diogro.github.io/evolqg/reference/DeltaZCorr.md)
  : Compare matrices via the correlation between response vectors
- [`PCScoreCorrelation()`](https://diogro.github.io/evolqg/reference/PCScoreCorrelation.md)
  : PC Score Correlation Test
- [`RSProjection()`](https://diogro.github.io/evolqg/reference/RSProjection.md)
  [`PlotRSprojection()`](https://diogro.github.io/evolqg/reference/RSProjection.md)
  : Random Skewers projection
- [`MatrixDistance()`](https://diogro.github.io/evolqg/reference/MatrixDistance.md)
  : Matrix distance
- [`RiemannDist()`](https://diogro.github.io/evolqg/reference/RiemannDist.md)
  : Matrix Riemann distance
- [`OverlapDist()`](https://diogro.github.io/evolqg/reference/OverlapDist.md)
  : Distribution overlap distance
- [`summary(`*`<posterior_comparison>`*`)`](https://diogro.github.io/evolqg/reference/posterior_comparison.md)
  [`print(`*`<posterior_comparison>`*`)`](https://diogro.github.io/evolqg/reference/posterior_comparison.md)
  [`` `[`( ``*`<posterior_comparison>`*`)`](https://diogro.github.io/evolqg/reference/posterior_comparison.md)
  : Comparison of two posterior samples of matrices

## Common subspaces and eigentensors

- [`KrzSubspace()`](https://diogro.github.io/evolqg/reference/KrzSubspace.md)
  : Krzanowski common subspaces analysis
- [`KrzSubspaceBootstrap()`](https://diogro.github.io/evolqg/reference/KrzSubspaceBootstrap.md)
  : Quasi-Bayesian Krzanowski subspace comparison
- [`KrzSubspaceDataFrame()`](https://diogro.github.io/evolqg/reference/KrzSubspaceDataFrame.md)
  : Extract confidence intervals from KrzSubspaceBootstrap
- [`PlotKrzSubspace()`](https://diogro.github.io/evolqg/reference/PlotKrzSubspace.md)
  : Plot KrzSubspace boostrap comparison
- [`EigenTensorDecomposition()`](https://diogro.github.io/evolqg/reference/EigenTensorDecomposition.md)
  : Eigentensor Decomposition
- [`ProjectMatrix()`](https://diogro.github.io/evolqg/reference/ProjectMatrix.md)
  : Project Covariance Matrix
- [`RevertMatrix()`](https://diogro.github.io/evolqg/reference/RevertMatrix.md)
  : Revert Matrix
- [`RelativeEigenanalysis()`](https://diogro.github.io/evolqg/reference/RelativeEigenanalysis.md)
  : Relative Eigenanalysis

## Integration and modularity

- [`MeanMatrixStatistics()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md)
  [`Autonomy()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md)
  [`ConditionalEvolvability()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md)
  [`Constraints()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md)
  [`Evolvability()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md)
  [`Flexibility()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md)
  [`Pc1Percent()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md)
  [`Respondability()`](https://diogro.github.io/evolqg/reference/MeanMatrixStatistics.md)
  : Calculate mean values for various matrix statistics
- [`CalcR2()`](https://diogro.github.io/evolqg/reference/CalcR2.md) :
  Mean Squared Correlations
- [`CalcR2CvCorrected()`](https://diogro.github.io/evolqg/reference/CalcR2CvCorrected.md)
  : Corrected integration value
- [`CalcICV()`](https://diogro.github.io/evolqg/reference/CalcICV.md) :
  Calculates the ICV of a covariance matrix.
- [`CalcEigenVar()`](https://diogro.github.io/evolqg/reference/CalcEigenVar.md)
  : Integration measure based on eigenvalue dispersion
- [`CalcAVG()`](https://diogro.github.io/evolqg/reference/CalcAVG.md) :
  Calculates mean correlations within- and between-modules
- [`TestModularity()`](https://diogro.github.io/evolqg/reference/TestModularity.md)
  : Test modularity hypothesis
- [`MantelModTest()`](https://diogro.github.io/evolqg/reference/MantelModTest.md)
  : Test single modularity hypothesis using Mantel correlation
- [`MINT()`](https://diogro.github.io/evolqg/reference/MINT.md)
  [`JackKnifeMINT()`](https://diogro.github.io/evolqg/reference/MINT.md)
  : Modularity and integration analysis tool
- [`CreateHypotMatrix()`](https://diogro.github.io/evolqg/reference/CreateHypotMatrix.md)
  : Creates binary correlation matrices
- [`Partition2HypotMatrix()`](https://diogro.github.io/evolqg/reference/Partition2HypotMatrix.md)
  : Create binary hypothesis

## Repeatability and sampling error

- [`AlphaRep()`](https://diogro.github.io/evolqg/reference/AlphaRep.md)
  : Alpha repeatability
- [`BootstrapRep()`](https://diogro.github.io/evolqg/reference/BootstrapRep.md)
  : Bootstrap analysis via resampling
- [`MonteCarloRep()`](https://diogro.github.io/evolqg/reference/MonteCarloRep.md)
  : Parametric repeatabilities with covariance or correlation matrices
- [`CalcRepeatability()`](https://diogro.github.io/evolqg/reference/CalcRepeatability.md)
  : Parametric per trait repeatabilities
- [`BootstrapStat()`](https://diogro.github.io/evolqg/reference/BootstrapStat.md)
  : Non-Parametric population samples and statistic comparison
- [`MonteCarloStat()`](https://diogro.github.io/evolqg/reference/MonteCarloStat.md)
  : Parametric population samples with covariance or correlation
  matrices
- [`BootstrapR2()`](https://diogro.github.io/evolqg/reference/BootstrapR2.md)
  : R2 confidence intervals by bootstrap resampling
- [`MonteCarloR2()`](https://diogro.github.io/evolqg/reference/MonteCarloR2.md)
  : R2 confidence intervals by parametric sampling
- [`Rarefaction()`](https://diogro.github.io/evolqg/reference/Rarefaction.md)
  : Rarefaction analysis via resampling
- [`RarefactionStat()`](https://diogro.github.io/evolqg/reference/RarefactionStat.md)
  : Non-Parametric rarefacted population samples and statistic
  comparison
- [`PlotRarefaction()`](https://diogro.github.io/evolqg/reference/PlotRarefaction.md)
  : Plot Rarefaction analysis

## Drift and phylogeny

- [`DriftTest()`](https://diogro.github.io/evolqg/reference/DriftTest.md)
  : Test drift hypothesis
- [`MultivDriftTest()`](https://diogro.github.io/evolqg/reference/MultivDriftTest.md)
  : Multivariate genetic drift test for 2 populations
- [`TreeDriftTest()`](https://diogro.github.io/evolqg/reference/TreeDriftTest.md)
  : Drift test along phylogeny
- [`PlotTreeDriftTest()`](https://diogro.github.io/evolqg/reference/PlotTreeDriftTest.md)
  : Plot results from TreeDriftTest
- [`PhyloW()`](https://diogro.github.io/evolqg/reference/PhyloW.md) :
  Calculates ancestral states of some statistic
- [`PhyloCompare()`](https://diogro.github.io/evolqg/reference/PhyloCompare.md)
  : Compares sister groups
- [`PhyloMantel()`](https://diogro.github.io/evolqg/reference/PhyloMantel.md)
  : Mantel test with phylogenetic permutations

## Local shape variables

- [`LocalShapeVariables()`](https://diogro.github.io/evolqg/reference/LocalShapeVariables.md)
  : Local Shape Variables
- [`JacobianArray()`](https://diogro.github.io/evolqg/reference/JacobianArray.md)
  : Local Jacobian calculation
- [`Center2MeanJacobianFast()`](https://diogro.github.io/evolqg/reference/Center2MeanJacobianFast.md)
  : Centered jacobian residuals
- [`Rotate2MidlineMatrix()`](https://diogro.github.io/evolqg/reference/Rotate2MidlineMatrix.md)
  : Midline rotate
- [`TPS()`](https://diogro.github.io/evolqg/reference/TPS.md) : TPS
  transform

## Random matrices and utilities

- [`RandomMatrix()`](https://diogro.github.io/evolqg/reference/RandomMatrix.md)
  : Random matrices for tests
- [`RandCorr()`](https://diogro.github.io/evolqg/reference/RandCorr.md)
  : Random correlation matrix
- [`Normalize()`](https://diogro.github.io/evolqg/reference/Normalize.md)
  [`Norm()`](https://diogro.github.io/evolqg/reference/Normalize.md) :
  Normalize and Norm
- [`MultiMahalanobis()`](https://diogro.github.io/evolqg/reference/MultiMahalanobis.md)
  : Calculate Mahalonabis distance for many vectors
- [`PrintMatrix()`](https://diogro.github.io/evolqg/reference/PrintMatrix.md)
  : Print Matrix to file
- [`ComparisonMap()`](https://diogro.github.io/evolqg/reference/ComparisonMap.md)
  : Generic Comparison Map functions for creating parallel list methods
  Internal functions for making eficient comparisons.
- [`SingleComparisonMap()`](https://diogro.github.io/evolqg/reference/SingleComparisonMap.md)
  : Generic Single Comparison Map functions for creating parallel list
  methods Internal functions for making efficient comparisons.

## Data

- [`dentus`](https://diogro.github.io/evolqg/reference/dentus.md) :
  Example multivariate data set
- [`dentus.tree`](https://diogro.github.io/evolqg/reference/dentus.tree.md)
  : Tree for dentus example species
- [`ratones`](https://diogro.github.io/evolqg/reference/ratones.md) :
  Linear distances for five mouse lines

## Package

- [`evolqg`](https://diogro.github.io/evolqg/reference/evolqg.md)
  [`evolqg-package`](https://diogro.github.io/evolqg/reference/evolqg.md)
  : EvolQG
