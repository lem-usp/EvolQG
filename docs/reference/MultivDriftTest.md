# Multivariate genetic drift test for 2 populations

This function estimates populations evolving through drift from an
ancestral population, given an effective population size, number of
generations separating them and the ancestral G-matrix. It calculates
the magnitude of morphological divergence expected and compare it to the
observed magnitude of morphological change.

## Usage

``` r
MultivDriftTest(
  population1,
  population2,
  G,
  Ne,
  generations,
  iterations = 1000
)
```

## Arguments

- population1:

  data.frame with original measurements for the ancestral population

- population2:

  data.frame with original measurements for the derived population

- G:

  ancestral G matrix. It can also be a posterior sample of the matrix,
  either a traits x traits x draws array (as in
  `stanimal::fit_draws(fit)$G`) or an `mcmc_sample`. See Details.

- Ne:

  effective population size estimated for the populations

- generations:

  time in generations separating both populations

- iterations:

  number of simulations to perform

## Value

list with the 95 drift and the range of the observed magnitude of
morphological change

## Details

For a posterior sample of `G`, the uncertainty in `G` is propagated
through the simulation: each of the `iterations` replicates is simulated
with its own draw of `G`, chosen at random from the sample (without
repeats when there are at least as many draws as iterations, with
repeats otherwise). The expected drift is then the distribution of the
divergence integrated over the posterior of `G`, which is the null a
Bayesian analysis wants, and the result has the same form (and cost) as
for a single matrix. A per-draw result would need `iterations`
replicates for each of thousands of draws and does not answer the
question of how large the divergence is expected to be given what is
known about `G`. The replicates share the random numbers with a
single-matrix call: if every draw of the sample is the same matrix, the
result is the same as the one for that matrix with the same seed.

## Note

Each trait is estimated independently.

## References

Hohenlohe, P.A ; Arnold, S.J. (2008). MIPod: a hypothesis testing
framework for microevolutionary inference from patterns of divergence.
American Naturalist, 171(3), 366-385. doi: 10.1086/527498

## Author

Ana Paula Assis

## Examples

``` r
# \donttest{
data(dentus)
A <- dentus[dentus$species== "A",-5]
B <- dentus[dentus$species== "B",-5]
G <- cov(A)
MultivDriftTest(A, B, G, Ne = 1000, generations = 250)
#> $`magnitude of morphological change expected through drift`
#>      2.5%     97.5% 
#> 0.2843048 1.8867355 
#> 
#> $`observed magnitude`
#> [1] 18.73899 19.41464
#> 

# a posterior sample of G: the null integrates over the draws
G.sample <- array(replicate(20, RandomMatrix(4, 1, 1, 5)), c(4, 4, 20))
MultivDriftTest(A, B, G.sample, Ne = 1000, generations = 250)
#> $`magnitude of morphological change expected through drift`
#>      2.5%     97.5% 
#> 0.4079178 3.3102179 
#> 
#> $`observed magnitude`
#> [1] 18.74741 19.44087
#> 
# }
```
