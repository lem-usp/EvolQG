# Posterior samples in the single matrix statistics -----------------------------

make_sample <- function(k = 4, n = 12, seed = 1) {
  local_seed(seed)
  names <- paste0("t", 1:k)
  array(replicate(n, RandomMatrix(k, 1, 1, 5)), c(k, k, n),
        dimnames = list(names, names, NULL))
}
as_first <- function(x) .as_mcmc_sample(x)
draw <- function(x, i) matrix(x[, , i], dim(x)[1], dimnames = dimnames(x)[1:2])

dir_funs <- list(Autonomy = Autonomy, ConditionalEvolvability = ConditionalEvolvability,
                 Constraints = Constraints, Evolvability = Evolvability,
                 Flexibility = Flexibility, Respondability = Respondability)

test_that("per-direction statistics return draws x directions with shared directions", {
  G <- make_sample()
  B <- .random_directions(4, 30)
  for (nm in names(dir_funs)) {
    f <- dir_funs[[nm]]
    out <- f(G, beta.mat = B)
    expect_equal(dim(out), c(12, 30), info = nm)
    expected <- t(sapply(1:12, function(i) f(draw(G, i), beta.mat = B)))
    expect_equal(out, expected, ignore_attr = TRUE, info = nm)
    # both layouts agree
    expect_equal(f(as_first(G), beta.mat = B), out, info = nm)
    # directions generated once and shared: seeded run equals one shared B
    local_seed(5)
    o1 <- f(G, iterations = 30)
    local_seed(5)
    B2 <- .random_directions(4, 30)
    expect_equal(o1, f(G, beta.mat = B2), info = nm)
  }
})

test_that("a vector beta.mat and a wrong beta.mat are handled", {
  G <- make_sample()
  b <- Normalize(rnorm(4))
  expect_equal(dim(Evolvability(G, beta.mat = b)), c(12, 1))
  expect_error(Evolvability(G, beta.mat = matrix(1, 3, 2)), "rows")
})

test_that("Pc1Percent, CalcEigenVar, CalcICV and CalcR2 give one value per draw", {
  G <- make_sample()
  expect_equal(Pc1Percent(G), sapply(1:12, function(i) Pc1Percent(draw(G, i))))
  expect_equal(Pc1Percent(as_first(G)), Pc1Percent(G))
  for (args in list(list(), list(sd = TRUE), list(rel = FALSE),
                    list(sd = TRUE, rel = FALSE, keep.positive = FALSE))) {
    out <- do.call(CalcEigenVar, c(list(G), args))
    expect_length(out, 12)
    expect_equal(out, sapply(1:12, function(i) do.call(CalcEigenVar, c(list(draw(G, i)), args))))
    expect_equal(do.call(CalcEigenVar, c(list(as_first(G)), args)), out)
  }
  expect_warning(icv <- CalcICV(G), "deprecated")
  suppressWarnings(expect_equal(icv, sapply(1:12, function(i) CalcICV(draw(G, i)))))
  expect_warning(r2 <- CalcR2(G), "deprecated")
  suppressWarnings(expect_equal(r2, sapply(1:12, function(i) CalcR2(draw(G, i)))))
  suppressWarnings(expect_equal(CalcR2(as_first(G)), r2))
})

test_that("deprecated and repeated warnings are given once for a sample", {
  G <- make_sample()
  w <- character()
  withCallingHandlers(CalcR2(G), warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_length(w, 1)
  w <- character()
  withCallingHandlers(CalcICV(G), warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_length(w, 1)
  # correlation matrices: one deprecation, one correlation warning
  Gc <- array(apply(G, 3, cov2cor), dim(G), dimnames = dimnames(G))
  w <- character()
  withCallingHandlers(CalcICV(Gc), warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_length(w, 2)
  expect_match(w[2], "12 of 12 draws")
  # the sample size correction is for matrices estimated from data
  expect_error(CalcEigenVar(G, sample = 30), "cannot be used with a posterior sample")
  expect_error(CalcEigenVar(as_first(G), sd = TRUE, sample = 30), "cannot be used with a posterior sample")
  expect_length(CalcEigenVar(draw(G, 1), sample = 30), 1)
})

test_that("non positive definite draws warn once", {
  G <- make_sample(k = 6, n = 10)
  ev <- eigen(G[, , 1]); ev$values[5:6] <- 0
  G[, , 1] <- ev$vectors %*% diag(ev$values) %*% t(ev$vectors)
  G[, , 2] <- G[, , 1]
  w <- character()
  withCallingHandlers({
    Autonomy(G, iterations = 20)
    MeanMatrixStatistics(G, iterations = 20)
    ConditionalEvolvability(G, iterations = 20)
  }, warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_length(w, 3)
  expect_true(all(grepl("of 10 draws", w)))
  expect_match(w[1], "in 2 of 10")
})

test_that("MeanMatrixStatistics on a sample matches the per-draw results", {
  G <- make_sample()
  B <- .random_directions(4, 50)
  for (opts in list(list(), list(include.R2 = TRUE, include.ICV = TRUE))) {
    out <- suppressWarnings(do.call(MeanMatrixStatistics, c(list(G, beta.mat = B), opts)))
    expected <- suppressWarnings(t(sapply(1:12, function(i)
      do.call(MeanMatrixStatistics, c(list(draw(G, i), beta.mat = B), opts)))))
    expect_equal(dim(out), dim(expected))
    expect_equal(colnames(out), colnames(expected))
    expect_equal(out, expected, ignore_attr = TRUE)
    expect_equal(suppressWarnings(do.call(MeanMatrixStatistics, c(list(as_first(G), beta.mat = B), opts))), out)
  }
  # shared directions: seeded run equals the run with the same beta.mat
  local_seed(3); o1 <- MeanMatrixStatistics(G, iterations = 50)
  local_seed(3); B3 <- .random_directions(4, 50)
  expect_equal(o1, MeanMatrixStatistics(G, beta.mat = B3))
})

test_that("MeanMatrixStatistics full.results on a sample", {
  G <- make_sample()
  B <- .random_directions(4, 50)
  expect_output(full <- MeanMatrixStatistics(G, beta.mat = B, full.results = TRUE), "critical value")
  expect_named(full, c("mean", "dist", "null.dist", "beta.mat"))
  expect_equal(full$mean, MeanMatrixStatistics(G, beta.mat = B))
  expect_equal(dim(full$dist), c(50, 6, 12))
  expect_equal(colnames(full$dist), c("respondability", "evolvability", "conditional.evolvability",
                                      "autonomy", "flexibility", "constraints"))
  single <- capture.output(s2 <- MeanMatrixStatistics(draw(G, 2), beta.mat = B, full.results = TRUE))
  expect_equal(full$dist[, , 2], s2$dist[, 1:6], ignore_attr = TRUE)
  expect_equal(full$null.dist, as.vector(s2$dist[, 7]))
})

test_that("a sample made with stanimal::fit_draws works", {
  skip_if_not_installed("stanimal")
  set.seed(1)
  k <- 5
  draws <- t(replicate(6, as.vector(RandomMatrix(k, 1, 1, 5))))
  colnames(draws) <- paste0("G[", rep(1:k, k), ",", rep(1:k, each = k), "]")
  fit <- try(stanimal::fit_draws(draws), silent = TRUE)
  skip_if(inherits(fit, "try-error"), "fit_draws does not accept a bare draws matrix")
  G <- fit$G
  expect_length(CalcEigenVar(G), 6)
  expect_length(Pc1Percent(G), 6)
  expect_equal(dim(Evolvability(G, iterations = 10)), c(6, 10))
  expect_equal(dim(MeanMatrixStatistics(G, iterations = 10)), c(6, 8))
  expect_error(MeanMatrixStatistics(fit), "whole fit")
})

test_that("errors for fit objects and bad shapes", {
  G <- make_sample()
  fit <- structure(list(G = G), class = "fit_draws")
  for (f in list(Evolvability, Autonomy, ConditionalEvolvability, Constraints, Flexibility,
                 Respondability, Pc1Percent, MeanMatrixStatistics, CalcEigenVar))
    expect_error(f(fit), "whole fit")
  suppressWarnings({ expect_error(CalcICV(fit), "whole fit"); expect_error(CalcR2(fit), "whole fit") })
  expect_error(Evolvability(array(1, c(3, 4, 5))), "not a sample")
})

test_that("single matrices and lists behave as before", {
  m <- cov(iris[, 1:4])
  local_seed(1); a <- MeanMatrixStatistics(m)
  expect_length(a, 8)
  expect_length(Evolvability(m, iterations = 10), 10)
})
