# Posterior samples in KrzProjection, MatrixDistance, DeltaZCorr and SRD ------------

cb_sample <- function(k = 5, n = 8, seed = 1) {
  local_seed(seed)
  names <- paste0("t", 1:k)
  array(replicate(n, RandomMatrix(k, 1, 1, 5)), c(k, k, n),
        dimnames = list(names, names, NULL))
}
cb_first <- function(x) .as_mcmc_sample(x)
cb_draw <- function(x, i) matrix(x[, , i], dim(x)[1], dimnames = dimnames(x)[1:2])
cb_fit <- function(G) structure(list(G = G), class = "fit_draws")

test_that("KrzProjection stacks total variation and per-PC values", {
  X <- cb_sample(seed = 1); Y <- cb_sample(seed = 2); m <- cb_draw(Y, 1)
  out <- KrzProjection(X, Y)
  expect_named(out, c("total.variation", "per.PC"))
  expect_length(out$total.variation, 8)
  expect_equal(dim(out$per.PC), c(8, 2))
  loop <- lapply(1:8, function(i) KrzProjection(cb_draw(X, i), cb_draw(Y, i)))
  expect_equal(as.numeric(out$total.variation), vapply(loop, function(r) r$total.variation, 1))
  expect_equal(out$per.PC, do.call(rbind, lapply(loop, function(r) unname(r$per.PC))),
               ignore_attr = TRUE)
  # more retained dimensions
  out3 <- KrzProjection(X, Y, ret.dim.1 = 3, ret.dim.2 = 2)
  expect_equal(dim(out3$per.PC), c(8, 3))
  expect_equal(colnames(out3$per.PC), as.character(1:3))
  l3 <- KrzProjection(cb_draw(X, 4), cb_draw(Y, 4), 3, 2)
  expect_equal(out3$total.variation[4], l3$total.variation)
  # asymmetry: (sample, matrix) projects the draws onto the matrix
  sm <- KrzProjection(X, m)
  ms <- KrzProjection(m, X)
  expect_equal(sm$total.variation, vapply(1:8, function(i) KrzProjection(cb_draw(X, i), m)$total.variation, 1))
  expect_equal(ms$total.variation, vapply(1:8, function(i) KrzProjection(m, cb_draw(X, i))$total.variation, 1))
  expect_false(isTRUE(all.equal(sm$total.variation, ms$total.variation)))
  # layouts agree
  expect_equal(KrzProjection(cb_first(X), cb_first(Y)), out)
  expect_equal(KrzProjection(X, cb_first(Y)), out)
  # errors
  expect_error(KrzProjection(X, cb_sample(n = 5)), "same number of draws")
  expect_error(KrzProjection(cb_fit(X), Y), "whole fit")
  expect_error(KrzProjection(X, cb_fit(Y)), "whole fit")
  expect_error(KrzProjection(cb_fit(X)), "whole fit")
})

test_that("KrzProjection list method runs once per draw on a list of samples", {
  A <- cb_sample(seed = 3, n = 4); B <- cb_sample(seed = 4, n = 4); C <- cb_sample(seed = 5, n = 4)
  out <- KrzProjection(list(a = A, b = B, c = C))
  expect_length(out, 4)
  for (i in 1:4)
    expect_equal(out[[i]], KrzProjection(list(a = cb_draw(A, i), b = cb_draw(B, i), c = cb_draw(C, i))))
  expect_equal(dimnames(out[[1]]), list(c("a", "b", "c"), c("a", "b", "c")))
  # against a sample of references, and a single matrix
  ref <- cb_sample(seed = 6, n = 4)
  out2 <- KrzProjection(list(A, B), ref)
  expect_equal(out2[[3]], KrzProjection(list(cb_draw(A, 3), cb_draw(B, 3)), cb_draw(ref, 3)))
  m <- RandomMatrix(5)
  expect_equal(KrzProjection(list(A, B), m, full.results = TRUE)[[2]],
               KrzProjection(list(cb_draw(A, 2), cb_draw(B, 2)), m, full.results = TRUE))
  expect_equal(KrzProjection(list(cb_first(A), cb_first(B), cb_first(C))), unname(out), ignore_attr = TRUE)
  expect_error(KrzProjection(list(A, cb_sample(n = 3))), "same number of draws")
  expect_error(KrzProjection(list(A, B), cb_sample(n = 3)), "same number of draws")
  expect_error(KrzProjection(cb_fit(A)), "whole fit")
})

test_that("RiemannDist, OverlapDist and MatrixDistance give one distance per draw", {
  X <- cb_sample(seed = 1); Y <- cb_sample(seed = 2); m <- cb_draw(Y, 1)
  r <- RiemannDist(X, Y)
  expect_length(r, 8)
  expect_equal(as.numeric(r), vapply(1:8, function(i) RiemannDist(cb_draw(X, i), cb_draw(Y, i)), 1))
  expect_equal(RiemannDist(X, m), vapply(1:8, function(i) RiemannDist(cb_draw(X, i), m), 1))
  expect_equal(RiemannDist(m, X), vapply(1:8, function(i) RiemannDist(m, cb_draw(X, i)), 1))
  expect_equal(RiemannDist(cb_first(X), cb_first(Y)), r)
  expect_equal(MatrixDistance(X, Y, "RiemannDist"), r)
  expect_equal(MatrixDistance(cb_first(X), Y, "RiemannDist"), r)
  expect_error(RiemannDist(X, cb_sample(n = 3)), "same number of draws")
  expect_error(RiemannDist(cb_fit(X), Y), "whole fit")
  expect_error(MatrixDistance(cb_fit(X), Y, "RiemannDist"), "whole fit")
  expect_error(MatrixDistance(X, cb_sample(n = 3), "RiemannDist"), "same number of draws")

  # Overlap: random vectors drawn once and shared by every draw
  local_seed(7)
  o <- OverlapDist(X, Y, iterations = 200)
  expect_length(o, 8)
  local_seed(7)
  z <- matrix(rnorm(200 * 5), 200, byrow = TRUE)
  expect_equal(as.numeric(o), vapply(1:8, function(i) OverlapDist(cb_draw(X, i), cb_draw(Y, i), 200, z = z), 1))
  # the shared vectors reproduce a seeded single-matrix call
  local_seed(7)
  single <- OverlapDist(cb_draw(X, 1), cb_draw(Y, 1), iterations = 200)
  expect_equal(o[1], single)
  local_seed(7); o2 <- OverlapDist(cb_first(X), cb_first(Y), iterations = 200)
  expect_equal(o2, o)
  local_seed(7); o3 <- MatrixDistance(X, Y, "OverlapDist", iterations = 200)
  expect_equal(o3, o)
  local_seed(7); o4 <- OverlapDist(X, m, iterations = 200)
  expect_equal(o4, vapply(1:8, function(i) OverlapDist(cb_draw(X, i), m, 200, z = z), 1))
  local_seed(7); o5 <- OverlapDist(m, X, iterations = 200)
  expect_equal(o5, vapply(1:8, function(i) OverlapDist(m, cb_draw(X, i), 200, z = z), 1))
  expect_error(OverlapDist(X, cb_sample(n = 3), iterations = 50), "same number of draws")
  expect_error(OverlapDist(X, cb_fit(Y), iterations = 50), "whole fit")
  # single matrices are unchanged
  local_seed(8); a <- OverlapDist(cb_draw(X, 1), cb_draw(Y, 1), 100)
  local_seed(8); b <- OverlapDist(cb_draw(X, 1), cb_draw(Y, 1), 100)
  expect_equal(a, b)
})

test_that("MatrixDistance list method works on lists of samples", {
  A <- cb_sample(seed = 3, n = 4); B <- cb_sample(seed = 4, n = 4); C <- cb_sample(seed = 5, n = 4)
  out <- MatrixDistance(list(a = A, b = B, c = C), distance = "RiemannDist")
  expect_length(out, 4)
  for (i in 1:4)
    expect_equal(out[[i]], MatrixDistance(list(a = cb_draw(A, i), b = cb_draw(B, i), c = cb_draw(C, i)),
                                          distance = "RiemannDist"))
  # with a reference sample
  ref <- cb_sample(seed = 6, n = 4)
  out2 <- MatrixDistance(list(a = A, b = B), ref, "RiemannDist")
  expect_length(out2, 4)
  expect_equal(out2[[3]], MatrixDistance(list(a = cb_draw(A, 3), b = cb_draw(B, 3)), cb_draw(ref, 3),
                                         "RiemannDist"))
  m <- cb_draw(ref, 1)
  expect_length(MatrixDistance(list(A, B), m, "RiemannDist"), 4)
  # Overlap: shared vectors across draws and pairs
  local_seed(9)
  ov <- MatrixDistance(list(a = A, b = B), distance = "OverlapDist", iterations = 100)
  local_seed(9)
  z <- matrix(rnorm(100 * 5), 100, byrow = TRUE)
  expect_equal(ov[[2]], MatrixDistance(list(a = cb_draw(A, 2), b = cb_draw(B, 2)),
                                       distance = "OverlapDist", iterations = 100, z = z))
  expect_equal(MatrixDistance(list(cb_first(A), cb_first(B), cb_first(C)), distance = "RiemannDist"),
               unname(out), ignore_attr = TRUE)
  expect_error(MatrixDistance(list(A, cb_sample(n = 3)), distance = "RiemannDist"), "same number of draws")
  expect_error(MatrixDistance(cb_fit(A), distance = "RiemannDist"), "whole fit")
})

test_that("DeltaZCorr compares sample draws with shared skewers", {
  X <- cb_sample(seed = 1); Y <- cb_sample(seed = 2); m <- cb_draw(Y, 1)
  local_seed(3)
  skewers <- matrix(rnorm(5 * 4), 5, 4, dimnames = list(NULL, paste0("s", 1:4)))
  out <- DeltaZCorr(X, Y, skewers)
  expect_equal(dim(out), c(8, 4))
  expect_equal(colnames(out), paste0("s", 1:4))
  expect_equal(out, t(sapply(1:8, function(i) DeltaZCorr(cb_draw(X, i), cb_draw(Y, i), skewers))),
               ignore_attr = TRUE)
  expect_equal(DeltaZCorr(cb_first(X), cb_first(Y), skewers), out)
  expect_equal(DeltaZCorr(X, cb_first(Y), skewers), out)
  one <- DeltaZCorr(X, Y, skewers[, 1])
  expect_length(one, 8)
  expect_null(dim(one))
  expect_equal(one, unname(out[, 1]))
  expect_equal(DeltaZCorr(X, m, skewers), t(sapply(1:8, function(i) DeltaZCorr(cb_draw(X, i), m, skewers))),
               ignore_attr = TRUE)
  expect_equal(DeltaZCorr(m, X, skewers), t(sapply(1:8, function(i) DeltaZCorr(m, cb_draw(X, i), skewers))),
               ignore_attr = TRUE)
  expect_error(DeltaZCorr(X, cb_sample(n = 3), skewers), "same number of draws")
  expect_error(DeltaZCorr(cb_fit(X), Y, skewers), "whole fit")
  expect_error(DeltaZCorr(X, Y, skewers[1:4, ]), "one row per trait")
})

test_that("DeltaZCorr list method works on lists of samples", {
  A <- cb_sample(seed = 3, n = 4); B <- cb_sample(seed = 4, n = 4); C <- cb_sample(seed = 5, n = 4)
  local_seed(3)
  skewers <- matrix(rnorm(5 * 3), 5, 3)
  out <- DeltaZCorr(list(a = A, b = B, c = C), skewers = skewers)
  expect_length(out, 4)
  expect_equal(dim(out[[1]]), c(3, 3, 3))
  for (i in 1:4)
    expect_equal(out[[i]], DeltaZCorr(list(a = cb_draw(A, i), b = cb_draw(B, i), c = cb_draw(C, i)),
                                      skewers = skewers))
  ref <- cb_sample(seed = 6, n = 4)
  o2 <- DeltaZCorr(list(A, B), ref, skewers)
  expect_equal(o2[[2]], DeltaZCorr(list(cb_draw(A, 2), cb_draw(B, 2)), cb_draw(ref, 2), skewers))
  o1 <- DeltaZCorr(list(a = A, b = B), skewers = skewers[, 1])
  expect_equal(o1[[3]], DeltaZCorr(list(a = cb_draw(A, 3), b = cb_draw(B, 3)), skewers = skewers[, 1]))
  expect_error(DeltaZCorr(list(A, cb_sample(n = 3)), skewers = skewers), "same number of draws")
  expect_error(DeltaZCorr(cb_fit(A), skewers = skewers), "whole fit")
})

test_that("SRD on samples returns stacked scores and one SRD object per draw", {
  X <- cb_sample(seed = 1); Y <- cb_sample(seed = 2); m <- cb_draw(Y, 1)
  local_seed(11)
  out <- SRD(X, Y, iterations = 60)
  expect_s3_class(out, "SRD_sample")
  expect_s3_class(out, "SRD")
  expect_equal(dim(out$scores), c(8, 5))
  expect_equal(colnames(out$scores), paste0("t", 1:5))
  for (nm in c("lower", "upper", "sd", "pc1", "divergent"))
    expect_equal(dim(out[[nm]]), c(8, 5), info = nm)
  expect_length(out$draws, 8)
  expect_equal(rownames(out$summary), paste0("t", 1:5))
  expect_equal(colnames(out$summary), c("ARC", "IC-", "median", "IC+", "SD", "prob.divergent"))
  expect_equal(out$summary[, "ARC"], colMeans(out$scores))
  expect_equal(out$summary[, "prob.divergent"], colMeans(out$divergent))
  # per draw equals SRD on the matrices with the shared random vectors
  local_seed(11)
  skewers <- .srd_skewers(5, 60)
  for (i in c(1, 5, 8)) {
    ref <- SRD(cb_draw(X, i), cb_draw(Y, i), skewers = skewers)
    expect_equal(out$draws[[i]], ref)
    expect_equal(out$scores[i, ], ref$output[, "ARC"])
    expect_equal(out$divergent[i, ], ref$model$code, ignore_attr = TRUE)
  }
  # the same vectors reproduce a seeded single-matrix call
  local_seed(11)
  expect_equal(out$draws[[1]], SRD(cb_draw(X, 1), cb_draw(Y, 1), iterations = 60))
  # layouts, sample/matrix, matrix/sample
  local_seed(11); expect_equal(SRD(cb_first(X), cb_first(Y), iterations = 60), out)
  local_seed(11); sm <- SRD(X, m, iterations = 60)
  expect_equal(sm$draws[[4]], SRD(cb_draw(X, 4), m, skewers = skewers))
  local_seed(11); ms <- SRD(m, X, iterations = 60)
  expect_equal(ms$draws[[4]], SRD(m, cb_draw(X, 4), skewers = skewers))
  # a user supplied set of random vectors
  expect_equal(SRD(X, Y, skewers = skewers), out)
  # errors
  expect_error(SRD(X, cb_sample(n = 3), iterations = 60), "same number of draws")
  expect_error(SRD(cb_fit(X), Y), "whole fit")
  expect_error(SRD(X, Y, iterations = 5), "twice the number of traits")
})

test_that("plot works on an SRD sample result", {
  X <- cb_sample(seed = 1); Y <- cb_sample(seed = 2)
  local_seed(11)
  out <- SRD(X, Y, iterations = 60)
  pdf(NULL); on.exit(dev.off())
  expect_no_error(plot(out))
  expect_equal(rownames(out$output), paste0("t", 1:5))
  expect_true(all(out$model$code %in% c(0, 1)))
})

test_that("SRD list method runs once per draw on a list of samples", {
  A <- cb_sample(seed = 3, n = 3); B <- cb_sample(seed = 4, n = 3); C <- cb_sample(seed = 5, n = 3)
  local_seed(12)
  out <- SRD(list(a = A, b = B, c = C), iterations = 50)
  expect_length(out, 3)
  expect_equal(dim(out[[1]]), c(3, 3))
  local_seed(12)
  skewers <- .srd_skewers(5, 50)
  ref <- SRD(list(a = cb_draw(A, 2), b = cb_draw(B, 2), c = cb_draw(C, 2)), skewers = skewers)
  expect_equal(out[[2]], ref)
  expect_error(SRD(list(A, cb_sample(n = 2)), iterations = 50), "same number of draws")
  expect_error(SRD(cb_fit(A)), "whole fit")
})

test_that("single matrices and lists behave as before", {
  local_seed(1)
  m <- RandomMatrix(6); n <- RandomMatrix(6)
  a <- SRD(m, n, iterations = 50)
  local_seed(1); m <- RandomMatrix(6); n <- RandomMatrix(6)
  expect_s3_class(a, "SRD")
  expect_false(inherits(a, "SRD_sample"))
  expect_named(KrzProjection(m, n), c("total.variation", "per.PC"))
  expect_length(RiemannDist(m, n), 1)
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
  skewers <- matrix(rnorm(k * 3), k, 3)
  G2 <- G[, , 6:1]
  expect_length(KrzProjection(G, G)$total.variation, 6)
  expect_length(RiemannDist(G, G), 6)
  expect_length(OverlapDist(G, G, iterations = 50), 6)
  expect_equal(dim(DeltaZCorr(G, G, skewers)), c(6, 3))
  expect_equal(dim(SRD(G, G2, iterations = 50)$scores), c(6, k))
  expect_error(SRD(fit), "whole fit")
})
