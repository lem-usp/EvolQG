# Posterior samples (stanimal layout and mcmc_sample) in the subspace functions

make_sample <- function(k = 4, n = 8, seed = 1) {
  set.seed(seed)
  array(replicate(n, RandomMatrix(k, 1, 1, 5)), c(k, k, n),
        dimnames = list(paste0("t", 1:k), paste0("t", 1:k), NULL))
}
to_first <- function(x) structure(aperm(x, c(3, 1, 2)), class = "mcmc_sample")
draw_list <- function(x, i) lapply(x, function(s) s[, , i])
fake_fit <- function(G) structure(list(G = G), class = "fit_draws")

pops <- list(popA = make_sample(seed = 1), popB = make_sample(seed = 2), popC = make_sample(seed = 3))
pops_first <- lapply(pops, to_first)
n <- 8

test_that("KrzSubspace on samples equals a loop over the draws", {
  res <- KrzSubspace(pops, k = 2)
  expect_equal(dim(res$k_eVals_H), c(n, 2))
  expect_equal(colnames(res$k_eVals_H), c("e1", "e2"))
  expect_equal(dim(res$k_eVec_H), c(4, 2, n))
  expect_equal(dim(res$k_angles), c(n, 3, 2))
  expect_equal(dimnames(res$k_angles)[[2]], names(pops))
  expect_equal(dim(res$H), c(4, 4, n))
  expect_equal(dimnames(res$H)[[1]], paste0("t", 1:4))
  for (i in c(1, 5, n)) {
    one <- KrzSubspace(draw_list(pops, i), k = 2)
    expect_equal(unname(res$k_eVals_H[i, ]), one$k_eVals_H)
    # eigenvectors are defined up to sign
    expect_equal(abs(colSums(unname(res$k_eVec_H[, , i]) * one$k_eVec_H)), c(1, 1))
    expect_equal(unname(res$H[, , i]), one$H)
    expect_equal(unname(res$k_angles[i, , ]), unname(as.matrix(one$k_angles[, -1])))
  }
  # the default k works as for matrices
  expect_equal(dim(KrzSubspace(pops)$k_eVals_H), c(n, 1))
})

test_that("KrzSubspace H_val matches the bootstrap quantity and feeds KrzSubspaceDataFrame", {
  res <- KrzSubspace(pops, k = 2)
  expect_equal(dim(res$H_val), c(n, 4))
  Hs <- lapply(1:n, function(i) KrzSubspace(draw_list(pops, i), 2)$H)
  expect_equal(res$H_val, evolqg:::.krz_H_val(pops, 2))
  df <- KrzSubspaceDataFrame(list(observed = res$H_val, random = res$H_val), n = 2)
  expect_equal(nrow(df), 4)
  # H_val sums to the trace of the average H over directions
  expect_equal(unname(rowSums(res$H_val)), vapply(Hs, function(h) sum(diag(h)), 0))
})

test_that("KrzSubspace layouts agree, and mixed layouts work", {
  a <- KrzSubspace(pops, k = 2)
  b <- KrzSubspace(pops_first, k = 2)
  expect_s3_class(b$H, "mcmc_sample")
  expect_equal(unname(a$k_eVals_H), unname(b$k_eVals_H))
  expect_equal(a$H_val, b$H_val)
  expect_equal(unname(a$H), unname(aperm(unclass(b$H), c(2, 3, 1))))
  m <- KrzSubspace(list(popA = pops$popA, popB = pops_first$popB, popC = pops$popC), k = 2)
  expect_equal(m$k_eVals_H, a$k_eVals_H)
})

test_that("KrzSubspace errors are helpful and the matrix interface is unchanged", {
  expect_error(KrzSubspace(list(pops$popA, pops$popB[, , 1:3])), "same number of draws")
  expect_error(KrzSubspace(fake_fit(pops$popA)), "whole fit")
  expect_error(KrzSubspace(list(pops$popA, pops$popB[, , 1])), "mixes samples")
  expect_error(KrzSubspace(pops$popA), "list with one sample per population")
  expect_error(KrzSubspace(pops, k = 9), "cannot be larger")
  one <- KrzSubspace(draw_list(pops, 1), 2)
  expect_named(one, c("H", "k_eVals_H", "k_eVec_H", "k_angles"))
  expect_equal(one$k_angles$.id, names(pops))
})

test_that("EigenTensorDecomposition keeps the array meaning and accepts mcmc_sample", {
  g <- pops$popA
  a <- EigenTensorDecomposition(g)
  expect_equal(length(a$values), n - 1)
  b <- EigenTensorDecomposition(to_first(g))
  expect_equal(unname(b$values), unname(a$values))
  expect_equal(unname(b$matrices), unname(a$matrices))
  expect_equal(unname(b$projection), unname(a$projection))
  expect_error(EigenTensorDecomposition(fake_fit(g)), "whole fit")
})

test_that("EigenTensorDecomposition of a list of samples is one decomposition per draw", {
  res <- EigenTensorDecomposition(pops)
  expect_named(res, c("draws", "values"))
  expect_length(res$draws, n)
  expect_equal(dim(res$values), c(n, 2))
  expect_equal(colnames(res$values), c("ET1", "ET2"))
  for (i in c(1, 4, n)) {
    one <- EigenTensorDecomposition(draw_list(pops, i))
    expect_equal(res$draws[[i]], one)
    expect_equal(unname(res$values[i, ]), one$values)
    expect_equal(rownames(res$draws[[i]]$projection), names(pops))
  }
  expect_equal(res$values, EigenTensorDecomposition(pops_first)$values)
  expect_error(EigenTensorDecomposition(list(pops$popA, pops$popB[, , 1:3])), "same number of draws")
  expect_error(EigenTensorDecomposition(list(pops$popA, pops$popB[, , 1])), "mixes samples")
  expect_error(EigenTensorDecomposition(list(G = pops$popA, x = 1) |> structure(class = "fit_draws")),
               "whole fit")
  no.proj <- EigenTensorDecomposition(pops, return.projection = FALSE)
  expect_null(no.proj$draws[[1]]$projection)
})

test_that("ProjectMatrix on a sample returns draws x coordinates", {
  etd <- EigenTensorDecomposition(simplify2array(lapply(pops, MeanMatrix)))
  g <- pops$popA
  res <- ProjectMatrix(g, etd)
  expect_equal(dim(res), c(n, 2))
  expect_equal(colnames(res), colnames(etd$projection))
  for (i in c(1, n)) expect_equal(unname(res[i, ]), unname(ProjectMatrix(g[, , i], etd)))
  expect_equal(res, ProjectMatrix(to_first(g), etd))
  expect_equal(ProjectMatrix(g[, , 1], etd), ProjectMatrix(g, etd)[1, ])
  expect_error(ProjectMatrix(fake_fit(g), etd), "whole fit")
  # the single-coordinate case keeps its shape
  etd1 <- EigenTensorDecomposition(simplify2array(lapply(pops[1:2], MeanMatrix)))
  expect_equal(dim(ProjectMatrix(g, etd1)), c(n, 1))
})

test_that("RevertMatrix on a matrix of values returns a sample", {
  etd <- EigenTensorDecomposition(simplify2array(lapply(pops, MeanMatrix)))
  vals <- matrix(c(-1, 0, 1, 0.5, 1, -2), 3)
  res <- RevertMatrix(vals, etd)
  expect_equal(dim(res), c(4, 4, 3))
  expect_equal(dimnames(res)[[1]], paste0("t", 1:4))
  for (i in 1:3) expect_equal(res[, , i], RevertMatrix(vals[i, ], etd))
  expect_equal(RevertMatrix(vals, etd, scaled = FALSE)[, , 2],
               RevertMatrix(vals[2, ], etd, scaled = FALSE))
  # round trip with ProjectMatrix
  g <- pops$popA
  scores <- ProjectMatrix(g, etd)
  back <- RevertMatrix(scores, etd, scaled = FALSE)
  expect_equal(ProjectMatrix(back, etd), scores)
  # one row and plain vectors behave as before
  expect_equal(dim(RevertMatrix(vals[1, , drop = FALSE], etd)), c(4, 4))
  expect_equal(RevertMatrix(vals[1, , drop = FALSE], etd), RevertMatrix(vals[1, ], etd))
  expect_equal(RevertMatrix(0.5, etd), RevertMatrix(c(0.5, 0), etd))
  expect_warning(res3 <- RevertMatrix(cbind(vals, 1), etd), "More scores")
  expect_equal(res3, res)
  expect_equal(dim(RevertMatrix(vals[, 1, drop = FALSE], etd)), c(4, 4, 3))
  expect_error(RevertMatrix(fake_fit(vals), etd), "whole fit")
})

test_that("RSProjection and PlotRSprojection accept a list of samples", {
  arr <- array(unlist(lapply(1:n, function(i) unlist(draw_list(pops, i))), use.names = FALSE),
               c(4, 4, 3, n), dimnames = list(paste0("t", 1:4), paste0("t", 1:4), names(pops), NULL))
  set.seed(10); a <- RSProjection(arr, p = 0.5, num.vectors = 200)
  set.seed(10); b <- RSProjection(pops, p = 0.5, num.vectors = 200)
  set.seed(10); d <- RSProjection(pops_first, p = 0.5, num.vectors = 200)
  expect_equal(b, a)
  expect_equal(d, a)
  expect_equal(colnames(b$cov.projection), names(pops))
  expect_equal(dim(b$cov.projection), c(n, 3, 200))
  expect_equal(rownames(b$eig.R$vectors), paste0("t", 1:4))
  skip_if(!is.list(b$eig.R), "no significant vectors in this draw")
  expect_s3_class(PlotRSprojection(b, pops), "ggplot")
  expect_equal(PlotRSprojection(b, pops)$data, PlotRSprojection(a, arr)$data)
  expect_error(RSProjection(list(pops$popA, pops$popB[, , 1:3])), "same number of draws")
  expect_error(RSProjection(list(pops$popA, pops$popB[, , 1])), "mixes samples")
  expect_error(RSProjection(fake_fit(pops$popA)), "whole fit")
  expect_error(RSProjection(pops$popA), "list with one sample per population")
  expect_error(PlotRSprojection(b, fake_fit(pops$popA)), "whole fit")
})

test_that("samples from stanimal::fit_draws work", {
  skip_if_not_installed("stanimal")
  fd <- function(seed) {
    s <- make_sample(seed = seed)
    m <- t(apply(s, 3, as.vector))
    colnames(m) <- sprintf("G[%d,%d]", rep(1:4, 4), rep(1:4, each = 4))
    stanimal_fit_draws(m, traits = paste0("t", 1:4))
  }
  ds <- lapply(1:3, fd)
  post <- list(popA = ds[[1]]$G, popB = ds[[2]]$G, popC = ds[[3]]$G)
  expect_equal(unname(KrzSubspace(post, 2)$k_eVals_H), unname(KrzSubspace(pops, 2)$k_eVals_H))
  expect_equal(EigenTensorDecomposition(post)$values, EigenTensorDecomposition(pops)$values)
  expect_equal(dim(RSProjection(post, 0.5, 50)$cov.projection), c(n, 3, 50))
  expect_error(KrzSubspace(ds[[1]]), "whole fit")
  # a single sample is decomposed as m matrices, as before
  expect_equal(EigenTensorDecomposition(post$popA)$values, EigenTensorDecomposition(pops$popA)$values)
})

test_that("RSProjection accepts populations without names", {
  set.seed(7)
  arr <- array(replicate(60, RandomMatrix(4, 1, 1, 5)), c(4, 4, 3, 20))
  res <- suppressWarnings(RSProjection(arr, p = 0.8, num.vectors = 50))
  expect_s3_class(res, "rs_proj")
  pops <- lapply(1:3, function(i) arr[, , i, ])
  set.seed(3); from.list <- suppressWarnings(RSProjection(pops, p = 0.8, num.vectors = 50))
  set.seed(3); from.array <- suppressWarnings(RSProjection(arr, p = 0.8, num.vectors = 50))
  expect_equal(from.list$projection, from.array$projection)
})

test_that("KrzSubspace on samples: parallel blocks equal the serial run", {
  skip_if_not_installed("doParallel")
  skip_on_cran()
  skip_on_os("windows")
  set.seed(11)
  pops <- lapply(1:3, function(i) array(replicate(23, RandomMatrix(6)), c(6, 6, 23)))
  serial <- KrzSubspace(pops, k = 2)
  doParallel::registerDoParallel(cores = 2)
  on.exit(foreach::registerDoSEQ())
  par <- KrzSubspace(pops, k = 2, parallel = TRUE)
  expect_equal(par, serial)
})

test_that("KrzSubspace on samples handles one retained dimension and all of them", {
  set.seed(12)
  pops <- lapply(1:2, function(i) array(replicate(5, RandomMatrix(4)), c(4, 4, 5)))
  for (k in c(1, 4)) {
    res <- KrzSubspace(pops, k = k)
    one <- KrzSubspace(lapply(pops, function(x) x[, , 3]), k = k)
    expect_equal(unname(res$H[, , 3]), unname(one$H))
    expect_equal(unname(res$k_eVals_H[3, ]), unname(one$k_eVals_H))
    # angles near zero are only accurate to about sqrt(machine precision)
    expect_equal(matrix(res$k_angles[3, , ], 2, k), unname(as.matrix(one$k_angles[, -1, drop = FALSE])),
                 tolerance = 1e-4)
  }
})
