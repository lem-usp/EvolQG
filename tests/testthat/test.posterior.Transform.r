make_sample <- function(k, n, seed = 1) {
  set.seed(seed)
  nm <- paste0("t", 1:k)
  array(replicate(n, RandomMatrix(k, 1, 1, 5)), c(k, k, n), dimnames = list(nm, nm, NULL))
}
to_first <- function(x) structure(aperm(x, c(3, 1, 2)), class = "mcmc_sample")
draw <- function(x, i) matrix(x[, , i], dim(x)[1], dim(x)[1], dimnames = dimnames(x)[1:2])

test_that("RemoveSize works per draw, in both layouts", {
  G <- make_sample(4, 6)
  res <- RemoveSize(G)
  expect_equal(dim(res), dim(G))
  expect_equal(dimnames(res), dimnames(G))
  for (i in 1:6) expect_equal(res[, , i], RemoveSize(draw(G, i)))
  res.f <- RemoveSize(to_first(G))
  expect_s3_class(res.f, "mcmc_sample")
  expect_equal(unclass(res.f), unclass(to_first(res)))
  expect_error(RemoveSize(structure(list(G = G), class = "fit_draws")), "whole fit")
})

test_that("ExtendMatrix refuses a posterior sample", {
  G <- make_sample(11, 5, 2)
  expect_error(ExtendMatrix(G, ret.dim = 6), "does not take a posterior sample")
  expect_error(ExtendMatrix(to_first(G)), "does not take a posterior sample")
  expect_error(ExtendMatrix(structure(list(G = G), class = "fit_draws")), "whole fit")
  # a single matrix is extended as before
  expect_named(ExtendMatrix(draw(G, 1), ret.dim = 6), c("ExtMat", "var.grad", "eVals"))
})

test_that("MeanMatrix takes stanimal and mcmc_sample layouts", {
  G <- make_sample(4, 8, 3)
  m <- MeanMatrix(G)
  expect_equal(dim(m), c(4, 4))
  expect_equal(dimnames(m), dimnames(G)[1:2])
  expect_equal(MeanMatrix(to_first(G)), m)
  expect_equal(MeanMatrix(G[, , 1:2]), MeanMatrix(simplify2array(lapply(1:2, function(i) draw(G, i)))))
  expect_error(MeanMatrix(structure(list(G = G), class = "fit_draws")), "whole fit")
})

test_that("RelativeEigenanalysis works on samples", {
  x <- make_sample(4, 6, 4)
  y <- make_sample(4, 6, 5)
  for (sym in c(FALSE, TRUE)) {
    res <- RelativeEigenanalysis(x, y, symmetric = sym)
    expect_named(res, c("values", "vectors"))
    expect_equal(dim(res$values), c(6, 4))
    expect_equal(dim(res$vectors), c(4, 4, 6))
    for (i in 1:6) {
      one <- RelativeEigenanalysis(draw(x, i), draw(y, i), symmetric = sym)
      expect_equal(res$values[i, ], one$values)
      expect_equal(res$vectors[, , i], one$vectors)
    }
  }
  # sample / matrix and matrix / sample
  m <- draw(y, 1)
  r1 <- RelativeEigenanalysis(x, m)
  r2 <- RelativeEigenanalysis(m, x)
  for (i in 1:6) {
    expect_equal(r1$values[i, ], RelativeEigenanalysis(draw(x, i), m)$values)
    expect_equal(r2$values[i, ], RelativeEigenanalysis(m, draw(x, i))$values)
  }
  # layouts
  rf <- RelativeEigenanalysis(to_first(x), to_first(y))
  expect_s3_class(rf$vectors, "mcmc_sample")
  expect_equal(rf$values, RelativeEigenanalysis(x, y)$values)
  expect_equal(unclass(rf$vectors), unclass(to_first(RelativeEigenanalysis(x, y)$vectors)))
  expect_error(RelativeEigenanalysis(x, y[, , 1:3]), "same number of draws")
  expect_error(RelativeEigenanalysis(structure(list(G = x), class = "fit_draws"), y), "whole fit")
})

test_that("MatrixCompare gives the four correlations per draw", {
  x <- make_sample(5, 4, 6)
  y <- make_sample(5, 4, 7)
  set.seed(10)
  res <- MatrixCompare(x, y)
  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 16)
  expect_equal(names(res), c("draw", "correlation", "within.x", "within.y", ".id"))
  expect_equal(res$draw, rep(1:4, each = 4))
  expect_equal(res$.id, rep(c("RS", "Mantel", "Krz", "PCA"), 4))
  by.method <- function(r, m) r$correlation[r[[ncol(r)]] == m]
  # deterministic methods equal the single matrix functions
  expect_equal(by.method(res, "Krz"), sapply(1:4, function(i) KrzCor(draw(x, i), draw(y, i))[[1]]))
  expect_equal(by.method(res, "PCA"), sapply(1:4, function(i) PCAsimilarity(draw(x, i), draw(y, i))[[1]]))
  expect_equal(by.method(res, "Mantel"),
               sapply(1:4, function(i) MatrixCor(cov2cor(draw(x, i)), cov2cor(draw(y, i)))[[1]]))
  # random skewers: one set of vectors for all draws, the same as shared.vectors = TRUE
  set.seed(10)
  expect_equal(by.method(res, "RS"), RandomSkewers(x, y, shared.vectors = TRUE, baseline = FALSE))
  expect_equal(by.method(res, "RS"),
               sapply(1:4, function(i) RandomSkewers(draw(x, i), draw(y, i))[[1]]), tolerance = 0.02)
  # matrix against sample in both orders, layouts, id
  m <- draw(y, 1)
  set.seed(10); r2 <- MatrixCompare(x, m, id = "method")
  expect_equal(names(r2), c("draw", "correlation", "method"))
  expect_equal(by.method(r2, "Krz"), sapply(1:4, function(i) KrzCor(draw(x, i), m)[[1]]))
  set.seed(10); r3 <- MatrixCompare(m, x, id = "method")
  expect_equal(r3, r2)
  set.seed(10); rf <- MatrixCompare(to_first(x), to_first(y))
  expect_equal(rf, res)
  expect_error(MatrixCompare(x, y[, , 1:2]), "same number of draws")
  expect_error(MatrixCompare(structure(list(G = x), class = "fit_draws"), y), "whole fit")
})

test_that("PrintMatrix writes every draw of a sample", {
  x <- make_sample(3, 3, 8)
  f1 <- tempfile(fileext = ".csv")
  f2 <- tempfile(fileext = ".csv")
  f3 <- tempfile(fileext = ".csv")
  PrintMatrix(x, output.file = f1)
  PrintMatrix(lapply(1:3, function(i) draw(x, i)), output.file = f2)
  expect_equal(readLines(f1), readLines(f2))
  PrintMatrix(to_first(x), output.file = f3)
  expect_equal(readLines(f3), readLines(f1))
  expect_error(PrintMatrix(structure(list(G = x), class = "fit_draws"), output.file = f1), "whole fit")
})

test_that("stanimal::fit_draws samples work", {
  skip_if_not_installed("stanimal")
  set.seed(1)
  k <- 8
  nm <- paste0("t", 1:k)
  draws <- t(replicate(6, as.vector(RandomMatrix(k, 1, 1, 5))))
  colnames(draws) <- paste0("G[", rep(1:k, k), ",", rep(1:k, each = k), "]")
  fit <- try(stanimal::fit_draws(draws), silent = TRUE)
  skip_if(inherits(fit, "try-error"), "fit_draws does not accept a bare draws matrix")
  G <- fit$G
  expect_equal(dim(RemoveSize(G)), dim(G))
  expect_equal(dim(MeanMatrix(G)), c(k, k))
  expect_equal(dim(RelativeEigenanalysis(G, G)$values), c(6, k))
  expect_error(RemoveSize(fit), "whole fit")
})
