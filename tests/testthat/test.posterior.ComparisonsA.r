# Posterior samples in KrzCor, MantelCor, MatrixCor, PCAsimilarity and RandomSkewers.

make_array <- function(k = 4, n = 6, seed = 1, cor = FALSE) {
  set.seed(seed)
  nm <- paste0("t", seq_len(k))
  a <- array(replicate(n, { m <- RandomMatrix(k, 1, 1, 5); if (cor) cov2cor(m) else m }),
             c(k, k, n), dimnames = list(nm, nm, NULL))
  a
}
as_mcmc <- function(a) { b <- aperm(a, c(3, 1, 2)); class(b) <- "mcmc_sample"; b }
draw <- function(a, i) { m <- a[, , i]; dimnames(m) <- dimnames(a)[1:2]; m }
# the diagonal of a list-of-samples result holds the within-sample baseline
off_diag <- function(m) { m <- unname(m); diag(m) <- 0; m }

# function, arguments passed to every call, name of the single statistic
cmp_fns <- list(
  KrzCor = list(f = KrzCor, args = list(), loop = function(x, y) KrzCor(x, y)[["krz"]]),
  PCAsimilarity = list(f = PCAsimilarity, args = list(),
                       loop = function(x, y) PCAsimilarity(x, y)[["PCAsimilarity"]]),
  MatrixCor = list(f = MatrixCor, args = list(),
                   loop = function(x, y) MatrixCor(cov2cor(x), cov2cor(y))[["correlations"]]),
  MantelCor = list(f = MantelCor, args = list(),
                   loop = function(x, y) MatrixCor(cov2cor(x), cov2cor(y))[["correlations"]])
)

for (nm in names(cmp_fns)) {
  fn <- cmp_fns[[nm]]
  test_that(paste(nm, "pairs two samples draw by draw, in either layout"), {
    a <- make_array(seed = 1); b <- make_array(seed = 2)
    res <- fn$f(a, b)
    expect_type(res, "double")
    expect_length(res, 6)
    expect_equal(as.numeric(res), vapply(1:6, function(i) fn$loop(draw(a, i), draw(b, i)), numeric(1)))
    expect_equal(res, fn$f(as_mcmc(a), as_mcmc(b)))
    expect_equal(res, fn$f(as_mcmc(a), b))
    expect_equal(res, fn$f(a, as_mcmc(b)))
  })
  test_that(paste(nm, "sample against a matrix, in either order"), {
    a <- make_array(seed = 1)
    y <- RandomMatrix(4, 1, 1, 5)
    dimnames(y) <- dimnames(a)[1:2]
    res <- fn$f(a, y)
    expect_s3_class(res, "data.frame")
    expect_equal(nrow(res), 6)
    expect_equal(res[[2]], vapply(1:6, function(i) fn$loop(draw(a, i), y), numeric(1)))
    expect_equal(res, fn$f(as_mcmc(a), y))
    expect_equal(fn$f(y, a), res)
    expect_equal(fn$f(y, as_mcmc(a)), res)
  })
  test_that(paste(nm, "errors on mismatched draws, fits and a missing cov.y"), {
    a <- make_array(n = 6); b <- make_array(n = 5, seed = 2)
    expect_error(fn$f(a, b))
    expect_error(fn$f(as_mcmc(a), b))
    fit <- structure(list(G = a, E = a), class = "fit_draws")
    expect_error(fn$f(fit, a), "whole fit")
    expect_error(fn$f(a, fit), "whole fit")
    expect_error(fn$f(fit), "whole fit")
    expect_error(fn$f(a), "supply")
  })
  test_that(paste(nm, "list of samples gives the per-draw list comparison"), {
    a <- make_array(seed = 1); b <- make_array(seed = 2); c3 <- make_array(seed = 3)
    res <- fn$f(list(p1 = a, p2 = b, p3 = c3))
    expect_equal(dim(res), c(3, 3, 6))
    expect_equal(dimnames(res), list(c("p1", "p2", "p3"), c("p1", "p2", "p3"), NULL))
    # entry [j, i] (j > i) is the comparison of populations j and i at that draw
    expect_equal(res[2, 1, ], as.numeric(fn$f(a, b)))
    expect_equal(res[3, 1, ], as.numeric(fn$f(a, c3)))
    expect_equal(res[3, 2, ], as.numeric(fn$f(b, c3)))
    expect_true(all(res[upper.tri(res[, , 1])] == 0))
    expect_equal(res, fn$f(list(p1 = as_mcmc(a), p2 = b, p3 = as_mcmc(c3))))
    # a matrix or a sample as cov.y: draws x populations
    y <- draw(make_array(seed = 9), 1)
    r2 <- fn$f(list(p1 = a, p2 = b), y)
    expect_equal(dim(r2), c(6, 2))
    expect_equal(colnames(r2), c("p1", "p2"))
    expect_equal(r2[, "p1"], fn$f(a, y)[[2]])
    r3 <- fn$f(list(p1 = a, p2 = b), c3)
    expect_equal(r3[, "p2"], as.numeric(fn$f(b, c3)))
    expect_error(fn$f(list(a, make_array(n = 5)), y), "same number of draws")
    expect_error(fn$f(list(a, b), make_array(n = 5)), "same number of draws")
    expect_error(fn$f(list(fit_draws = a), structure(list(G = a), class = "fit_draws")), "whole fit")
  })
}

test_that("KrzCor and PCAsimilarity keep trait names, ret.dim and repeat.vector in the list path", {
  a <- make_array(k = 6, seed = 1); b <- make_array(k = 6, seed = 2)
  expect_equal(as.numeric(KrzCor(a, b, ret.dim = 2)),
               vapply(1:6, function(i) KrzCor(draw(a, i), draw(b, i), ret.dim = 2)[["krz"]], numeric(1)))
  expect_equal(as.numeric(PCAsimilarity(a, b, ret.dim = 2)),
               vapply(1:6, function(i) PCAsimilarity(draw(a, i), draw(b, i), ret.dim = 2)[["PCAsimilarity"]], numeric(1)))
  r <- KrzCor(list(a, b), ret.dim = 2, repeat.vector = c(0.9, 0.8))
  expect_equal(r[1, 1, ], rep(0.9, 6))
  expect_equal(r[2, 2, ], rep(0.8, 6))
  expect_equal(dimnames(r)[[1]], c("1", "2"))
})

test_that("list-of-samples results equal the list method run draw by draw", {
  a <- make_array(seed = 1); b <- make_array(seed = 2); c3 <- make_array(seed = 3)
  res <- KrzCor(list(a, b, c3))
  for (i in c(1, 6)) {
    one <- KrzCor(list(draw(a, i), draw(b, i), draw(c3, i)))
    expect_equal(off_diag(res[, , i]), off_diag(one))
  }
  res <- PCAsimilarity(list(a, b, c3))
  one <- PCAsimilarity(list(draw(a, 3), draw(b, 3), draw(c3, 3)))
  expect_equal(off_diag(res[, , 3]), off_diag(one))
})

test_that("MatrixCor does not warn once per draw, and MantelCor keeps skipping the permutation test", {
  a <- make_array(seed = 1); b <- make_array(seed = 2)
  expect_no_warning(MatrixCor(a, b))
  expect_no_warning(MatrixCor(a, draw(b, 1)))
  expect_no_warning(MatrixCor(list(a, b)))
  # a degenerate draw gives NaN correlations: one warning at most for the whole sample
  a2 <- a; a2[1, 1, ] <- 0
  w <- 0
  withCallingHandlers(MatrixCor(list(a2, b), draw(b, 1)),
                      warning = function(cnd) { w <<- w + 1; invokeRestart("muffleWarning") })
  expect_lte(w, 1)
  # no probability, and permutations is ignored
  expect_equal(MantelCor(a, b, permutations = 10), MantelCor(a, b))
  expect_equal(MantelCor(a, b), MatrixCor(a, b))
  # plain matrices still warn for non-correlation input
  expect_warning(MatrixCor(draw(a, 1), draw(b, 1)), "correlation matrices")
})

test_that("mcmc_sample between-sample values are unchanged", {
  a <- make_array(seed = 1); b <- make_array(seed = 2)
  ma <- as_mcmc(a); mb <- as_mcmc(b)
  expect_equal(as.numeric(KrzCor(ma, mb)),
               vapply(1:6, function(i) KrzCor(draw(a, i), draw(b, i))[["krz"]], numeric(1)))
  y <- draw(b, 1)
  df <- KrzCor(ma, y)
  expect_equal(names(df), c(".id", "krz"))
  expect_equal(df$.id, as.character(1:6))
  expect_error(KrzCor(ma, as_mcmc(make_array(n = 5))), "same size")
})

test_that("RandomSkewers pairs samples, in both layouts, with the seeded per-draw vectors", {
  a <- make_array(seed = 1); b <- make_array(seed = 2)
  set.seed(5); res <- RandomSkewers(a, b, num.vectors = 50)
  set.seed(5); loop <- vapply(1:6, function(i)
    RandomSkewers(draw(a, i), draw(b, i), num.vectors = 50)[["correlation"]], numeric(1))
  expect_equal(as.numeric(res), loop)
  set.seed(5); expect_equal(RandomSkewers(as_mcmc(a), as_mcmc(b), num.vectors = 50), res)
  set.seed(5); expect_equal(RandomSkewers(as_mcmc(a), b, num.vectors = 50), res)
  y <- draw(b, 1)
  set.seed(5); df <- RandomSkewers(a, y, num.vectors = 50)
  expect_equal(names(df), c(".id", "correlation", "probability", "correlation_sd"))
  expect_equal(nrow(df), 6)
  set.seed(5); expect_equal(RandomSkewers(y, a, num.vectors = 50), df)
  set.seed(5); expect_equal(RandomSkewers(as_mcmc(a), y, num.vectors = 50), df)
})

test_that("RandomSkewers shared.vectors uses one set of vectors for all draws", {
  a <- make_array(seed = 1); b <- make_array(seed = 2)
  set.seed(3); res <- RandomSkewers(as_mcmc(a), as_mcmc(b), num.vectors = 200, shared.vectors = TRUE)
  expect_length(res, 6)
  set.seed(3); s <- matrix(rnorm(4 * 200), 4, 200)
  unit <- function(x) x / rep(sqrt(colSums(x^2)), each = nrow(x))
  manual <- vapply(1:6, function(i)
    mean(colSums(unit(draw(a, i) %*% s) * unit(draw(b, i) %*% s))), numeric(1))
  expect_equal(as.numeric(res), manual)
  # identical draws give identical values only when the vectors are shared
  same <- array(draw(a, 1), c(4, 4, 6))
  expect_equal(length(unique(RandomSkewers(same, same, num.vectors = 50, shared.vectors = TRUE))), 1)
  set.seed(3); df <- RandomSkewers(as_mcmc(a), draw(b, 1), num.vectors = 200, shared.vectors = TRUE)
  expect_equal(names(df), c(".id", "correlation", "probability", "correlation_sd"))
  expect_equal(nrow(df), 6)
})

test_that("RandomSkewers list of samples shares vectors across draws and populations", {
  a <- make_array(seed = 1); b <- make_array(seed = 2); c3 <- make_array(seed = 3)
  set.seed(4); res <- RandomSkewers(list(p1 = a, p2 = b, p3 = c3), num.vectors = 100)
  expect_equal(dim(res), c(3, 3, 6))
  expect_equal(dimnames(res)[[1]], c("p1", "p2", "p3"))
  # draw i equals the list method with the same vectors
  set.seed(4); one <- RandomSkewers(list(p1 = draw(a, 2), p2 = draw(b, 2), p3 = draw(c3, 2)),
                                    num.vectors = 100)
  expect_equal(off_diag(res[, , 2]), off_diag(one$correlations))
  # one set of vectors: identical populations are identical in every draw
  same <- array(draw(a, 1), c(4, 4, 3))
  r <- RandomSkewers(list(x = same, y = same), num.vectors = 20)
  expect_equal(r[2, 1, ], rep(1, 3))
  y <- draw(b, 1)
  r2 <- RandomSkewers(list(p1 = a, p2 = b), y, num.vectors = 100)
  expect_equal(dim(r2), c(6, 2))
  expect_error(RandomSkewers(list(a, make_array(n = 5)), num.vectors = 10), "same number of draws")
})

test_that("a stanimal fit_draws sample works in all five functions", {
  skip_if_not_installed("stanimal")
  skip_if_not_installed("posterior")
  set.seed(1)
  k <- 4; n <- 8
  idx <- expand.grid(i = 1:k, j = 1:k)
  mk <- function(nm) {
    m <- t(vapply(1:n, function(i) c(RandomMatrix(k, 1, 1, 5)), numeric(k * k)))
    colnames(m) <- sprintf("%s[%d,%d]", nm, idx$i, idx$j)
    m
  }
  d <- stanimal::fit_draws(posterior::as_draws_matrix(cbind(mk("G"), mk("E"))))
  expect_equal(dim(d$G), c(k, k, n))
  expect_length(KrzCor(d$G, d$E), n)
  expect_length(PCAsimilarity(d$G, d$E), n)
  expect_length(MatrixCor(d$G, d$E), n)
  expect_length(MantelCor(d$G, d$E), n)
  expect_length(RandomSkewers(d$G, d$E, num.vectors = 20), n)
  expect_equal(dim(KrzCor(list(G = d$G, E = d$E))), c(2, 2, n))
  expect_equal(KrzCor(d$G, d$E), KrzCor(as_mcmc(d$G), as_mcmc(d$E)))
  expect_error(KrzCor(d, d$E), "whole fit")
  expect_error(RandomSkewers(d$G, d), "whole fit")
})
