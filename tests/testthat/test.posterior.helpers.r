# The shared layout helpers in R/PosteriorSample.R and the whole-fit guard.

make_sample <- function(k = 4, n = 7) {
  array(replicate(n, RandomMatrix(k, 1, 1, 5)), c(k, k, n),
        dimnames = list(paste0("t", 1:k), paste0("t", 1:k), NULL))
}

test_that("the two layouts are recognised and convert both ways", {
  set.seed(1)
  s <- make_sample()
  m <- evolqg:::.as_mcmc_sample(s)
  expect_s3_class(m, "mcmc_sample")
  expect_equal(evolqg:::.sample_layout(s), "draws_last")
  expect_equal(evolqg:::.sample_layout(m), "draws_first")
  expect_equal(evolqg:::.n_draws(s), 7)
  expect_equal(evolqg:::.n_draws(m), 7)
  expect_identical(evolqg:::.sample_list(s), evolqg:::.sample_list(m))
  expect_identical(evolqg:::.restore_sample(evolqg:::.sample_list(s), s), s)
  expect_identical(evolqg:::.restore_sample(evolqg:::.sample_list(m), m), m)
})

test_that("as many draws as traits is resolved by the symmetric slices", {
  set.seed(2)
  s <- make_sample(4, 4)
  expect_equal(evolqg:::.sample_layout(s), "draws_last")
  expect_equal(evolqg:::.sample_layout(unclass(evolqg:::.as_mcmc_sample(s))), "draws_first")
})

test_that("an array that is not a sample of square matrices is an error", {
  expect_error(evolqg:::.sample_layout(array(0, c(2, 3, 4))), "square matrices")
})

test_that("a whole fit, or a list of fits, is refused with a hint", {
  fit <- structure(list(G = make_sample(), E = make_sample()), class = "fit_draws")
  expect_error(CalcEigenVar(fit), "whole fit.*\\$G")
  expect_error(KrzCor(make_sample()[, , 1], fit), "whole fit")
  expect_error(RandomSkewers(make_sample()[, , 1], fit), "whole fit")
  expect_error(RiemannDist(fit, make_sample()[, , 1]), "whole fit")
  expect_error(KrzSubspace(list(A = fit, B = fit)), "cov.matrices\\$A.*whole fit")
  expect_error(KrzCor(list(fit, fit)), "cov.x\\[\\[1\\]\\].*whole fit")
})

test_that("a stanimal fit_draws object gives samples every layout helper accepts", {
  skip_if_not_installed("stanimal")
  k <- 3
  vars <- sprintf("G[%d,%d]", rep(1:k, k), rep(1:k, each = k))
  set.seed(3)
  draws <- t(replicate(12, as.vector(RandomMatrix(k, 1, 1, 5))))
  colnames(draws) <- vars
  d <- stanimal::fit_draws(cbind(draws, `colnames<-`(draws, sub("G", "E", vars))),
                           traits = c("a", "b", "c"))
  expect_equal(evolqg:::.sample_layout(d$G), "draws_last")
  expect_length(CalcEigenVar(d$G), 12)
  expect_equal(dimnames(RemoveSize(d$G)), dimnames(d$G))
  expect_error(CalcEigenVar(d), "whole fit")
})

test_that("two samples are compared with a within-sample baseline", {
  set.seed(4)
  x <- make_sample(5, 20); y <- make_sample(5, 20)
  rot <- function(s) s[, , c(11:20, 1:10)]
  expect_equal(evolqg:::.rotate_sample(x), rot(x))
  expect_equal(unclass(evolqg:::.rotate_sample(evolqg:::.as_mcmc_sample(x))),
               unclass(evolqg:::.as_mcmc_sample(rot(x))))
  expect_null(evolqg:::.rotate_sample(x[, , 1, drop = FALSE]))

  krz <- KrzCor(x, y)
  expect_s3_class(krz, "posterior_comparison")
  expect_true(is.numeric(krz))
  plain <- KrzCor(x, y, baseline = FALSE)
  expect_null(attributes(plain))
  expect_equal(as.numeric(krz), plain)
  expect_equal(mean(krz), mean(plain))
  expect_equal(attr(krz, "within.x"), KrzCor(x, rot(x), baseline = FALSE))
  expect_equal(attr(krz, "within.y"), KrzCor(y, rot(y), baseline = FALSE))
  expect_null(attributes(krz[1:3]))
  expect_equal(KrzCor(evolqg:::.as_mcmc_sample(x), y), krz)

  s <- summary(krz)
  expect_equal(rownames(s), c("between", "within.x", "within.y", "difference"))
  difference <- plain - (attr(krz, "within.x") + attr(krz, "within.y")) / 2
  expect_equal(s["difference", "mean"], mean(difference))
  expect_equal(attr(s, "prob"), mean(difference < 0))
  expect_output(print(krz), "KrzCor between two posterior samples, 20 draws")

  # a sample against one matrix has no baseline, and a single draw has none
  expect_s3_class(KrzCor(x, y[, , 1]), "data.frame")
  expect_null(attributes(KrzCor(x[, , 1, drop = FALSE], y[, , 1, drop = FALSE])))
})

test_that("every paired comparison carries the baseline, and distances read the other way", {
  set.seed(5)
  x <- make_sample(5, 12); y <- make_sample(5, 12)
  rot <- function(s) s[, , c(7:12, 1:6)]
  for (f in list(PCAsimilarity, MatrixCor, MantelCor)) {
    r <- f(x, y)
    expect_s3_class(r, "posterior_comparison")
    expect_equal(attr(r, "within.x"), f(x, rot(x), baseline = FALSE))
    expect_null(attributes(f(x, y, baseline = FALSE)))
  }
  set.seed(1); rs <- RandomSkewers(x, y, num.vectors = 100, shared.vectors = TRUE)
  expect_s3_class(rs, "posterior_comparison")
  set.seed(1); expect_equal(RandomSkewers(x, y, num.vectors = 100, shared.vectors = TRUE, baseline = FALSE),
                            as.numeric(rs))
  d <- RiemannDist(x, y)
  expect_equal(attr(d, "type"), "distance")
  expect_equal(attr(d, "within.y"), RiemannDist(y, rot(y), baseline = FALSE))
  difference <- as.numeric(d) - (attr(d, "within.x") + attr(d, "within.y")) / 2
  expect_equal(attr(summary(d), "prob"), mean(difference > 0))
  expect_equal(MatrixDistance(x, y, "RiemannDist"), d)
  expect_null(attributes(MatrixDistance(x, y, "RiemannDist", baseline = FALSE)))
  z <- matrix(rnorm(300 * 5), 300, 5)
  o <- OverlapDist(x, y, z = z)
  expect_equal(attr(o, "within.x"), OverlapDist(x, rot(x), z = z, baseline = FALSE))
  kp <- KrzProjection(x, y)
  expect_s3_class(kp$total.variation, "posterior_comparison")
  expect_equal(attr(kp$total.variation, "within.x"), KrzProjection(x, rot(x), baseline = FALSE)$total.variation)
  expect_null(attributes(RiemannDist(x, y[, , 1])))
})

test_that("a sample compared with itself is not different from its baseline", {
  set.seed(6)
  x <- make_sample(6, 200)
  half <- KrzCor(x[, , 1:100], x[, , 101:200])
  expect_lt(abs(summary(half)["difference", "mean"]), 0.05)
})

test_that("a list of samples has the baseline on the diagonal", {
  set.seed(7)
  pops <- list(a = make_sample(5, 10), b = make_sample(5, 10), c = make_sample(5, 10))
  rot <- function(s) s[, , c(6:10, 1:5)]
  for (f in list(KrzCor, PCAsimilarity, MatrixCor)) {
    r <- f(pops)
    expect_equal(r[2, 2, ], f(pops$b, rot(pops$b), baseline = FALSE))
    expect_equal(r[3, 1, ], f(pops$a, pops$c, baseline = FALSE))
    expect_true(all(apply(f(pops, baseline = FALSE), 3, diag) == 0))
  }
  r <- KrzCor(pops, repeat.vector = c(0.9, 0.8, 0.7))
  expect_equal(r[1, 1, ], rep(0.9, 10))
  expect_equal(dim(RandomSkewers(pops, num.vectors = 50)), c(3, 3, 10))
})

test_that("MatrixCompare adds the within-sample correlations for two samples", {
  set.seed(8)
  x <- make_sample(5, 6); y <- make_sample(5, 6)
  r <- MatrixCompare(x, y)
  krz <- KrzCor(x, y)
  expect_equal(r$within.x[r$.id == "Krz"], attr(krz, "within.x"))
  expect_equal(r$within.y[r$.id == "Krz"], attr(krz, "within.y"))
  expect_equal(names(MatrixCompare(x, y, baseline = FALSE)), c("draw", "correlation", ".id"))
  expect_equal(names(MatrixCompare(x, y[, , 1])), c("draw", "correlation", ".id"))
})
