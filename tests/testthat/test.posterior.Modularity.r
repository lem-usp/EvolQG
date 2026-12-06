mod_sample <- function(k, n, seed = 1) {
  set.seed(seed)
  nm <- paste0("t", 1:k)
  array(replicate(n, cov2cor(RandomMatrix(k, 1, 1, 5))), c(k, k, n), dimnames = list(nm, nm, NULL))
}
mod_first <- function(x) structure(aperm(x, c(3, 1, 2)), class = "mcmc_sample")
mod_draw <- function(x, i) matrix(x[, , i], dim(x)[1], dim(x)[1], dimnames = dimnames(x)[1:2])
mod_fit <- function(x) structure(list(corrG = x), class = "fit_draws")
mod_hyp <- matrix(c(1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1), 8)
mod_hyp1 <- CreateHypotMatrix(mod_hyp)[[1]]

test_that("CalcAVG works per draw, in both layouts", {
  x <- mod_sample(8, 7)
  for (mhi in c(TRUE, FALSE)) {
    res <- CalcAVG(mod_hyp1, x, MHI = mhi)
    expect_equal(dim(res), c(7, 3))
    expect_equal(colnames(res), names(CalcAVG(mod_hyp1, mod_draw(x, 1), MHI = mhi)))
    for (i in 1:7) expect_equal(res[i, ], CalcAVG(mod_hyp1, mod_draw(x, i), MHI = mhi))
    expect_equal(CalcAVG(mod_hyp1, mod_first(x), MHI = mhi), res)
  }
  res <- CalcAVG(mod_hyp1, x, MHI = FALSE, landmark.dim = 2)
  expect_equal(colnames(res)[4], "AVG within landmark")
  for (i in 1:7) expect_equal(res[i, ], CalcAVG(mod_hyp1, mod_draw(x, i), MHI = FALSE, landmark.dim = 2))
  expect_error(CalcAVG(mod_hyp1, mod_fit(x)), "whole fit")
  expect_error(CalcAVG(mod_hyp1 * 2, x), "binary")
})

test_that("MantelModTest default method on a sample", {
  x <- mod_sample(8, 6)
  res <- MantelModTest(mod_hyp1, x)
  expect_equal(colnames(res), c("rho", "AVG+", "AVG-", "AVG Ratio"))
  expect_equal(dim(res), c(6, 4))
  for (i in 1:6) {
    one <- MantelModTest(mod_hyp1, mod_draw(x, i), permutations = 0)
    expect_equal(res[i, ], one[c("rho", "AVG+", "AVG-", "AVG Ratio")])
  }
  expect_equal(MantelModTest(mod_hyp1, mod_first(x)), res)
  # permutations on request: one shared set, so a loop with the same set agrees
  set.seed(3)
  pm <- .mantel_permutations(8, 50)
  withp <- MantelModTest(mod_hyp1, x, permutations = 50, perm.matrix = pm)
  expect_equal(colnames(withp), c("rho", "Probability", "AVG+", "AVG-", "AVG Ratio"))
  for (i in 1:6) expect_equal(withp[i, ], MantelModTest(mod_hyp1, mod_draw(x, i), 50, perm.matrix = pm))
  set.seed(4); a <- MantelModTest(mod_hyp1, x, permutations = 50)
  set.seed(4); b <- MantelModTest(mod_hyp1, mod_first(x), permutations = 50)
  expect_equal(a, b)
  # MHI and landmarks
  mhi <- MantelModTest(mod_hyp1, x, MHI = TRUE)
  expect_equal(colnames(mhi)[4], "MHI")
  expect_equal(mhi[3, ], MantelModTest(mod_hyp1, mod_draw(x, 3), permutations = 0, MHI = TRUE)[colnames(mhi)])
  lm <- MantelModTest(mod_hyp1, x, landmark.dim = 2)
  one <- MantelModTest(mod_hyp1, mod_draw(x, 2), permutations = 1, landmark.dim = 2)
  expect_equal(lm[2, ], one[colnames(lm)])
  lmp <- MantelModTest(mod_hyp1, x, permutations = 20, landmark.dim = 2)
  expect_equal(dim(lmp), c(6, 6))
  expect_true(all(lmp[, "Probability"] > 0 & lmp[, "Probability"] <= 1))
  expect_error(MantelModTest(mod_hyp1, mod_fit(x)), "whole fit")
  expect_error(MantelModTest(mod_hyp1 * 2, x), "binary")
})

test_that("MantelModTest still behaves as before for one matrix", {
  set.seed(1)
  m <- mod_draw(mod_sample(8, 2), 1)
  set.seed(2); a <- MantelModTest(mod_hyp1, m)
  expect_named(a, c("rho", "Probability", "AVG+", "AVG-", "AVG Ratio"))
  set.seed(2); expect_equal(MantelModTest(mod_hyp1, m, 1000), a)
})

test_that("MantelModTest list method on a sample", {
  x <- mod_sample(8, 5)
  hyps <- CreateHypotMatrix(mod_hyp)
  res <- MantelModTest(hyps, x)
  expect_type(res, "list")
  expect_length(res, length(hyps))
  expect_equal(names(res), names(hyps))
  for (h in seq_along(hyps)) {
    expect_equal(dim(res[[h]]), c(5, 4))
    expect_equal(res[[h]], suppressWarnings(MantelModTest(hyps[[h]], x)))
  }
  expect_equal(suppressWarnings(MantelModTest(hyps, mod_first(x))), suppressWarnings(MantelModTest(hyps, x)))
  # one warning per hypothesis at most, not one per draw
  w <- testthat::capture_warnings(MantelModTest(hyps, x))
  expect_lte(length(w), length(hyps))
  set.seed(5); a <- suppressWarnings(MantelModTest(hyps, x, permutations = 30))
  expect_equal(colnames(a[[1]])[2], "Probability")
  expect_error(MantelModTest(hyps, mod_fit(x)), "whole fit")
})

test_that("TestModularity returns a long data frame for a sample", {
  x <- mod_sample(8, 5)
  res <- suppressWarnings(TestModularity(x, mod_hyp))
  expect_s3_class(res, "data.frame")
  expect_equal(colnames(res), c("draw", "hypothesis", "rho", "AVG+", "AVG-", "AVG Ratio"))
  expect_equal(dim(res), c(5 * 4, 6))
  expect_equal(res$draw, rep(1:5, each = 4))
  expect_equal(res$hypothesis, rep(c("1", "2", "3", "Full Integration"), 5))
  for (i in c(1, 4)) {
    one <- suppressWarnings(TestModularity(mod_draw(x, i), mod_hyp, permutations = 0))
    r <- res[res$draw == i, ]
    expect_equal(r$rho, one$rho)
    expect_equal(r[["AVG Ratio"]], one[["AVG Ratio"]])
  }
  expect_equal(suppressWarnings(TestModularity(mod_first(x), mod_hyp)), res)
  set.seed(1); p <- suppressWarnings(TestModularity(x, mod_hyp, permutations = 20))
  expect_equal(colnames(p)[3:4], c("rho", "Probability"))
  set.seed(1); p2 <- suppressWarnings(TestModularity(mod_first(x), mod_hyp, permutations = 20))
  expect_equal(p, p2)
  # single partition vector: a draws x statistics matrix
  v <- TestModularity(x, mod_hyp[, 1])
  expect_equal(dim(v), c(5, 4))
  expect_error(TestModularity(mod_fit(x), mod_hyp), "whole fit")
})

test_that("MINT works on a sample", {
  x <- mod_sample(8, 6)
  colnames(mod_hyp) <- c("a", "b", "c")
  res <- MINT(x, mod_hyp)
  expect_named(res, c("gamma_rank", "corrected.gamma", "raw.gamma", "best_per_draw",
                      "best_summary", "Modularity_hypothesis"))
  n.comb <- ncol(res$corrected.gamma)
  expect_equal(dim(res$corrected.gamma), c(6, n.comb))
  expect_equal(nrow(res$gamma_rank), 6 * n.comb)
  expect_equal(colnames(res$gamma_rank), c("draw", ".id", ".n", "rank", "corrected.gamma", "raw.gamma"))
  expect_equal(sum(res$best_summary$prob_best), 1)
  for (i in c(1, 5)) {
    one <- suppressWarnings(MINT(mod_draw(x, i), mod_hyp))$gamma_rank
    r <- res$gamma_rank[res$gamma_rank$draw == i, ]
    expect_equal(r$.id, one$.id)
    expect_equal(r$corrected.gamma, one$corrected.gamma)
    expect_equal(r$rank, one$rank)
    expect_equal(res$best_per_draw[i], one$.id[1])
    expect_equal(unname(res$raw.gamma[i, one$.id]), one$raw.gamma)
  }
  expect_equal(MINT(mod_first(x), mod_hyp), res)
  expect_error(MINT(x, mod_hyp, significance = TRUE, sample.size = 50), "not available")
  expect_error(MINT(x, mod_hyp[, 1:2], significance = FALSE)[[1]], NA)
  expect_error(MINT(mod_fit(x), mod_hyp), "whole fit")
  # a covariance sample is accepted without warnings, as for one matrix
  expect_silent(MINT(x * 3, mod_hyp))
})

test_that("stanimal::fit_draws samples work", {
  skip_if_not_installed("stanimal")
  set.seed(1)
  k <- 8
  draws <- t(replicate(6, as.vector(cov2cor(RandomMatrix(k, 1, 1, 5)))))
  colnames(draws) <- paste0("corrG[", rep(1:k, k), ",", rep(1:k, each = k), "]")
  fit <- try(stanimal::fit_draws(draws), silent = TRUE)
  skip_if(inherits(fit, "try-error"), "fit_draws does not accept a bare draws matrix")
  x <- fit$corrG
  skip_if(is.null(x), "no corrG in fit_draws")
  expect_equal(dim(CalcAVG(mod_hyp1, x)), c(6, 3))
  expect_equal(dim(MantelModTest(mod_hyp1, x)), c(6, 4))
  expect_equal(nrow(suppressWarnings(TestModularity(x, mod_hyp))), 24)
  expect_true(is.list(MINT(x, mod_hyp)))
  expect_error(CalcAVG(mod_hyp1, fit), "whole fit")
})
