# Posterior samples of the covariance matrix in the functions that combine a
# matrix with means or a phylogeny.

.evo_sample <- function(k = 4, n = 12, seed = 1) {
  set.seed(seed)
  tn <- paste0("t", seq_len(k))
  array(replicate(n, RandomMatrix(k, 1, 1, 5)), c(k, k, n), dimnames = list(tn, tn, NULL))
}
.evo_first <- function(x) .as_mcmc_sample(x)
.evo_slice <- function(x, i) x[, , i]
.evo_tree <- function() ape::read.tree(text = "(((a:1,b:1)n1:1,(c:1,d:1)n2:1)n3:1,(e:2,f:2)n4:1)root;")
.evo_tip_samples <- function(k = 3, n = 8) {
  out <- lapply(1:6, function(i) .evo_sample(k, n, seed = i))
  names(out) <- letters[1:6]
  out
}
.evo_means <- function(k, m = 6, seed = 5) { set.seed(seed); matrix(rnorm(m * k), m, k) }

test_that("DriftTest on a sample equals a loop over the draws", {
  W <- .evo_sample(5, 10)
  means <- .evo_means(5, 8)
  out <- DriftTest(means, W)
  expect_named(out, c("coefficients", "drift_rejected", "results", "n_failed"))
  expect_equal(dim(out$coefficients), c(10, 4))
  expect_equal(colnames(out$coefficients),
               c("intercept", "slope", "slope_lower_95", "slope_upper_95"))
  expect_length(out$drift_rejected, 10)
  expect_length(out$results, 10)
  expect_equal(out$n_failed, 0)
  for (i in c(1, 7, 10)) {
    one <- DriftTest(means, W[, , i], FALSE, plot = FALSE)
    expect_equal(unname(out$coefficients[i, "slope"]), unname(coef(one$regression)[2]))
    expect_equal(unname(out$coefficients[i, 3:4]), unname(one$coefficient_CI_95[2, ]))
    expect_equal(out$drift_rejected[i], unname(one$drift_rejected))
    expect_equal(out$results[[i]]$log.W_eVals, one$log.W_eVals)
    expect_null(out$results[[i]]$plot)
  }
  # both layouts agree
  expect_equal(DriftTest(means, .evo_first(W))[c(1, 2, 4)], out[c(1, 2, 4)])
  # list of means too
  expect_equal(DriftTest(split(means, row(means)), W)$coefficients, out$coefficients)
})

test_that("DriftTest on a sample collapses warnings and survives failing draws", {
  W <- .evo_sample(5, 10)
  means <- .evo_means(5, 8)
  # sample.sizes makes axes drop out: many draws warn, one warning in total
  w <- character(0)
  out <- withCallingHandlers(DriftTest(means, W, sample.sizes = rep(2, 8)),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_lte(length(w), 2)
  expect_match(w[1], "warning\\(s\\) in 10 posterior draws")
  # draws that fail are NA and do not stop the others
  res <- suppressWarnings(DriftTest(means, W, sample.sizes = rep(1, 8)))
  expect_equal(res$n_failed, 10)
  expect_true(all(is.na(res$coefficients)))
  expect_true(all(is.na(res$drift_rejected)))
  msgs <- character(0)
  withCallingHandlers(DriftTest(means, W, sample.sizes = rep(1, 8)),
    warning = function(x) { msgs <<- c(msgs, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_length(msgs, 2)
  expect_match(msgs[2], "10 of 10 posterior draws failed")
  # only some draws fail: one draw whose correction leaves fewer than 3 axes
  means3 <- .evo_means(5, 8, seed = 8)
  W[, , 4] <- diag(5) * 1e6
  part <- suppressWarnings(DriftTest(means3, W, sample.sizes = rep(2, 8)))
  expect_true(is.na(part$drift_rejected[4]) || part$n_failed == 0)
  expect_equal(nrow(part$coefficients), 10)
})

test_that("DriftTest on a sample: input checks", {
  means <- .evo_means(4, 8)
  fit <- structure(list(G = .evo_sample(4, 5)), class = "fit_draws")
  expect_error(DriftTest(means, fit), "whole fit")
})

test_that("TreeDriftTest on a list of samples equals a loop over the draws", {
  tree <- .evo_tree()
  tips <- .evo_tip_samples(3, 8)
  mean.list <- lapply(1:6, function(i) .evo_means(3, 1, seed = 10 + i)[1, ])
  names(mean.list) <- letters[1:6]
  ss <- c(a = 20, b = 30, c = 25, d = 22, e = 40, f = 18)
  out <- TreeDriftTest(tree, mean.list, tips, ss, plot = TRUE)
  expect_named(out, c("n3", "root")) # nodes with at least 4 tips
  expect_named(out$root, c("coefficients", "drift_rejected", "results", "n_failed"))
  expect_equal(nrow(out$root$coefficients), 8)
  for (i in c(1, 5, 8)) {
    mats <- lapply(tips, function(x) x[, , i])
    ref <- TreeDriftTest(tree, mean.list, mats, ss, plot = FALSE)
    expect_equal(unname(out$root$coefficients[i, "slope"]), unname(coef(ref$root$regression)[2]))
    expect_equal(unname(out$n3$coefficients[i, "slope"]), unname(coef(ref$n3$regression)[2]))
    expect_equal(out$root$drift_rejected[i], unname(ref$root$drift_rejected))
  }
  # layouts agree
  firsts <- lapply(tips, .evo_first)
  expect_equal(TreeDriftTest(tree, mean.list, firsts, ss)$root$coefficients, out$root$coefficients)
  # plotting the proportion of rejecting draws works
  pdf(NULL); on.exit(dev.off())
  expect_silent(PlotTreeDriftTest(out, tree))
})

test_that("TreeDriftTest on samples: input checks", {
  tree <- .evo_tree()
  tips <- .evo_tip_samples(3, 8)
  mean.list <- lapply(1:6, function(i) rnorm(3)); names(mean.list) <- letters[1:6]
  tips.bad <- tips; tips.bad$c <- .evo_sample(3, 5)
  expect_error(TreeDriftTest(tree, mean.list, tips.bad), "same number of draws")
  tips.mix <- tips; tips.mix$c <- diag(3)
  expect_error(TreeDriftTest(tree, mean.list, tips.mix), "mixes posterior samples")
  fit <- structure(tips, class = "fit_draws")
  expect_error(TreeDriftTest(tree, mean.list, fit), "whole fit")
})

test_that("MultivDriftTest on a sample propagates G through the simulation", {
  set.seed(3)
  A <- matrix(rnorm(40 * 4), 40, 4); B <- matrix(rnorm(40 * 4, 0.1), 40, 4)
  G <- RandomMatrix(4, 1, 1, 5)
  Gs <- array(G, c(4, 4, 6), dimnames = list(NULL, NULL, NULL))
  # identical draws: same result as the single matrix with the same seed
  set.seed(9); ref <- MultivDriftTest(A, B, G, Ne = 100, generations = 10, iterations = 200)
  set.seed(9); out <- MultivDriftTest(A, B, Gs, Ne = 100, generations = 10, iterations = 200)
  expect_equal(out, ref)
  set.seed(9); out2 <- MultivDriftTest(A, B, .evo_first(Gs), Ne = 100, generations = 10, iterations = 200)
  expect_equal(out2, ref)
  # different draws: the null is wider than with the smallest draw alone
  S <- .evo_sample(4, 30)
  S[, , 1:15] <- S[, , 1:15] * 0.01
  set.seed(2); mix <- MultivDriftTest(A, B, S, Ne = 100, generations = 10, iterations = 2000)
  set.seed(2); small <- MultivDriftTest(A, B, S[, , 1], Ne = 100, generations = 10, iterations = 2000)
  expect_named(mix, names(small))
  expect_gt(mix[[1]][2], small[[1]][2])
  # more iterations than draws works
  expect_length(MultivDriftTest(A, B, S[, , 1:3], Ne = 100, generations = 10, iterations = 50), 2)
  fit <- structure(list(G = S), class = "fit_draws")
  expect_error(MultivDriftTest(A, B, fit, Ne = 100, generations = 10), "whole fit")
})

test_that("MultiMahalanobis on a sample equals a loop over the draws", {
  S <- .evo_sample(4, 12)
  means <- .evo_means(4, 5)
  rownames(means) <- paste0("sp", 1:5)
  out <- MultiMahalanobis(means, S)
  expect_equal(dim(out), c(5, 5, 12))
  expect_equal(dimnames(out)[1:2], list(rownames(means), rownames(means)))
  for (i in c(1, 6, 12))
    expect_equal(out[, , i], MultiMahalanobis(means, S[, , i]))
  first <- MultiMahalanobis(means, .evo_first(S))
  expect_s3_class(first, "mcmc_sample")
  expect_equal(dim(first), c(12, 5, 5))
  expect_equal(unclass(.as_mcmc_sample(out)), unclass(first))
  expect_equal(MultiMahalanobis(split(means, row(means)), S, parallel = FALSE)[, , 3],
               MultiMahalanobis(means, S[, , 3]), ignore_attr = TRUE)
  # one mean
  expect_equal(dim(MultiMahalanobis(means[1, , drop = FALSE], S)), c(1, 1, 12))
  fit <- structure(list(G = S), class = "fit_draws")
  expect_error(MultiMahalanobis(means, fit), "whole fit")
})

test_that("PCScoreCorrelation on a sample equals a loop over the draws", {
  k <- 6
  S <- .evo_sample(k, 10)
  means <- .evo_means(k, 6)
  taxons <- LETTERS[1:6]
  out <- PCScoreCorrelation(means, S, taxons)
  expect_equal(dim(out), c(5, 5, 10))
  for (i in c(1, 4, 10))
    expect_equal(out[, , i], PCScoreCorrelation(means, S[, , i], taxons))
  first <- PCScoreCorrelation(means, .evo_first(S), taxons)
  expect_s3_class(first, "mcmc_sample")
  expect_equal(unclass(.as_mcmc_sample(out)), unclass(first))
  expect_warning(PCScoreCorrelation(means, S, taxons, show.plots = TRUE), "ignored")
  fit <- structure(list(G = S), class = "fit_draws")
  expect_error(PCScoreCorrelation(means, fit, taxons), "whole fit")
})

test_that("PhyloW on samples equals the loop over the draws", {
  tree <- .evo_tree()
  tips <- .evo_tip_samples(3, 8)
  ss <- c(a = 20, b = 30, c = 25, d = 22, e = 40, f = 18)
  out <- PhyloW(tree, tips, ss)
  expect_named(out, c(letters[1:6], "n1", "n2", "n3", "n4", "root"), ignore.order = TRUE)
  expect_equal(dim(out$root), c(3, 3, 8))
  expect_equal(dimnames(out$root)[1:2], dimnames(tips$a)[1:2])
  for (i in c(1, 5, 8)) {
    ref <- PhyloW(tree, lapply(tips, function(x) x[, , i]), ss)
    for (nd in c("n1", "n3", "root")) expect_equal(out[[nd]][, , i], ref[[nd]])
  }
  # unweighted
  expect_equal(PhyloW(tree, tips)$n1[, , 2],
               PhyloW(tree, lapply(tips, function(x) x[, , 2]))$n1)
  # draws_first agrees and keeps its class
  firsts <- PhyloW(tree, lapply(tips, .evo_first), ss)
  expect_s3_class(firsts$root, "mcmc_sample")
  expect_equal(unclass(firsts$root), unclass(.as_mcmc_sample(out$root)))
  # checks
  bad <- tips; bad$c <- .evo_sample(3, 5)
  expect_error(PhyloW(tree, bad), "same number of draws")
  mix <- tips; mix$c <- diag(3)
  expect_error(PhyloW(tree, mix), "mixes posterior samples")
  expect_error(PhyloW(tree, structure(tips, class = "fit_draws")), "whole fit")
})

test_that("PhyloCompare on samples equals the loop over the draws", {
  tree <- .evo_tree()
  tips <- .evo_tip_samples(3, 6)
  ss <- c(a = 20, b = 30, c = 25, d = 22, e = 40, f = 18)
  state <- PhyloW(tree, tips, ss)
  cmp <- function(x, y) c(sim = sum(abs(x - y)), cor = cor(as.vector(x), as.vector(y)))
  out <- PhyloCompare(tree, state, cmp)
  expect_type(out, "list")
  expect_length(out, 6)
  expect_named(out[[1]], c("df", "tree"))
  for (i in c(1, 4, 6)) {
    ref <- PhyloCompare(tree, lapply(state, function(x) x[, , i]), cmp)
    expect_equal(out[[i]], ref)
  }
  firsts <- PhyloCompare(tree, lapply(state, .evo_first), cmp)
  expect_equal(firsts, out)
  # the default comparison function is applied to single matrices
  def <- PhyloCompare(tree, state)
  expect_equal(def[[2]], PhyloCompare(tree, lapply(state, function(x) x[, , 2])))
  # warnings are collapsed
  warny <- function(x, y) { warning("careful"); 1 }
  n <- 0
  withCallingHandlers(PhyloCompare(tree, state, warny),
    warning = function(w) { n <<- n + 1; invokeRestart("muffleWarning") })
  expect_equal(n, 1)
  bad <- state; bad$a <- .evo_sample(3, 4)
  expect_error(PhyloCompare(tree, bad, cmp), "same number of draws")
  expect_error(PhyloCompare(tree, structure(state, class = "fit_draws"), cmp), "whole fit")
})

test_that("samples made with stanimal::fit_draws work", {
  skip_if_not_installed("stanimal")
  k <- 3; n <- 6
  tn <- paste0("t", 1:k)
  draws <- t(vapply(seq_len(n), function(i) {
    m <- crossprod(matrix(rnorm(9), 3)) + diag(3); as.vector(m) }, numeric(9)))
  colnames(draws) <- paste0("G[", rep(1:k, k), ",", rep(1:k, each = k), "]")
  fd <- try(stanimal::fit_draws(posterior::as_draws_matrix(draws), traits = tn), silent = TRUE)
  skip_if(inherits(fd, "try-error"), "fit_draws cannot be built from a synthetic draws matrix here")
  G <- fd$G
  means <- .evo_means(k, 5)
  expect_equal(dim(MultiMahalanobis(means, G)), c(5, 5, n))
  expect_length(DriftTest(means, G)$drift_rejected, n)
})
