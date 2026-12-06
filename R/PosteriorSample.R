# Posterior samples of matrices --------------------------------------------------
#
# Every function that takes a covariance or correlation matrix also takes a
# posterior sample of that matrix and works on it one draw at a time. Two
# layouts are recognised:
#
#  - "draws_last": a traits x traits x draws array. This is what
#    stanimal::fit_draws(fit)$G (and $E, $P, $corrG, ...), stanimal::back_transform()
#    and stanimal::lmm_animal_gibbs() return, and the layout MeanMatrix() and
#    EigenTensorDecomposition() always used for a set of matrices.
#  - "draws_first": a draws x traits x traits array of class "mcmc_sample", as
#    returned by BayesianCalculateMatrix().
#
# The helpers below are the only place that knows about the two layouts. The
# functions use .is_sample() to recognise a sample, .sample_list() to get its
# draws as a list of matrices, and .sample_stat() / .sample_pair_stat() to map
# a function over the draws and shape the result:
#
#   one number per draw            -> numeric vector, one element per draw
#   a numeric vector per draw      -> draws x statistics matrix
#   a matrix per draw              -> a sample in the layout of the input
#   anything else                  -> a list with one element per draw

# Objects that hold several samples (or a whole fit) and cannot be used as one
# matrix sample. They are lists, so without this check they would fall into
# the list methods and fail somewhere unhelpful.
.fit_classes <- c("fit_draws", "size_shape_draws", "CmdStanMCMC", "CmdStanFit",
                  "stanfit", "stanimal_laplace", "draws")

.is_fit_object <- function(x) inherits(x, .fit_classes)

.check_not_fit <- function(x, arg = "x") {
  if (!.is_fit_object(x)) {
    # a plain list of fits, e.g. list(popA = fit_draws(fitA), popB = fit_draws(fitB))
    if (is.list(x) && !is.data.frame(x)) {
      fits <- which(vapply(x, .is_fit_object, logical(1)))
      if (length(fits)) {
        element <- if (is.null(names(x)) || !nzchar(names(x)[fits[1]]))
          paste0(arg, "[[", fits[1], "]]") else paste0(arg, "$", names(x)[fits[1]])
        .check_not_fit(x[[fits[1]]], element)
      }
    }
    return(invisible(x))
  }
  available <- if (is.list(x))
    intersect(c("G", "E", "P", "corrG", "corrE", "corrP"), names(x)) else character(0)
  hint <- if (length(available)) {
    paste0("pass one of its matrix samples, e.g. `", arg, "$", available[1], "` (it has ",
           paste(available, collapse = ", "), ").")
  } else {
    paste0("pass one matrix sample from it, e.g. `stanimal::fit_draws(", arg, ")$G`.")
  }
  stop("`", arg, "` is a whole fit (class \"", class(x)[1], "\"), not a sample of one matrix: ",
       hint, call. = FALSE)
}

# TRUE for an mcmc_sample and for a numeric three-dimensional array.
.is_sample <- function(x) {
  inherits(x, "mcmc_sample") ||
    (is.numeric(x) && is.array(x) && length(dim(x)) == 3L)
}

.slice_is_symmetric <- function(m) {
  isTRUE(all.equal(unname(m), t(unname(m)), tolerance = 1e-8, check.attributes = FALSE))
}

# Which dimension of a sample indexes the draws: "draws_first" or "draws_last".
.sample_layout <- function(x, arg = "x") {
  if (inherits(x, "mcmc_sample")) return("draws_first")
  d <- dim(x)
  if (length(d) != 3L)
    stop("`", arg, "` is not a sample of matrices: expected a three-dimensional array.",
         call. = FALSE)
  last <- d[1] == d[2]
  first <- d[2] == d[3]
  if (last && !first) return("draws_last")
  if (first && !last) return("draws_first")
  if (!last && !first)
    stop("`", arg, "` is not a sample of square matrices: its dimensions are ",
         paste(d, collapse = " x "), ". Expected traits x traits x draws ",
         "(as in stanimal::fit_draws()) or an mcmc_sample (draws x traits x traits).",
         call. = FALSE)
  # as many draws as traits: the symmetric slices tell the layouts apart
  if (!.slice_is_symmetric(x[, , 1]) && .slice_is_symmetric(x[1, , ]))
    return("draws_first")
  "draws_last"
}

.n_draws <- function(x) {
  d <- dim(x)
  if (.sample_layout(x) == "draws_first") d[1] else d[3]
}

.n_sample_traits <- function(x) dim(x)[2]

# The draws of a sample as a list of matrices, named "1", "2", ... Row and
# column names of the traits are kept. `f` is applied to every matrix.
.sample_list <- function(x, f = identity, arg = "x") {
  .check_not_fit(x, arg)
  layout <- .sample_layout(x, arg)
  x <- unclass(x)
  n <- if (layout == "draws_first") dim(x)[1] else dim(x)[3]
  dn <- dimnames(x)
  if (is.null(dn)) dn <- list(NULL, NULL, NULL)
  mat.names <- if (layout == "draws_first") dn[2:3] else dn[1:2]
  k <- dim(x)[2]
  out <- lapply(seq_len(n), function(i) {
    m <- if (layout == "draws_first") x[i, , ] else x[, , i]
    m <- matrix(m, k, k, dimnames = mat.names)
    f(m)
  })
  names(out) <- as.character(seq_len(n))
  out
}

# A list of equally sized matrices as a sample in the layout (and class) of
# `like`. The matrices need not be square, nor of the size of those in `like`.
.restore_sample <- function(matrices, like) {
  layout <- .sample_layout(like)
  n <- length(matrices)
  d <- dim(matrices[[1]])
  dn <- dimnames(matrices[[1]])
  if (is.null(dn)) dn <- list(NULL, NULL)
  stacked <- array(unlist(matrices, use.names = FALSE), c(d, n),
                   dimnames = c(dn, list(NULL)))
  if (layout == "draws_last") return(stacked)
  out <- aperm(stacked, c(3, 1, 2))
  class(out) <- "mcmc_sample"
  out
}

# Shape a list with one result per draw (see the table at the top).
.simplify_draws <- function(results, like = NULL) {
  first <- results[[1]]
  same.shape <- all(vapply(results, function(r)
    identical(dim(r), dim(first)) && length(r) == length(first), logical(1)))
  if (!same.shape || !(is.numeric(first) || is.logical(first))) return(results)
  if (is.matrix(first) && !is.null(like)) return(.restore_sample(results, like))
  if (!is.null(dim(first)) && length(dim(first)) > 1L) return(results)
  if (length(first) == 1L) return(unname(unlist(results)))
  out <- do.call(rbind, lapply(results, as.vector))
  dimnames(out) <- list(NULL, names(first))
  out
}

# FUN(matrix, ...) for every draw of a sample.
.sample_stat <- function(x, FUN, ..., parallel = FALSE, simplify = TRUE, arg = "x") {
  FUN <- match.fun(FUN)
  results <- .evq_lapply(.sample_list(x, arg = arg), FUN, ..., parallel = parallel)
  if (!simplify) return(results)
  .simplify_draws(results, like = x)
}

# FUN(x, y, ...) for every draw, where x, y or both are samples. Two samples
# are paired draw by draw and need the same number of draws; a single matrix
# is used with every draw of the other argument.
.sample_pair_stat <- function(x, y, FUN, ..., parallel = FALSE, simplify = TRUE,
                              args = c("x", "y")) {
  FUN <- match.fun(FUN)
  .check_not_fit(x, args[1])
  .check_not_fit(y, args[2])
  x.sample <- .is_sample(x)
  y.sample <- .is_sample(y)
  if (!x.sample && !y.sample)
    stop("neither `", args[1], "` nor `", args[2], "` is a sample of matrices.",
         call. = FALSE)
  if (x.sample) xs <- .sample_list(x, arg = args[1])
  if (y.sample) ys <- .sample_list(y, arg = args[2])
  if (x.sample && y.sample && length(xs) != length(ys))
    stop("`", args[1], "` and `", args[2], "` must have the same number of draws (",
         length(xs), " and ", length(ys), "): they are compared draw by draw.",
         call. = FALSE)
  n <- if (x.sample) length(xs) else length(ys)
  extra.args <- list(...)
  results <- .evq_lapply(seq_len(n), function(i)
    do.call(FUN, c(list(if (x.sample) xs[[i]] else x,
                        if (y.sample) ys[[i]] else y), extra.args)),
    parallel = parallel)
  names(results) <- as.character(seq_len(n))
  if (!simplify) return(results)
  .simplify_draws(results, like = if (x.sample) x else y)
}

# TRUE for a plain list in which every element is a sample (one per
# population, say). All of them must have the same number of draws.
.is_sample_list <- function(x) {
  is.list(x) && !.is_fit_object(x) && length(x) > 0L &&
    all(vapply(x, .is_sample, logical(1)))
}

# A list of m samples as a list with one element per draw, each a named list of
# the m matrices of that draw: the argument the list methods expect.
.sample_list_by_draw <- function(x, f = identity) {
  lists <- lapply(x, .sample_list, f = f)
  n <- unique(lengths(lists))
  if (length(n) != 1L)
    stop("all samples in the list must have the same number of draws (they have ",
         paste(lengths(lists), collapse = ", "), ").", call. = FALSE)
  out <- lapply(seq_len(n), function(i) lapply(lists, `[[`, i))
  names(out) <- as.character(seq_len(n))
  out
}

# An mcmc_sample (draws x traits x traits) from either layout.
.as_mcmc_sample <- function(x, arg = "x") {
  if (inherits(x, "mcmc_sample")) return(x)
  .check_not_fit(x, arg)
  if (.sample_layout(x, arg) == "draws_last") x <- aperm(x, c(3, 1, 2))
  class(x) <- "mcmc_sample"
  x
}

# Baseline for comparisons of two samples ----------------------------------------
#
# Two draws of the same posterior are not identical, so a similarity between
# two samples is below 1 (and a distance above 0) even when they estimate the
# same matrix. The baseline is the same comparison within each sample: every
# draw against another draw of its own sample.

# The draws of a sample in another order: draw i becomes draw i + n/2. The
# shift is fixed, so no random numbers are used, and half the sample apart, so
# the pairs are far from each other in the chain (or in different chains).
# NULL for a sample with a single draw.
.rotate_sample <- function(x) {
  n <- .n_draws(x)
  if (n < 2L) return(NULL)
  index <- ((seq_len(n) + n %/% 2L - 1L) %% n) + 1L
  first <- .sample_layout(x) == "draws_first"
  out <- if (first) unclass(x)[index, , , drop = FALSE] else unclass(x)[, , index, drop = FALSE]
  if (inherits(x, "mcmc_sample")) class(out) <- "mcmc_sample"
  out
}

# Adds the within-sample comparisons to the between-sample values of two
# samples. `compare(a, b)` returns one value per draw for two samples.
.with_baseline <- function(between, x, y, compare, what,
                           type = c("similarity", "distance")) {
  type <- match.arg(type)
  rotated.x <- .rotate_sample(x)
  rotated.y <- .rotate_sample(y)
  if (is.null(rotated.x) || is.null(rotated.y)) return(between)
  structure(as.numeric(between),
            within.x = as.numeric(compare(x, rotated.x)),
            within.y = as.numeric(compare(y, rotated.y)),
            what = what, type = type,
            class = c("posterior_comparison", "numeric"))
}

#' Comparison of two posterior samples of matrices
#'
#' The comparison functions (\code{\link{KrzCor}}, \code{\link{PCAsimilarity}},
#' \code{\link{RandomSkewers}}, \code{\link{MatrixCor}}, \code{\link{MantelCor}},
#' \code{\link{KrzProjection}}, \code{\link{RiemannDist}}, \code{\link{OverlapDist}}
#' and \code{\link{MatrixDistance}}) return an object of class
#' \code{posterior_comparison} when both arguments are posterior samples of
#' matrices.
#'
#' @details The object is a numeric vector with one value per draw: the comparison
#' of draw i of the first sample with draw i of the second. It can be used as
#' any numeric vector (\code{mean}, \code{quantile}, \code{hist}).
#'
#' Each draw of a posterior carries estimation error, so the similarity between
#' two draws is lower than the similarity between the matrices they estimate,
#' and a distance is larger. Two samples of the same posterior do not give a
#' similarity of 1 or a distance of 0. The object therefore also holds a
#' baseline in the attributes \code{within.x} and \code{within.y}: the same
#' comparison between each sample and its own draws in another order (draw i
#' against draw i + n/2). These are the values expected when the two matrices
#' are the same.
#'
#' \code{summary} gives the mean, median and 95\% interval of the between-sample
#' values, of the two baselines and of their difference, which for every draw
#' is the between-sample value minus the mean of the two within-sample values.
#' A difference whose interval excludes zero shows that the two matrices differ
#' by more than the uncertainty in each of them. The attribute \code{prob} of
#' the summary is the proportion of draws in which the two samples are less
#' alike than each is to itself (a difference below zero for a similarity,
#' above zero for a distance).
#'
#' Use \code{baseline = FALSE} in the comparison function to skip the baseline,
#' which takes two more comparisons per draw, and get a plain numeric vector.
#' @param x,object a \code{posterior_comparison} object
#' @param probs the two probabilities of the interval
#' @param digits number of digits to print
#' @param i elements to extract
#' @param ... ignored
#' @return \code{summary} returns a matrix with the rows \code{between},
#' \code{within.x}, \code{within.y} and \code{difference}. Subsetting returns a
#' plain numeric vector, without the baseline.
#' @examples
#' x <- array(replicate(40, RandomMatrix(6, 1, 1, 5)), c(6, 6, 40))
#' y <- array(replicate(40, RandomMatrix(6, 1, 1, 5)), c(6, 6, 40))
#' krz <- KrzCor(x, y)
#' krz
#' summary(krz)
#' mean(krz)
#' KrzCor(x, y, baseline = FALSE)[1:5]
#' @name posterior_comparison
NULL

#' @rdname posterior_comparison
#' @export
summary.posterior_comparison <- function(object, probs = c(0.025, 0.975), ...) {
  between <- as.numeric(object)
  within.x <- attr(object, "within.x")
  within.y <- attr(object, "within.y")
  difference <- between - (within.x + within.y) / 2
  rows <- list(between = between, within.x = within.x, within.y = within.y,
               difference = difference)
  out <- t(vapply(rows, function(v)
    c(mean(v), stats::quantile(v, c(0.5, probs), names = FALSE, na.rm = TRUE)), numeric(4)))
  colnames(out) <- c("mean", "median", paste0(100 * probs, "%"))
  distance <- identical(attr(object, "type"), "distance")
  attr(out, "prob") <- if (distance) mean(difference > 0) else mean(difference < 0)
  attr(out, "type") <- attr(object, "type")
  out
}

#' @rdname posterior_comparison
#' @export
print.posterior_comparison <- function(x, digits = 3, ...) {
  if (is.null(attr(x, "within.x"))) return(print(as.numeric(x), ...))
  s <- summary(x)
  distance <- identical(attr(s, "type"), "distance")
  cat(attr(x, "what"), "between two posterior samples,", length(x), "draws\n")
  table <- s
  attr(table, "prob") <- attr(table, "type") <- NULL
  print(round(table, digits))
  cat("within: each sample against its own draws in another order, the values expected\n",
      "when the two matrices are the same. difference: between minus the mean of the two.\n",
      "Proportion of draws with a ", if (distance) "larger distance" else "lower similarity",
      " between than within: ", format(round(attr(s, "prob"), digits)), "\n", sep = "")
  invisible(x)
}

#' @rdname posterior_comparison
#' @export
`[.posterior_comparison` <- function(x, i) as.numeric(x)[i]
