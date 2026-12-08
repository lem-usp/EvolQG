# stanimal is not a declared dependency of evolqg, so the tests that use a real
# stanimal::fit_draws() object reach it through this helper. They are skipped
# where stanimal is not installed.
stanimal_fit_draws <- function(...) {
  testthat::skip_if_not_installed("stanimal")
  get("fit_draws", envir = asNamespace("stanimal"))(...)
}
