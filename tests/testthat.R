if (requireNamespace("testthat", quietly = TRUE)) {
  library(testthat)
  library(climbR)
  test_check("climbR")
} else {
  message("Skipping tests because the suggested package 'testthat' is unavailable.")
}
