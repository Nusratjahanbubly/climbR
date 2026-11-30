test_that("parallel particle evaluation preserves order and optimizer result", {
  control <- list(
    s = 10, maxit = 6, abstol = -Inf, reltol = 0,
    trace = 0, REPORT = 10, vectorize = FALSE
  )
  objective <- function(x) sum((x - c(0.2, -0.4, 0.7))^2)

  set.seed(941)
  serial <- climbR:::.climb_psoptim_parallel(
    c(0, 0, 0), objective, rep(-2, 3), rep(2, 3), control, NULL
  )

  cluster <- parallel::makeCluster(2, type = "PSOCK")
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  set.seed(941)
  concurrent <- climbR:::.climb_psoptim_parallel(
    c(0, 0, 0), objective, rep(-2, 3), rep(2, 3), control, cluster
  )

  expect_identical(concurrent$par, serial$par)
  expect_identical(concurrent$value, serial$value)
  expect_identical(concurrent$counts, serial$counts)
})
