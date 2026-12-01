test_that("ready-to-run workflow does not recalibrate or write files", {
  result <- run_climb_station(75, output_dir = NULL, make_plot = FALSE)
  expect_identical(result$metadata$workflow, "ready_to_run")
  expect_false("calibration" %in% names(result))
  expect_true(all(vapply(result$files, is.null, logical(1))))
})

test_that("OpenET is independent validation with simple metrics", {
  result <- run_climb_station(75, make_plot = FALSE)
  expect_true(any(is.finite(result$data$OpenET_obs)))
  expect_identical(names(result$metrics),
    c("variable", "n", "R", "MAE", "period", "observation_source"))
  expect_identical(result$metrics$observation_source[result$metrics$variable == "ET"],
    "OpenET ensemble")
})

test_that("single-domain manuscript parameters expand to the standard engine order", {
  homogeneous <- c(SMTD = 0.10, SMWT = 0.20, mr = 4, SMcap = 0.45,
                   b = 3, kD = 10, q = 2.5, dstorm = 4)
  expanded <- climbR:::.expand_homogeneous_parameters(homogeneous)
  expect_equal(length(expanded), 13)
  expect_equal(expanded[c(1, 11)], c(0.10, 0.10))
  expect_equal(expanded[c(2, 10)], c(0.20, 0.20))
  expect_equal(expanded[c(4, 5)], c(0.45, 0.45))
  expect_equal(expanded[c(6, 7)], c(3, 3))
  expect_equal(expanded[c(8, 9)], c(10, 10))
})

test_that("legacy single-domain parameter aliases remain supported", {
  legacy <- c(wp = 0.10, cp = 0.20, mr = 4, por = 0.45,
              b = 3, Ks = 10, q = 2.5, dstorm = 4)
  canonical <- c(SMTD = 0.10, SMWT = 0.20, mr = 4, SMcap = 0.45,
                 b = 3, kD = 10, q = 2.5, dstorm = 4)
  expect_equal(
    climbR:::.expand_homogeneous_parameters(legacy),
    climbR:::.expand_homogeneous_parameters(canonical)
  )
})
