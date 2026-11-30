test_that("precomputed execution matches the reference model", {
  parameters <- get_climb_parameters(75)
  forcing <- get_climb_forcing(75)
  forcing <- forcing[seq_len(365), , drop = FALSE]

  reference <- run_climb(forcing, parameters)
  candidate <- climbR:::.run_climb_precomputed(forcing, parameters)

  expect_identical(names(candidate$data), names(reference$data))
  expect_equal(candidate$data, reference$data, tolerance = 1e-12)
  expect_equal(candidate$metrics, reference$metrics, tolerance = 1e-12)
  expect_equal(candidate$metadata$alphaVal, reference$metadata$alphaVal, tolerance = 0)
  expect_equal(candidate$metadata$ini_condition, reference$metadata$ini_condition, tolerance = 0)
})
