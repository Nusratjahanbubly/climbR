make_user_climb_input <- function(station_id = 23) {
  forcing <- get_climb_forcing(station_id)
  station <- get_climb_parameters(station_id)
  raw <- data.frame(
    day = forcing$date,
    rain = forcing$precipitation,
    radiation = forcing$net_radiation,
    temperature = forcing$air_temperature,
    humidity = forcing$relative_humidity,
    surface_water = forcing$SMs_obs,
    et_target = forcing$ET_obs,
    rootzone_water = forcing$SMp_obs,
    openet_validation = forcing$OpenET_obs
  )
  prepare_climb_input(
    raw,
    date = "day",
    precipitation = "rain",
    net_radiation = "radiation",
    air_temperature = "temperature",
    relative_humidity = "humidity",
    SSM = "surface_water",
    ET = "et_target",
    RZSM = "rootzone_water",
    OpenET = "openet_validation",
    longitude = station$lon,
    latitude = station$lat,
    aridity_index = station$AI_UNEP,
    surface_texture = station$texture_group_surf,
    subsurface_texture = station$texture_group_prof,
    site_id = "field_1",
    site_name = "Demonstration field"
  )
}

test_that("user input preparation is independent of station IDs", {
  prepared <- make_user_climb_input()
  expect_s3_class(prepared, "climb_input")
  expect_s3_class(prepared$date, "Date")
  expect_identical(
    names(prepared),
    c("date", "precipitation", "net_radiation", "air_temperature",
      "relative_humidity", "SMs_obs", "ET_obs", "SMp_obs", "OpenET_obs")
  )
  metadata <- attr(prepared, "climb_metadata")
  expect_identical(metadata$site_id, "field_1")
  expect_identical(metadata$site_name, "Demonstration field")
  expect_true(all(diff(prepared$date) == 1))
})

test_that("input preparation explains invalid user data", {
  forcing <- get_climb_forcing(23)[seq_len(200), ]
  station <- get_climb_parameters(23)
  expect_error(
    prepare_climb_input(
      forcing[-10, ], longitude = station$lon, latitude = station$lat
    ),
    "continuous daily record"
  )
  expect_error(
    prepare_climb_input(
      forcing, precipitation = "not_a_column",
      longitude = station$lon, latitude = station$lat
    ),
    "was not found"
  )
  expect_error(
    prepare_climb_input(forcing, longitude = 999, latitude = station$lat),
    "longitude"
  )
})

test_that("ndomain selects manuscript parameter structures", {
  prepared <- make_user_climb_input()
  one_domain <- climb_parameter_bounds(prepared, ndomain = 1)
  two_domain <- climb_parameter_bounds(prepared, ndomain = 2)

  expect_identical(one_domain$param, climbR:::.climb_homogeneous_parameter_names)
  expect_identical(two_domain$param, climbR:::.climb_parameter_names)
  expect_equal(nrow(one_domain), 8)
  expect_equal(nrow(two_domain), 13)
  expect_error(climb_parameter_bounds(prepared, ndomain = 3), "must be 1")
})

test_that("calibration target configurations are explicit", {
  expect_identical(climbR:::.climb_targets(1), "SSM")
  expect_identical(climbR:::.climb_targets(2), c("SSM", "ET"))
  expect_identical(climbR:::.climb_targets(3), c("SSM", "ET", "RZSM"))
  expect_identical(
    climbR:::.climb_targets(c("rzsm", "et", "ssm")),
    c("SSM", "ET", "RZSM")
  )
  expect_error(climbR:::.climb_targets(c("ET", "RZSM")), "supported target set")
})

test_that("custom bounds and PSO controls drive user-data calibration", {
  prepared <- make_user_climb_input()
  bounds <- climb_parameter_bounds(prepared, ndomain = 1)
  bounds$start <- (bounds$lower + bounds$upper) / 2

  fit <- calibrate_climb(
    data = prepared,
    ndomain = 1,
    calibration_targets = 3,
    parameter_bounds = bounds,
    pso_control = list(s = 2, maxit = 1, trace = 0, REPORT = 1),
    cores = 1,
    seed = 100
  )

  expect_s3_class(fit, "climb_calibration")
  expect_equal(fit$ndomain, 1)
  expect_identical(fit$calibration_targets, "SSM+ET+RZSM")
  expect_identical(attr(fit, "ndomain"), 1L)
  expect_identical(attr(fit, "calibration_targets"), c("SSM", "ET", "RZSM"))
  expect_equal(attr(fit, "pso_control")$s, 2)
  expect_true(all(climbR:::.climb_homogeneous_parameter_names %in% names(fit)))

  result <- run_climb(prepared, fit[1, ])
  expect_s3_class(result, "climb_result")
  expect_s3_class(result$data$date, "Date")
})

test_that("all three target configurations enter calibration", {
  prepared <- make_user_climb_input()
  expected <- c("SSM", "SSM+ET", "SSM+ET+RZSM")

  for (configuration in 1:3) {
    fit <- calibrate_climb(
      data = prepared,
      ndomain = 2,
      calibration_targets = configuration,
      pso_control = list(s = 2, maxit = 1, trace = 0, REPORT = 1),
      cores = 1,
      seed = 100
    )
    expect_identical(fit$calibration_targets, expected[configuration])
    expect_identical(attr(fit, "calibration_targets"),
      climbR:::.climb_targets(configuration))
  }
})

test_that("general calibration arguments fail safely", {
  prepared <- make_user_climb_input()
  expect_error(
    calibrate_climb(station_id = 23, data = prepared),
    "either prepared `data` or `station_id`"
  )
  expect_error(
    calibrate_climb(
      data = prepared, pso_control = list(s = 2), control = list(maxit = 2)
    ),
    "not both"
  )
  bad_bounds <- climb_parameter_bounds(prepared, ndomain = 2)[-1, ]
  expect_error(
    calibrate_climb(data = prepared, ndomain = 2, parameter_bounds = bad_bounds),
    "each parameter exactly once"
  )
  expect_error(
    calibrate_climb(data = prepared, pso_control = list(s = 0)),
    "positive integers"
  )
  expect_error(
    calibrate_climb(
      data = prepared, ndomain = 2,
      parameterization = "surface_subsurface"
    ),
    "either `ndomain` or the legacy `parameterization`"
  )
  expect_error(
    calibrate_climb(
      data = prepared, calibration_targets = 2,
      calibration = "surface_flux"
    ),
    "either `calibration_targets` or the legacy `calibration`"
  )
})

test_that("legacy arguments remain mapped with guidance", {
  prepared <- make_user_climb_input()
  messages <- character()

  fit <- withCallingHandlers(
    calibrate_climb(
      data = prepared,
      calibration = "surface_flux",
      parameterization = "homogeneous",
      control = list(s = 2, maxit = 1, trace = 0, REPORT = 1),
      cores = 1,
      seed = 100
    ),
    warning = function(warning) {
      messages <<- c(messages, conditionMessage(warning))
      invokeRestart("muffleWarning")
    }
  )

  expect_identical(fit$ndomain, 1L)
  expect_identical(fit$calibration_targets, "SSM+ET")
  expect_true(any(grepl("calibration_targets", messages, fixed = TRUE)))
  expect_true(any(grepl("ndomain", messages, fixed = TRUE)))
  expect_true(any(grepl("pso_control", messages, fixed = TRUE)))
})
