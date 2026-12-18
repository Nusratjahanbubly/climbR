test_that("station parameters are available by ID and name", {
  by_id <- get_climb_parameters(station_id = 23)
  by_name <- get_climb_parameters(station_name = "AL_Fairhope_3_NE")
  expect_s3_class(by_id, "climb_parameters")
  expect_equal(by_id$station_id, by_name$station_id)
  expect_equal(as.numeric(by_id$q), as.numeric(by_name$q))
})

test_that("station catalog provides IDs for every packaged station", {
  stations <- list_climb_stations()
  expect_s3_class(stations, "data.frame")
  expect_true(all(c("station_id", "station_name", "lon", "lat") %in% names(stations)))
  expect_false(anyDuplicated(stations$station_id) > 0L)
  expect_true(75 %in% stations$station_id)
  expect_equal(
    stations$station_name[stations$station_id == 75],
    "LA_Lafayette_13_SE"
  )
})

test_that("packaged forcing is ready for the model", {
  forcing <- get_climb_forcing(23)
  expect_s3_class(forcing, "data.frame")
  expect_true(all(c("date", "precipitation", "net_radiation",
                    "air_temperature", "relative_humidity", "SMs_obs",
                    "SMp_obs", "ET_obs") %in% names(forcing)))
})

test_that("model results have unique columns and the plot can be built", {
  parameters <- get_climb_parameters(23)
  forcing <- get_climb_forcing(23)
  result <- run_climb(forcing[seq_len(365), ], parameters)
  expect_false(anyDuplicated(names(result$data)) > 0L)
  plot <- plot_climb(result)
  expect_no_error(suppressWarnings(ggplot2::ggplotGrob(plot)))
})

test_that("plotting normalizes supported result date representations", {
  parameters <- get_climb_parameters(23)
  forcing <- get_climb_forcing(23)[seq_len(365), ]
  result <- run_climb(forcing, parameters)

  character_result <- result
  character_result$data$date <- format(character_result$data$date, "%Y-%m-%d")
  expect_no_error(suppressWarnings(
    ggplot2::ggplotGrob(plot_climb(character_result))
  ))

  numeric_result <- result
  numeric_result$data$date <- unclass(numeric_result$data$date)
  expect_no_error(suppressWarnings(
    ggplot2::ggplotGrob(plot_climb(numeric_result))
  ))

  invalid_result <- result
  invalid_result$data$date <- as.character(invalid_result$data$date)
  invalid_result$data$date[1] <- "not-a-date"
  expect_error(plot_climb(invalid_result), "must contain valid dates")
})

test_that("single-domain results retain Date and render fully", {
  forcing <- get_climb_forcing(23)[seq_len(365), ]
  station <- get_climb_parameters(23)
  parameters <- data.frame(
    SMTD = 0.10, SMWT = 0.20, mr = 4, SMcap = 0.45,
    b = 3, kD = 10, q = 2.5, dstorm = 4,
    lon = station$lon, lat = station$lat,
    station_id = station$station_id, station_name = station$station_name,
    parameterization = "homogeneous"
  )
  result <- run_climb(forcing, parameters)

  expect_s3_class(result$data$date, "Date")
  expect_no_error(suppressWarnings(
    ggplot2::ggplotGrob(plot_climb(result))
  ))
})

test_that("unknown and ambiguous selectors fail clearly", {
  expect_error(get_climb_parameters(station_id = -999), "No calibrated")
  expect_error(get_climb_parameters(), "Supply exactly one")
})

test_that("calibration bounds preserve the original station rules", {
  forcing <- get_climb_forcing(75)
  training <- forcing[seq_len(floor(0.7 * nrow(forcing))), ]
  climate <- climbR:::.climb_classify_climate(1.0006)
  bounds <- climbR:::.climb_parameter_table(training, "Fine", "Fine", climate)

  expect_identical(bounds$param, climbR:::.climb_parameter_names)
  expect_equal(bounds$lower[bounds$param == "mr"], 1.5)
  expect_equal(bounds$upper[bounds$param == "mr"], 10)
  expect_equal(bounds$upper[bounds$param == "kD_s"], 50)
  expect_equal(bounds$upper[bounds$param == "kD_ss"], 30)
  expect_equal(bounds$lower[bounds$param == "dstorm"], 4)
  expect_equal(bounds$upper[bounds$param == "dstorm"], 12)
  expect_equal(bounds$start[bounds$param == "dstorm"], 8.5)
})

test_that("arid climates use targeted subsurface moisture bounds", {
  forcing <- data.frame(SMs_obs = seq(0.10, 0.40, length.out = 101))
  climate <- climbR:::.climb_classify_climate(0.10)
  bounds <- climbR:::.climb_parameter_table(
    forcing, "Medium", "Medium", climate
  )

  q22 <- as.numeric(stats::quantile(forcing$SMs_obs, 0.22, names = FALSE))
  q75 <- as.numeric(stats::quantile(forcing$SMs_obs, 0.75, names = FALSE))
  q80 <- as.numeric(stats::quantile(forcing$SMs_obs, 0.80, names = FALSE))
  max_sms <- max(forcing$SMs_obs)
  smtd_lower <- max(0.02, q22)
  smwt_lower <- max(q80 + 0.03, smtd_lower + 0.08)
  smcap_lower <- max(0.1, q80, smwt_lower + 0.03)
  smcap_upper <- max_sms + 0.12
  smwt_upper <- min(max_sms + 0.08, smcap_upper - 0.03)
  smtd_upper <- min(q75, smwt_upper - 0.08)

  expect_equal(bounds$lower[bounds$param == "SMTD_ss"], smtd_lower)
  expect_equal(bounds$upper[bounds$param == "SMTD_ss"], smtd_upper)
  expect_equal(bounds$lower[bounds$param == "SMWT_ss"], smwt_lower)
  expect_equal(bounds$upper[bounds$param == "SMWT_ss"], smwt_upper)
  expect_equal(bounds$lower[bounds$param == "SMcap_ss"], smcap_lower)
  expect_equal(bounds$upper[bounds$param == "SMcap_ss"], smcap_upper)
})

test_that("calibration validates station IDs and PSO controls", {
  expect_error(calibrate_climb(-999), "Unknown station")
  expect_error(
    suppressWarnings(calibrate_climb(75, control = list(not_a_control = 1))),
    "Unknown PSO"
  )
})
