test_that("compiled engine matches the R reference for multiple parameter sets", {
  forcing <- get_climb_forcing(75)
  parameters <- get_climb_parameters(75)
  parameter_names <- c(
    "SMTD_ss", "SMWT_ss", "mr", "SMcap_s", "SMcap_ss", "b_s", "b_ss",
    "kD_s", "kD_ss", "SMWT_s", "SMTD_s", "q", "dstorm"
  )
  optimum <- as.numeric(parameters[1, parameter_names])
  names(optimum) <- parameter_names
  candidates <- list(
    optimum = optimum,
    interior_1 = c(
      SMTD_ss = 0.20, SMWT_ss = 0.35, mr = 5.0,
      SMcap_s = 0.49, SMcap_ss = 0.50, b_s = 4.0, b_ss = 3.0,
      kD_s = 20.0, kD_ss = 8.0, SMWT_s = 0.32, SMTD_s = 0.18,
      q = 3.0, dstorm = 6.0
    ),
    interior_2 = c(
      SMTD_ss = 0.18, SMWT_ss = 0.34, mr = 6.0,
      SMcap_s = 0.50, SMcap_ss = 0.52, b_s = 5.0, b_ss = 2.0,
      kD_s = 35.0, kD_ss = 15.0, SMWT_s = 0.34, SMTD_s = 0.20,
      q = 4.5, dstorm = 9.5
    )
  )

  model_forcing <- data.frame(
    Rad = forcing$net_radiation,
    Tmean = forcing$air_temperature,
    PCP = forcing$precipitation,
    RH = forcing$relative_humidity
  )
  alpha <- parameters$alphaVal[1]
  if (is.null(alpha) || !is.finite(alpha)) {
    alpha <- climbR:::.extract_alpha(parameters$lon[1], parameters$lat[1])
  }
  precomputed <- climbR:::.precompute_climb_forcing(model_forcing, alpha)
  initial_condition <- forcing$SMs_obs[which(is.finite(forcing$SMs_obs))[1]]

  for (candidate_name in names(candidates)) {
    candidate <- candidates[[candidate_name]]
    reference <- climbR:::CLIMB_model(
      candidate, initial_condition, model_forcing, alpha,
      precomputed = precomputed
    )
    compiled <- climbR:::.CLIMB_model_cpp(
      candidate, initial_condition, precomputed
    )
    expect_identical(names(compiled), names(reference), info = candidate_name)
    for (variable in names(reference)) {
      expect_identical(
        is.na(compiled[[variable]]), is.na(reference[[variable]]),
        info = paste(candidate_name, variable, "NA pattern")
      )
      finite <- is.finite(compiled[[variable]]) & is.finite(reference[[variable]])
      difference <- if (any(finite)) {
        max(abs(compiled[[variable]][finite] - reference[[variable]][finite]))
      } else {
        0
      }
      expect_true(
        difference <= 1e-12,
        info = paste(candidate_name, variable, "difference", difference)
      )
    }
  }
})
