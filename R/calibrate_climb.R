.climb_calibration_defaults <- list(
  spinup = 100L,
  w_L = 0.5,
  objective_weights = c(sm = 0.45, et = 0.30, wb = 0.25),
  pso_control = list(
    s = 50,
    maxit = 150,
    abstol = 1e-5,
    reltol = 1e-7,
    trace = 10,
    REPORT = 10,
    vectorize = FALSE
  )
)

.climb_get_season <- function(dates) {
  month <- as.integer(format(as.Date(dates), "%m"))
  ifelse(
    month %in% c(12L, 1L, 2L), "DJF",
    ifelse(month %in% c(3L, 4L, 5L), "MAM",
      ifelse(month %in% c(6L, 7L, 8L), "JJA", "SON")
    )
  )
}

.climb_kge_distance <- function(simulated, observed, epsilon = 1e-12) {
  keep <- is.finite(simulated) & is.finite(observed)
  simulated <- simulated[keep]
  observed <- observed[keep]
  if (length(simulated) < 10L) return(NA_real_)

  observed_sd <- stats::sd(observed)
  simulated_sd <- stats::sd(simulated)
  if (!is.finite(observed_sd) || !is.finite(simulated_sd)) return(NA_real_)
  if (observed_sd < epsilon || simulated_sd < epsilon) {
    return(abs(mean(simulated) - mean(observed)) /
      (abs(mean(observed)) + epsilon))
  }

  correlation <- suppressWarnings(stats::cor(simulated, observed))
  if (!is.finite(correlation)) return(NA_real_)
  alpha <- simulated_sd / (observed_sd + epsilon)
  beta <- mean(simulated) / (mean(observed) + epsilon)
  sqrt((correlation - 1)^2 + (alpha - 1)^2 + (beta - 1)^2)
}

.climb_seasonal_kge_rms <- function(simulated, observed, dates, min_n = 50L) {
  season <- .climb_get_season(dates)
  values <- numeric(0)
  weights <- numeric(0)

  for (current_season in c("DJF", "MAM", "JJA", "SON")) {
    index <- which(season == current_season)
    if (length(index) < min_n) next
    value <- .climb_kge_distance(simulated[index], observed[index])
    if (!is.finite(value)) next
    values <- c(values, value)
    weights <- c(weights, length(index))
  }

  if (!length(values)) return(NA_real_)
  sqrt(sum(weights * values^2) / sum(weights))
}

.climb_classify_climate <- function(ai_unep) {
  if (!is.finite(ai_unep)) {
    return(list(lower = 1, upper = 12, start = 6, condition = "Unknown"))
  }
  if (ai_unep < 0.05) {
    return(list(lower = 1, upper = 3, start = 1.5, condition = "Hyper-Arid"))
  }
  if (ai_unep < 0.20) {
    return(list(lower = 1, upper = 4, start = 2.5, condition = "Arid"))
  }
  if (ai_unep < 0.50) {
    return(list(lower = 2, upper = 7, start = 4.5, condition = "Semi-Arid"))
  }
  if (ai_unep < 0.65) {
    return(list(lower = 3, upper = 10, start = 6, condition = "Dry Sub-Humid"))
  }
  list(lower = 4, upper = 12, start = 8, condition = "Humid")
}

.climb_kd_bounds <- function(texture_group) {
  if (length(texture_group) != 1L || is.na(texture_group) || !nzchar(texture_group)) {
    return(c(0.1, 120))
  }
  switch(
    texture_group,
    Fine = c(0.1, 50),
    Medium = c(0.5, 120),
    Coarse = c(2, 200),
    c(0.1, 120)
  )
}

.climb_station_record <- function(station_id) {
  path <- system.file(
    "extdata", "CLIMB_model_parameters.csv",
    package = "climbR"
  )
  if (!nzchar(path)) {
    stop("The station metadata table is missing from climbR.", call. = FALSE)
  }
  records <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  record <- records[as.character(records$station_id) == as.character(station_id), , drop = FALSE]
  if (nrow(record) != 1L) {
    stop(sprintf("Station ID %s is not uniquely defined in climbR.", station_id), call. = FALSE)
  }
  record
}

.climb_parameter_table <- function(forcing, texture_group_surf,
                                   texture_group_prof, climate) {
  quantile_sm <- function(probability) {
    as.numeric(stats::quantile(
      forcing$SMs_obs, probability,
      na.rm = TRUE, names = FALSE
    ))
  }

  q03 <- quantile_sm(0.03)
  q10 <- quantile_sm(0.10)
  q15 <- quantile_sm(0.15)
  q18 <- quantile_sm(0.18)
  q20 <- quantile_sm(0.20)
  q22 <- quantile_sm(0.22)
  q75 <- quantile_sm(0.75)
  q80 <- quantile_sm(0.80)
  max_sms <- max(forcing$SMs_obs, na.rm = TRUE)

  is_fine_surf <- isTRUE(texture_group_surf == "Fine")
  is_fine_prof <- isTRUE(texture_group_prof == "Fine")

  if (climate$condition %in% c("Arid", "Hyper-Arid")) {
    smtd_ss_lower <- max(0.02, q22)
    smwt_ss_lower <- max(q80 + 0.03, smtd_ss_lower + 0.08)
    smcap_ss_lower <- max(0.1, q80, smwt_ss_lower + 0.03)
    smcap_ss_upper <- max_sms + 0.12
    smwt_ss_upper <- min(max_sms + 0.08, smcap_ss_upper - 0.03)
    smtd_ss_upper <- min(q75, smwt_ss_upper - 0.08)
  } else if (is_fine_prof) {
    smcap_ss_lower <- max(0.1, q80)
    smcap_ss_upper <- max_sms + 0.10
    smwt_ss_lower <- q20
    smwt_ss_upper <- q80
    smtd_ss_lower <- max(0.02, q03)
    smtd_ss_upper <- q22
  } else if (isTRUE(texture_group_prof == "Coarse")) {
    smcap_ss_lower <- max(0.1, q75)
    smcap_ss_upper <- max_sms + 0.05
    smwt_ss_lower <- q10
    smwt_ss_upper <- q75
    smtd_ss_lower <- max(0.02, q03)
    smtd_ss_upper <- q15
  } else {
    smcap_ss_lower <- max(0.1, q75)
    smcap_ss_upper <- max_sms + 0.06
    smwt_ss_lower <- q18
    smwt_ss_upper <- q75
    smtd_ss_lower <- max(0.02, q03)
    smtd_ss_upper <- q18
  }

  if (is_fine_surf) {
    smwt_s_lower <- q20
    smwt_s_upper <- q80
    smtd_s_lower <- max(0.02, q03)
    smtd_s_upper <- q15
  } else if (isTRUE(texture_group_surf == "Coarse")) {
    smwt_s_lower <- q10
    smwt_s_upper <- q75
    smtd_s_lower <- max(0.02, q03)
    smtd_s_upper <- q10
  } else {
    smwt_s_lower <- q18
    smwt_s_upper <- q80
    smtd_s_lower <- max(0.02, q03)
    smtd_s_upper <- q15
  }

  kd_s <- .climb_kd_bounds(texture_group_surf)
  kd_ss <- .climb_kd_bounds(texture_group_prof)
  if (is_fine_prof) kd_ss[2] <- min(kd_ss[2], 30)

  dstorm_start <- climate$start + if (is_fine_surf) 0.5 else 0
  dstorm_start <- min(max(dstorm_start, climate$lower), climate$upper)

  lower <- c(
    smtd_ss_lower, smwt_ss_lower, 1.5, max_sms, smcap_ss_lower,
    1.5, 1.5, kd_s[1], kd_ss[1], smwt_s_lower, smtd_s_lower,
    0.5, climate$lower
  )
  upper <- c(
    smtd_ss_upper, smwt_ss_upper, 10, max_sms + 0.05, smcap_ss_upper,
    if (is_fine_surf) 6 else 8, 6, kd_s[2], kd_ss[2],
    smwt_s_upper, smtd_s_upper, 7, climate$upper
  )
  start <- c(
    mean(c(smtd_ss_lower, smtd_ss_upper)),
    mean(c(smwt_ss_lower, smwt_ss_upper)),
    4,
    max_sms + 0.001,
    min(max(max_sms + 0.02, smcap_ss_lower), smcap_ss_upper),
    3, 3, mean(kd_s), mean(kd_ss),
    mean(c(smwt_s_lower, smwt_s_upper)),
    mean(c(smtd_s_lower, smtd_s_upper)),
    2.5,
    dstorm_start
  )

  names(lower) <- names(upper) <- names(start) <- .climb_parameter_names
  start <- pmin(pmax(start, lower), upper)
  data.frame(
    param = .climb_parameter_names,
    lower = unname(lower),
    upper = unname(upper),
    start = unname(start),
    stringsAsFactors = FALSE
  )
}

.climb_homogeneous_parameter_table <- function(forcing, texture_group_surf,
                                                texture_group_prof, climate) {
  qsm <- function(p) as.numeric(stats::quantile(forcing$SMs_obs, p, na.rm = TRUE, names = FALSE))
  q03 <- qsm(0.03); q18 <- qsm(0.18); q20 <- qsm(0.20)
  q75 <- qsm(0.75); q80 <- qsm(0.80)
  max_sms <- max(forcing$SMs_obs, na.rm = TRUE)
  smtd_lower <- max(0.005, min(q03, q18 - 0.03))
  smtd_upper <- min(q18, q20 - 0.03)
  smwt_lower <- max(q20, smtd_lower + 0.03)
  smwt_upper <- max(smwt_lower + 0.01, if (isTRUE(texture_group_prof == "Fine")) q80 else q75)
  smcap_lower <- max(max_sms, smwt_lower + 0.03)
  smcap_upper <- max(smcap_lower + 0.03, max_sms + if (isTRUE(texture_group_prof == "Fine")) 0.10 else 0.06)
  if (smtd_upper <= smtd_lower) smtd_upper <- smtd_lower + 0.01
  if (smwt_upper <= smwt_lower) smwt_upper <- smwt_lower + 0.01
  if (smcap_upper <= smcap_lower) smcap_upper <- smcap_lower + 0.03
  ks_s <- .climb_kd_bounds(texture_group_surf)
  ks_ss <- .climb_kd_bounds(texture_group_prof)
  if (isTRUE(texture_group_prof == "Fine")) ks_ss[2] <- min(ks_ss[2], 30)
  ks_lower <- max(ks_s[1], ks_ss[1]); ks_upper <- min(ks_s[2], ks_ss[2])
  if (!is.finite(ks_lower) || !is.finite(ks_upper) || ks_upper <= ks_lower) {
    ks_lower <- 0.1; ks_upper <- 120
  }
  lower <- c(smtd_lower, smwt_lower, 1.5, smcap_lower, 1.5, ks_lower, 0.5, climate$lower)
  upper <- c(smtd_upper, smwt_upper, 10, smcap_upper, 6, ks_upper, 7, climate$upper)
  start <- c(mean(c(smtd_lower, smtd_upper)), mean(c(smwt_lower, smwt_upper)), 4,
             min(max(max_sms + 0.01, smcap_lower), smcap_upper), 3,
             mean(c(ks_lower, ks_upper)), 2.5,
             min(max(climate$start, climate$lower), climate$upper))
  data.frame(param = .climb_homogeneous_parameter_names, lower = lower,
             upper = upper, start = pmin(pmax(start, lower), upper),
             stringsAsFactors = FALSE)
}

.climb_failed_calibration <- function(record, climate, parameter_table = NULL,
                                      reason = "Calibration input was invalid.",
                                      calibration = "surface_flux",
                                      parameterization = "surface_subsurface") {
  value_names <- if (parameterization == "homogeneous") .climb_homogeneous_parameter_names else .climb_parameter_names
  values <- rep(NA_real_, length(value_names))
  names(values) <- value_names
  kd_s <- if (is.null(parameter_table)) c(NA_real_, NA_real_) else {
    parameter_table[parameter_table$param == "kD_s", c("lower", "upper")]
  }
  kd_ss <- if (is.null(parameter_table)) c(NA_real_, NA_real_) else {
    parameter_table[parameter_table$param == "kD_ss", c("lower", "upper")]
  }

  data.frame(
    station_id = as.character(record$station_id[1]),
    station_name = as.character(record$station_name[1]),
    lon = as.numeric(record$lon[1]),
    lat = as.numeric(record$lat[1]),
    AI_UNEP = as.numeric(record$AI_UNEP[1]),
    climate_condition = climate$condition,
    dstorm_lower = climate$lower,
    dstorm_upper = climate$upper,
    dstorm_start = climate$start,
    texture_class_surf = as.character(record$texture_class_surf[1]),
    texture_group_surf = as.character(record$texture_group_surf[1]),
    texture_class_prof = as.character(record$texture_class_prof[1]),
    texture_group_prof = as.character(record$texture_group_prof[1]),
    kD_s_lower = if (is.null(parameter_table)) NA_real_ else kd_s$lower,
    kD_s_upper = if (is.null(parameter_table)) NA_real_ else kd_s$upper,
    kD_ss_lower = if (is.null(parameter_table)) NA_real_ else kd_ss$lower,
    kD_ss_upper = if (is.null(parameter_table)) NA_real_ else kd_ss$upper,
    objective_value = 1e6,
    calibration_ok = FALSE,
    calibration_message = reason,
    calibration = calibration,
    parameterization = parameterization,
    as.list(values),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

.calibrate_one_station <- function(station_id, pso_control, seed,
                                   calibration = "surface_flux",
                                   parameterization = "surface_subsurface",
                                   particle_cluster = NULL,
                                   forcing_all = NULL,
                                   record = NULL,
                                   calibration_targets = NULL,
                                   parameter_bounds = NULL) {
  if (is.null(record)) record <- .climb_station_record(station_id)
  station_id <- as.character(record$station_id[1])
  ai_unep <- as.numeric(record$AI_UNEP[1])
  climate <- .climb_classify_climate(ai_unep)
  if (is.null(forcing_all)) forcing_all <- get_climb_forcing(station_id)
  if (is.null(calibration_targets)) {
    calibration_targets <- if (calibration == "profile") {
      c("SSM", "RZSM")
    } else {
      c("SSM", "ET")
    }
  }
  training_n <- floor(0.7 * nrow(forcing_all))

  if (training_n < 1L) {
    return(.climb_failed_calibration(record, climate, reason = "No training data were available.", calibration = calibration, parameterization = parameterization))
  }
  forcing <- forcing_all[seq_len(training_n), , drop = FALSE]
  initial_index <- which(is.finite(forcing$SMs_obs))[1]
  initial_condition <- if (is.na(initial_index)) NA_real_ else forcing$SMs_obs[initial_index]
  max_sms <- suppressWarnings(max(forcing$SMs_obs, na.rm = TRUE))

  if (!is.finite(initial_condition) || !is.finite(max_sms)) {
    return(.climb_failed_calibration(
      record, climate,
      reason = "Surface soil-moisture observations could not initialize calibration.",
      calibration = calibration, parameterization = parameterization
    ))
  }

  table_function <- if (parameterization == "homogeneous") {
    .climb_homogeneous_parameter_table
  } else .climb_parameter_table
  parameter_table <- if (is.null(parameter_bounds)) {
    table_function(forcing,
      as.character(record$texture_group_surf[1]),
      as.character(record$texture_group_prof[1]), climate)
  } else {
    parameter_bounds
  }
  if (any(!is.finite(unlist(parameter_table[c("lower", "upper", "start")]))) ||
      any(parameter_table$lower > parameter_table$upper)) {
    return(.climb_failed_calibration(
      record, climate, parameter_table,
      reason = "Station-specific parameter bounds were invalid.",
      calibration = calibration, parameterization = parameterization
    ))
  }

  alpha <- .extract_alpha(as.numeric(record$lon[1]), as.numeric(record$lat[1]))
  model_forcing <- data.frame(
    Rad = forcing$net_radiation,
    Tmean = forcing$air_temperature,
    PCP = forcing$precipitation,
    RH = forcing$relative_humidity
  )
  precomputed_forcing <- .precompute_climb_forcing(model_forcing, alpha)
  dates <- .as_climb_date(forcing$date, "the calibration date column")
  evaluation_index <- if (nrow(forcing) > .climb_calibration_defaults$spinup) {
    seq.int(.climb_calibration_defaults$spinup + 1L, nrow(forcing))
  } else {
    integer(0)
  }
  observed_sms <- forcing$SMs_obs
  observed_et <- forcing$ET_obs
  observed_smp <- forcing$SMp_obs

  objective <- function(parameters) {
    tryCatch({
      if (any(!is.finite(parameters))) return(1e6)

      model_parameters <- if (parameterization == "homogeneous") {
        .expand_homogeneous_parameters(parameters)
      } else parameters
      smtd_ss <- model_parameters[1]
      smwt_ss <- model_parameters[2]
      mr <- model_parameters[3]
      smcap_s <- model_parameters[4]
      smcap_ss <- model_parameters[5]
      smwt_s <- model_parameters[10]
      smtd_s <- model_parameters[11]

      if (!(smtd_s < smwt_s && smwt_s < smcap_s)) return(1e6)
      if (!(smtd_ss < smwt_ss && smwt_ss < smcap_ss)) return(1e6)

      coupling_s <- (smwt_s - smtd_s) * mr
      coupling_ss <- (smwt_ss - smtd_ss) * mr
      constraints_ok <-
        smcap_s > smwt_s + 0.03 &&
        smcap_ss > smwt_ss + 0.03 &&
        smwt_s > smtd_s + 0.03 &&
        smwt_ss > smtd_ss + 0.03 &&
        is.finite(coupling_s) && is.finite(coupling_ss) &&
        coupling_s >= 0.60 && coupling_ss >= 0.50
      if (!constraints_ok || length(evaluation_index) < 10L) return(1e6)

      simulation <- .CLIMB_model_cpp(
        model_parameters, initial_condition, precomputed_forcing
      )
      simulation$P <- model_forcing$PCP
      ii <- evaluation_index

      valid_sms <- which(is.finite(observed_sms[ii]) & is.finite(simulation$SMs[ii]))
      if (length(valid_sms) < 30L) return(1e6)

      sms_obs <- observed_sms[ii][valid_sms]
      sms_sim <- simulation$SMs[ii][valid_sms]
      dates_sms <- dates[ii][valid_sms]

      sms_bias <- abs(mean(sms_sim, na.rm = TRUE) - mean(sms_obs, na.rm = TRUE))
      sms_q05_bias <- abs(
        as.numeric(stats::quantile(sms_sim, 0.05, na.rm = TRUE)) -
          as.numeric(stats::quantile(sms_obs, 0.05, na.rm = TRUE))
      )
      sms_q95_bias <- abs(
        as.numeric(stats::quantile(sms_sim, 0.95, na.rm = TRUE)) -
          as.numeric(stats::quantile(sms_obs, 0.95, na.rm = TRUE))
      )
      if (any(!is.finite(c(sms_bias, sms_q05_bias, sms_q95_bias)))) return(1e6)

      sms_distance <- .climb_seasonal_kge_rms(sms_sim, sms_obs, dates_sms, min_n = 50L)
      if (!is.finite(sms_distance)) return(1e6)

      target_metric <- function(observed, simulated) {
        valid <- which(is.finite(observed[ii]) & is.finite(simulated[ii]))
        if (length(valid) < 30L) return(NULL)
        observed_values <- observed[ii][valid]
        simulated_values <- simulated[ii][valid]
        distance <- .climb_seasonal_kge_rms(
          simulated_values, observed_values, dates[ii][valid], min_n = 50L
        )
        bias <- abs(mean(simulated_values) - mean(observed_values))
        if (!is.finite(distance) || !is.finite(bias)) return(NULL)
        list(distance = distance, bias = bias)
      }
      et_metric <- if ("ET" %in% calibration_targets) {
        target_metric(observed_et, simulation$ET)
      } else NULL
      rzsm_metric <- if ("RZSM" %in% calibration_targets) {
        target_metric(observed_smp, simulation$SMp)
      } else NULL
      if (("ET" %in% calibration_targets && is.null(et_metric)) ||
          ("RZSM" %in% calibration_targets && is.null(rzsm_metric))) {
        return(1e6)
      }

      total_storage <- with(
        simulation,
        SMs * 50 + SM2 * 50 + SM3 * 100 + SM4 * 300 + SM5 * 500
      )
      storage <- total_storage[ii]
      finite_storage <- which(is.finite(storage))
      if (length(finite_storage) < 2L) return(1e6)

      precipitation_sum <- sum(simulation$P[ii], na.rm = TRUE)
      drainage_sum <- sum(simulation$L[ii], na.rm = TRUE)
      runoff_sum <- sum(simulation$Q[ii], na.rm = TRUE)
      et_sum <- sum(simulation$ET[ii], na.rm = TRUE)
      runoff_ratio <- if (is.finite(precipitation_sum) && precipitation_sum > 0) {
        runoff_sum / precipitation_sum
      } else {
        NA_real_
      }
      drainage_ratio <- if (is.finite(precipitation_sum) && precipitation_sum > 0) {
        drainage_sum / precipitation_sum
      } else {
        NA_real_
      }
      if (!is.finite(runoff_ratio)) return(1e6)

      storage_change <- storage[finite_storage[length(finite_storage)]] -
        storage[finite_storage[1]]
      residual <- precipitation_sum -
        (drainage_sum + runoff_sum + et_sum + storage_change)
      water_balance_error <- abs(residual) / length(ii)
      if (!is.finite(water_balance_error)) return(1e6)

      output_ok <-
        all(simulation$Q[ii] >= -1e-8, na.rm = TRUE) &&
        all(simulation$Q[ii] <= simulation$P[ii] + 1e-8, na.rm = TRUE) &&
        runoff_ratio >= 0
      if (!output_ok) return(1e6)

      legacy_profile <- identical(calibration_targets, c("SSM", "RZSM"))
      if (legacy_profile) {
        total_error <- 0.40 * sms_distance + 0.40 * rzsm_metric$distance +
          0.20 * water_balance_error + 0.50 * sms_bias + 0.75 * rzsm_metric$bias
      } else {
        distances <- c(SSM = sms_distance, WB = water_balance_error)
        base_weights <- c(SSM = 0.45, ET = 0.30, RZSM = 0.30, WB = 0.25)
        if ("ET" %in% calibration_targets) {
          distances <- c(distances, ET = pmin(et_metric$distance, 2))
        }
        if ("RZSM" %in% calibration_targets) {
          distances <- c(distances, RZSM = rzsm_metric$distance)
        }
        weights <- base_weights[names(distances)]
        weights <- weights / sum(weights)
        total_error <- sum(weights * distances) + 1.0 * sms_bias +
          0.5 * sms_q05_bias + 0.25 * sms_q95_bias
        if ("RZSM" %in% calibration_targets) {
          total_error <- total_error + 0.75 * rzsm_metric$bias
        }
      }

      drainage_mean <- mean(simulation$L[ii], na.rm = TRUE)
      drainage_max <- max(simulation$L[ii], na.rm = TRUE)
      precipitation_mean <- mean(simulation$P[ii], na.rm = TRUE)
      precipitation_q95 <- as.numeric(stats::quantile(
        simulation$P[ii], 0.95, na.rm = TRUE
      ))
      w_l <- .climb_calibration_defaults$w_L

      if (is.finite(drainage_mean) && is.finite(precipitation_mean) &&
          precipitation_mean > 0 && drainage_mean > 0.4 * precipitation_mean) {
        total_error <- total_error + w_l *
          (drainage_mean - 0.4 * precipitation_mean)
      }
      if (is.finite(drainage_max) && is.finite(precipitation_q95) &&
          precipitation_q95 > 0 && drainage_max > precipitation_q95) {
        total_error <- total_error + w_l *
          (drainage_max - precipitation_q95) / max(precipitation_q95, 1)
      }
      if (runoff_ratio > 0.70) {
        total_error <- total_error + 0.5 * (runoff_ratio - 0.70)
      }
      if (is.finite(drainage_ratio) && runoff_ratio > 0.50 &&
          drainage_ratio < 0.005) {
        total_error <- total_error +
          0.5 * (runoff_ratio - 0.50) + 1.0 * (0.005 - drainage_ratio)
      }
      as.numeric(total_error)
    }, error = function(error) {
      1e6
    })
  }

  set.seed(seed)
  optimization <- tryCatch(
    if (is.null(particle_cluster)) {
      pso::psoptim(
        par = parameter_table$start,
        fn = objective,
        lower = parameter_table$lower,
        upper = parameter_table$upper,
        control = pso_control
      )
    } else {
      .climb_psoptim_parallel(
        par = parameter_table$start,
        fn = objective,
        lower = parameter_table$lower,
        upper = parameter_table$upper,
        control = pso_control,
        cluster = particle_cluster
      )
    },
    error = function(error) {
      list(
        par = parameter_table$start,
        value = 1e6,
        message = conditionMessage(error)
      )
    }
  )
  names(optimization$par) <- if (parameterization == "homogeneous") {
    .climb_homogeneous_parameter_names
  } else .climb_parameter_names

  kd_s <- parameter_table[parameter_table$param == "kD_s", ]
  kd_ss <- parameter_table[parameter_table$param == "kD_ss", ]
  if (parameterization == "homogeneous") {
    ks <- parameter_table[parameter_table$param == "kD", ]
    kd_s <- kd_ss <- data.frame(lower = ks$lower, upper = ks$upper)
  }
  dstorm <- parameter_table[parameter_table$param == "dstorm", ]
  message_text <- if (!is.null(optimization$message)) {
    as.character(optimization$message)
  } else if (is.finite(optimization$value) && optimization$value < 1e5) {
    "Calibration completed."
  } else {
    "Calibration did not find an acceptable parameter set."
  }

  data.frame(
    station_id = station_id,
    station_name = as.character(record$station_name[1]),
    lon = as.numeric(record$lon[1]),
    lat = as.numeric(record$lat[1]),
    AI_UNEP = ai_unep,
    climate_condition = climate$condition,
    dstorm_lower = dstorm$lower,
    dstorm_upper = dstorm$upper,
    dstorm_start = dstorm$start,
    texture_class_surf = as.character(record$texture_class_surf[1]),
    texture_group_surf = as.character(record$texture_group_surf[1]),
    texture_class_prof = as.character(record$texture_class_prof[1]),
    texture_group_prof = as.character(record$texture_group_prof[1]),
    kD_s_lower = kd_s$lower,
    kD_s_upper = kd_s$upper,
    kD_ss_lower = kd_ss$lower,
    kD_ss_upper = kd_ss$upper,
    objective_value = as.numeric(optimization$value),
    calibration_ok = is.finite(optimization$value) && optimization$value < 1e5,
    calibration_message = message_text,
    calibration = calibration,
    parameterization = parameterization,
    ndomain = if (parameterization == "homogeneous") 1L else 2L,
    calibration_targets = paste(calibration_targets, collapse = "+"),
    as.list(optimization$par),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

#' Calibrate CLIMB parameters
#'
#' Calibrates the 13 CLIMB parameters with the station-specific bounds,
#' physical constraints, seasonal KGE objective, evapotranspiration target,
#' and water-balance penalties used by the original CLIMB calibration.
#'
#' @param station_id One or more station IDs from [list_climb_stations()]. If
#'   `NULL`, every packaged station is calibrated.
#' @param cores Number of parallel worker processes. For one station, values
#'   greater than one evaluate independent PSO particles concurrently. For
#'   multiple stations, workers are assigned across stations. The default is
#'   one for predictable resource use. Parallel execution uses a
#'   Windows-compatible PSOCK cluster.
#' @param control Legacy named list overriding entries in the original PSO
#'   control: `s = 50`, `maxit = 150`, `abstol = 1e-5`, `reltol = 1e-7`,
#'   `trace = 10`, `REPORT = 10`, and `vectorize = FALSE`.
#' @param seed Integer random seed. Each station uses this seed, matching the
#'   original calibration's reproducible station-level initialization.
#' @param output_file Optional CSV filename for the calibrated parameter table.
#' @param calibration Legacy calibration constraint retained for reproducible
#'   scripts. New code should use `calibration_targets`.
#' @param parameterization Legacy structure argument retained for reproducible
#'   scripts. `"surface_subsurface"` uses 13 parameters and
#'   `"homogeneous"` for the eight shared, vertically homogeneous parameters:
#'   `SMTD`, `SMWT`, `mr`, `SMcap`, `b`, `kD`, `q`, and `dstorm`.
#' @param data Optional user dataset returned by [prepare_climb_input()]. When
#'   supplied, `station_id` must be `NULL` and calibration is independent of
#'   the packaged USCRN station catalog.
#' @param ndomain Number of parameter domains: `1` is a single, vertically
#'   homogeneous domain; `2` uses separate surface and subsurface parameter
#'   sets. This does not change CLIMB's five computational soil layers.
#' @param calibration_targets Calibration observations, supplied as `1`
#'   (SSM), `2` (SSM + ET), `3` (SSM + ET + RZSM), or the corresponding
#'   character vector.
#' @param parameter_bounds Optional edited table returned by
#'   [climb_parameter_bounds()]. `NULL` uses the manuscript-based defaults.
#' @param pso_control Optional named list overriding the manuscript PSO
#'   defaults. This is the general-user equivalent of the existing `control`
#'   argument; do not supply both.
#' @return A `climb_calibration` data frame with one row per requested station.
#' @export
calibrate_climb <- function(station_id = NULL, cores = 1L, control = list(),
                            seed = 100L, output_file = NULL,
                            calibration = c("surface_flux", "profile"),
                            parameterization = c("surface_subsurface", "homogeneous"),
                            data = NULL, ndomain = NULL,
                            calibration_targets = NULL,
                            parameter_bounds = NULL,
                            pso_control = list()) {
  legacy_calibration_used <- !missing(calibration)
  legacy_parameterization_used <- !missing(parameterization)
  calibration <- match.arg(calibration)
  parameterization <- match.arg(parameterization)

  if (legacy_calibration_used && !is.null(calibration_targets)) {
    stop("Supply either `calibration_targets` or the legacy `calibration` argument, not both.",
      call. = FALSE)
  }
  if (legacy_parameterization_used && !is.null(ndomain)) {
    stop("Supply either `ndomain` or the legacy `parameterization` argument, not both.",
      call. = FALSE)
  }
  if (legacy_calibration_used) {
    warning(
      "`calibration` is retained for compatibility; prefer `calibration_targets`. Note that target configuration 3 includes SSM, ET, and RZSM.",
      call. = FALSE
    )
  }
  if (legacy_parameterization_used) {
    warning(
      "`parameterization` is retained for compatibility; prefer `ndomain = 1` or `ndomain = 2`.",
      call. = FALSE
    )
  }

  if (!is.null(ndomain)) {
    ndomain <- .climb_validate_ndomain(ndomain)
    parameterization <- if (ndomain == 1L) "homogeneous" else "surface_subsurface"
  } else {
    ndomain <- if (parameterization == "homogeneous") 1L else 2L
  }
  targets <- if (is.null(calibration_targets)) {
    if (calibration == "profile") c("SSM", "RZSM") else c("SSM", "ET")
  } else {
    .climb_targets(calibration_targets)
  }

  using_user_data <- !is.null(data)
  user_record <- NULL
  if (using_user_data) {
    if (!is.null(station_id)) {
      stop("Supply either prepared `data` or `station_id`, not both.", call. = FALSE)
    }
    user_record <- .climb_input_record(data)
    requested <- as.character(user_record$station_id[1])
    training_n <- floor(0.70 * nrow(data))
    first_evaluation <- .climb_calibration_defaults$spinup + 1L
    if (training_n < first_evaluation) {
      stop("Prepared `data` is too short for the 100-day spin-up and calibration period.",
        call. = FALSE)
    }
    .climb_validate_target_data(
      data[seq.int(first_evaluation, training_n), , drop = FALSE],
      targets,
      minimum = 30L
    )
  } else {
    catalog <- list_climb_stations()
    available <- as.character(catalog$station_id)
    requested <- if (is.null(station_id)) available else as.character(station_id)
    if (!length(requested) || anyNA(requested) || any(!nzchar(requested))) {
      stop("`station_id` must contain one or more non-missing station IDs.", call. = FALSE)
    }
    if (anyDuplicated(requested)) {
      stop("`station_id` cannot contain duplicates.", call. = FALSE)
    }
    unknown <- setdiff(requested, available)
    if (length(unknown)) {
      stop(
        "Unknown station ID(s): ", paste(unknown, collapse = ", "),
        ". Use `list_climb_stations()` to see valid IDs.",
        call. = FALSE
      )
    }
  }

  expected_parameters <- if (ndomain == 1L) {
    .climb_homogeneous_parameter_names
  } else {
    .climb_parameter_names
  }
  if (!is.null(parameter_bounds)) {
    if (!using_user_data && length(requested) != 1L) {
      stop("Custom `parameter_bounds` require one prepared dataset or one station.",
        call. = FALSE)
    }
    parameter_bounds <- .climb_validate_bounds(parameter_bounds, expected_parameters)
  }

  if (length(cores) != 1L || is.na(cores) || !is.finite(cores) || cores < 1 ||
      cores != as.integer(cores)) {
    stop("`cores` must be one positive integer.", call. = FALSE)
  }
  cores <- as.integer(cores)
  if (length(seed) != 1L || is.na(seed) || !is.finite(seed)) {
    stop("`seed` must be one finite integer.", call. = FALSE)
  }
  seed <- as.integer(seed)
  valid_named_list <- function(x) {
    is.list(x) && (!length(x) || (!is.null(names(x)) && all(nzchar(names(x)))))
  }
  if (!valid_named_list(control)) {
    stop("`control` must be a named list.", call. = FALSE)
  }
  if (!valid_named_list(pso_control)) {
    stop("`pso_control` must be a named list.", call. = FALSE)
  }
  if (length(control) && length(pso_control)) {
    stop("Supply PSO overrides through either `pso_control` or `control`, not both.",
      call. = FALSE)
  }
  if (length(control)) {
    warning("`control` is retained for compatibility; prefer `pso_control`.",
      call. = FALSE)
  }
  overrides <- if (length(pso_control)) pso_control else control
  valid_controls <- names(.climb_calibration_defaults$pso_control)
  unknown_controls <- setdiff(names(overrides), valid_controls)
  if (length(unknown_controls)) {
    stop("Unknown PSO control option(s): ", paste(unknown_controls, collapse = ", "), call. = FALSE)
  }
  pso_control <- utils::modifyList(.climb_calibration_defaults$pso_control, overrides)
  integer_controls <- c("s", "maxit", "REPORT")
  invalid_integer <- integer_controls[!vapply(
    pso_control[integer_controls],
    function(x) length(x) == 1L && is.numeric(x) && is.finite(x) && x >= 1 && x == as.integer(x),
    logical(1)
  )]
  if (length(invalid_integer)) {
    stop("These PSO controls must be positive integers: ",
      paste(invalid_integer, collapse = ", "), ".", call. = FALSE)
  }
  tolerance_controls <- c("abstol", "reltol")
  invalid_tolerance <- tolerance_controls[!vapply(
    pso_control[tolerance_controls],
    function(x) length(x) == 1L && is.numeric(x) && is.finite(x) && x >= 0,
    logical(1)
  )]
  if (length(invalid_tolerance)) {
    stop("These PSO controls must be non-negative finite numbers: ",
      paste(invalid_tolerance, collapse = ", "), ".", call. = FALSE)
  }
  if (length(pso_control$trace) != 1L || !is.numeric(pso_control$trace) ||
      !is.finite(pso_control$trace) || pso_control$trace < 0) {
    stop("`pso_control$trace` must be one non-negative finite number.", call. = FALSE)
  }
  if (length(pso_control$vectorize) != 1L || !is.logical(pso_control$vectorize) ||
      is.na(pso_control$vectorize)) {
    stop("`pso_control$vectorize` must be TRUE or FALSE.", call. = FALSE)
  }
  if (isTRUE(pso_control$vectorize)) {
    stop("CLIMB's calibration objective is not vectorized; use `vectorize = FALSE`.",
      call. = FALSE)
  }

  started <- Sys.time()
  parallel_mode <- "serial_asynchronous_pso"
  if (using_user_data && cores == 1L) {
    results <- list(.calibrate_one_station(
      requested[[1L]], pso_control, seed, calibration, parameterization,
      forcing_all = data, record = user_record,
      calibration_targets = targets, parameter_bounds = parameter_bounds
    ))
  } else if (using_user_data) {
    particle_workers <- min(cores, as.integer(pso_control$s))
    cluster <- parallel::makeCluster(particle_workers, type = "PSOCK", outfile = "")
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    package_library <- dirname(find.package("climbR"))
    parallel::clusterCall(cluster, function(package_library) {
      .libPaths(unique(c(package_library, .libPaths())))
      suppressPackageStartupMessages(library(climbR))
      NULL
    }, package_library = package_library)
    results <- list(.calibrate_one_station(
      requested[[1L]], pso_control, seed, calibration, parameterization,
      particle_cluster = cluster, forcing_all = data, record = user_record,
      calibration_targets = targets, parameter_bounds = parameter_bounds
    ))
    parallel_mode <- "parallel_generation_synchronous_pso"
  } else if (cores == 1L) {
    results <- lapply(
      requested, .calibrate_one_station,
      pso_control = pso_control, seed = seed,
      calibration = calibration, parameterization = parameterization,
      calibration_targets = targets, parameter_bounds = parameter_bounds
    )
  } else if (length(requested) == 1L) {
    particle_workers <- min(cores, as.integer(pso_control$s))
    cluster <- parallel::makeCluster(particle_workers, type = "PSOCK", outfile = "")
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    package_library <- dirname(find.package("climbR"))
    parallel::clusterCall(cluster, function(package_library) {
      .libPaths(unique(c(package_library, .libPaths())))
      suppressPackageStartupMessages(library(climbR))
      NULL
    }, package_library = package_library)
    results <- list(.calibrate_one_station(
      requested[[1L]], pso_control, seed, calibration, parameterization,
      particle_cluster = cluster, calibration_targets = targets,
      parameter_bounds = parameter_bounds
    ))
    parallel_mode <- "parallel_generation_synchronous_pso"
  } else {
    station_workers <- min(cores, length(requested))
    cluster <- parallel::makeCluster(station_workers, type = "PSOCK", outfile = "")
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    package_library <- dirname(find.package("climbR"))
    parallel::clusterCall(cluster, function(package_library) {
      .libPaths(unique(c(package_library, .libPaths())))
      suppressPackageStartupMessages(library(climbR))
      NULL
    }, package_library = package_library)
    parallel::clusterSetRNGStream(cluster, iseed = seed)
    results <- parallel::parLapply(
      cluster, requested,
      function(id, pso_control, seed, calibration, parameterization,
               calibration_targets) {
        .calibrate_one_station(
          id, pso_control, seed, calibration, parameterization,
          calibration_targets = calibration_targets
        )
      },
      pso_control = pso_control,
      seed = seed, calibration = calibration,
      parameterization = parameterization,
      calibration_targets = targets
    )
    parallel_mode <- "parallel_across_stations"
  }

  output <- do.call(rbind, results)
  rownames(output) <- NULL
  class(output) <- c("climb_calibration", "data.frame")
  attr(output, "elapsed_minutes") <- as.numeric(difftime(
    Sys.time(), started, units = "mins"
  ))
  attr(output, "pso_control") <- pso_control
  attr(output, "seed") <- seed
  attr(output, "parallel_mode") <- parallel_mode
  attr(output, "workers") <- if (cores == 1L) 1L else if (length(requested) == 1L) {
    min(cores, as.integer(pso_control$s))
  } else {
    min(cores, length(requested))
  }
  attr(output, "calibration") <- calibration
  attr(output, "parameterization") <- parameterization
  attr(output, "ndomain") <- ndomain
  attr(output, "calibration_targets") <- targets

  if (!is.null(output_file)) {
    if (length(output_file) != 1L || is.na(output_file) || !nzchar(output_file)) {
      stop("`output_file` must be `NULL` or one non-empty filename.", call. = FALSE)
    }
    output_directory <- dirname(output_file)
    if (!dir.exists(output_directory)) {
      dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
    }
    output_to_write <- output
    class(output_to_write) <- "data.frame"
    utils::write.csv(output_to_write, output_file, row.names = FALSE)
  }
  output
}

#' @export
print.climb_calibration <- function(x, ...) {
  successful <- sum(x$calibration_ok %in% TRUE, na.rm = TRUE)
  cat("CLIMB parameter calibration\n")
  cat(" Stations:", nrow(x), "\n")
  cat(" Successful:", successful, "\n")
  cat(" Failed:", nrow(x) - successful, "\n")
  cat(" Elapsed minutes:", round(attr(x, "elapsed_minutes"), 2), "\n")
  cat(" Mode:", attr(x, "parallel_mode"), "\n")
  cat(" Workers:", attr(x, "workers"), "\n")
  print.data.frame(
    x[, c("station_id", "station_name", "objective_value", "calibration_ok")],
    row.names = FALSE
  )
  invisible(x)
}
