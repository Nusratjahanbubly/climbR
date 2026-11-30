#' Run the CLIMB soil water model
#'
#' @param forcing A prepared CLIMB data frame. Required columns are `date`,
#'   `precipitation`, `net_radiation`, `air_temperature`,
#'   `relative_humidity`, and `SMs_obs`. Optional validation columns are
#'   `SMp_obs` and `OpenET_obs`; `ET_obs` is the MIRA calibration target.
#' @param parameters One calibrated parameter record.
#' @return A `climb_result` containing daily output, validation-period R and
#'   MAE, parameters, and metadata.
#' @export
run_climb <- function(forcing, parameters) {
  if (!is.data.frame(forcing)) stop("`forcing` must be a data frame.", call. = FALSE)
  forcing_station <- attr(forcing, "station_id", exact = TRUE)
  parameter_station <- if (is.data.frame(parameters) && "station_id" %in% names(parameters)) as.character(parameters$station_id[1]) else NA_character_
  if (!is.null(forcing_station) && !is.na(parameter_station) && !identical(as.character(forcing_station), parameter_station)) {
    stop(sprintf("Packaged forcing is for station %s, but parameters are for station %s.", forcing_station, parameter_station), call. = FALSE)
  }
  required <- c("date", "precipitation", "net_radiation", "air_temperature", "relative_humidity", "SMs_obs")
  missing <- setdiff(required, names(forcing))
  if (length(missing)) stop("Missing required forcing columns: ", paste(missing, collapse = ", "), call. = FALSE)
  if (nrow(forcing) < 2L) stop("`forcing` must contain at least two rows.", call. = FALSE)

  date_text <- as.character(forcing$date)
  dates <- suppressWarnings(as.Date(date_text))
  bad_dates <- is.na(dates)
  dates[bad_dates] <- suppressWarnings(as.Date(date_text[bad_dates], format = "%Y%m%d"))
  if (anyNA(dates)) stop("`date` contains invalid values.", call. = FALSE)
  if (is.unsorted(dates, strictly = TRUE)) stop("`date` must be strictly increasing with no duplicates.", call. = FALSE)
  optional <- intersect(c("SMp_obs", "ET_obs", "OpenET_obs"), names(forcing))
  for (column in c(required[-1], optional)) if (!is.numeric(forcing[[column]])) stop(sprintf("`%s` must be numeric.", column), call. = FALSE)
  if (any(forcing$precipitation < 0, na.rm = TRUE)) stop("`precipitation` cannot contain negative values.", call. = FALSE)
  if (any(forcing$relative_humidity < 0 | forcing$relative_humidity > 100, na.rm = TRUE)) stop("`relative_humidity` must be between 0 and 100 percent.", call. = FALSE)

  initial_index <- which(is.finite(forcing$SMs_obs))[1]
  if (is.na(initial_index)) stop("`SMs_obs` must contain at least one finite value.", call. = FALSE)
  initial_condition <- forcing$SMs_obs[initial_index]
  parameter_vector <- .as_climb_parameter_vector(parameters)
  lon <- as.numeric(parameters$lon[1]); lat <- as.numeric(parameters$lat[1])
  if (!is.finite(lon) || !is.finite(lat)) stop("The parameter record must contain finite `lon` and `lat`.", call. = FALSE)
  alpha <- .extract_alpha(lon, lat)
  model_forcing <- data.frame(Rad = forcing$net_radiation, Tmean = forcing$air_temperature, PCP = forcing$precipitation, RH = forcing$relative_humidity)
  precomputed <- .precompute_climb_forcing(model_forcing, alpha)
  model_output <- .CLIMB_model_cpp(parameter_vector, initial_condition, precomputed)
  model_output$P <- forcing$precipitation

  value_or_na <- function(name) if (name %in% names(forcing)) forcing[[name]] else rep(NA_real_, nrow(forcing))
  output <- data.frame(date = dates, model_output, SMs_obs = forcing$SMs_obs,
                       SMp_obs = value_or_na("SMp_obs"), ET_obs = value_or_na("ET_obs"),
                       OpenET_obs = value_or_na("OpenET_obs"), check.names = FALSE)
  training_end <- floor(0.70 * nrow(output))
  validation_index <- if (training_end < nrow(output)) seq.int(training_end + 1L, nrow(output)) else integer(0)
  metric <- function(variable, simulated, observed, source) {
    keep <- validation_index[is.finite(simulated[validation_index]) & is.finite(observed[validation_index])]
    n <- length(keep)
    r <- if (n > 1L && stats::sd(simulated[keep]) > 0 && stats::sd(observed[keep]) > 0) stats::cor(simulated[keep], observed[keep]) else NA_real_
    data.frame(variable = variable, n = n, R = r,
               MAE = if (n) mean(abs(simulated[keep] - observed[keep])) else NA_real_,
               period = "validation", observation_source = source, stringsAsFactors = FALSE)
  }
  metrics <- rbind(
    metric("SMs", output$SMs, output$SMs_obs, "USCRN surface soil moisture"),
    metric("SMp", output$SMp, output$SMp_obs, "USCRN profile soil moisture"),
    metric("SMacp", output$SMacp, output$SMp_obs, "USCRN profile soil moisture"),
    metric("ET", output$ET, output$OpenET_obs, "OpenET ensemble")
  )
  result <- list(data = output, metrics = metrics, parameters = parameters,
    metadata = list(station_id = parameter_station,
      station_name = if ("station_name" %in% names(parameters)) as.character(parameters$station_name[1]) else NA_character_,
      lon = lon, lat = lat, alphaVal = alpha, ini_condition = initial_condition,
      spinup_days = 100L, calibration_end = dates[training_end],
      validation_start = if (length(validation_index)) dates[validation_index[1]] else as.Date(NA), engine = "C++"))
  class(result) <- "climb_result"
  result
}

#' @export
print.climb_result <- function(x, ...) {
  cat("CLIMB result\n Station:", x$metadata$station_id, "-", x$metadata$station_name,
      "\n Period:", format(min(x$data$date)), "to", format(max(x$data$date)),
      "\n Validation begins:", format(x$metadata$validation_start), "\n\n")
  print(x$metrics, row.names = FALSE)
  invisible(x)
}

#' @export
plot.climb_result <- function(x, ...) plot_climb(x, ...)
