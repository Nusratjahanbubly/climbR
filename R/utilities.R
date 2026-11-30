priestley_taylor <- function(net_radiation, air_temp, alpha) {
  lambda <- 2.45
  gamma <- 0.066
  es <- 0.6108 * exp((17.27 * air_temp) / (air_temp + 237.3))
  delta <- (4098 * es) / (air_temp + 237.3)^2
  alpha * (delta / (delta + gamma)) * (net_radiation / lambda)
}

sfet_epsilon <- function(air_temp, pressure_kpa = 101.325) {
  lambda_j <- 2.45e6
  cp <- 1004
  qsat <- function(temp_c, p_kpa) {
    es <- 0.6108 * exp((17.27 * temp_c) / (temp_c + 237.3))
    0.622 * es / (p_kpa - 0.378 * es)
  }
  h <- 0.05
  delta_q <- (qsat(air_temp + h, pressure_kpa) -
    qsat(air_temp - h, pressure_kpa)) / (2 * h)
  epsilon <- delta_q * lambda_j / cp
  epsilon[!is.finite(epsilon)] <- NA_real_
  epsilon
}

.extract_alpha <- function(lon, lat) {
  raster_path <- system.file("extdata", "cropPTalpha.tif", package = "climbR")
  if (!nzchar(raster_path)) {
    stop("The packaged cropPTalpha.tif file could not be found.", call. = FALSE)
  }
  alpha_raster <- terra::rast(raster_path)
  point <- terra::vect(
    data.frame(lon = lon, lat = lat),
    geom = c("lon", "lat"), crs = "EPSG:4326"
  )
  raster_crs <- terra::crs(alpha_raster)
  if (!is.na(raster_crs) && nzchar(raster_crs)) {
    point <- terra::project(point, raster_crs)
  }
  extracted <- terra::extract(alpha_raster, point)
  alpha <- as.numeric(extracted[1, 2])
  if (length(alpha) != 1L || !is.finite(alpha)) {
    stop("No valid Priestley-Taylor alpha value was found at the station coordinates.", call. = FALSE)
  }
  alpha
}

.validation_metrics <- function(simulated, observed) {
  keep <- is.finite(simulated) & is.finite(observed)
  simulated <- simulated[keep]
  observed <- observed[keep]
  n <- length(simulated)
  correlation <- if (n > 1L && stats::sd(simulated) > 0 && stats::sd(observed) > 0) {
    stats::cor(simulated, observed)
  } else {
    NA_real_
  }
  data.frame(
    n = n,
    correlation = correlation,
    MAE = if (n) mean(abs(simulated - observed)) else NA_real_,
    R2 = correlation^2,
    bias = if (n) mean(simulated - observed) else NA_real_
  )
}
