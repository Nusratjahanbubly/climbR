#' Prepare user data for CLIMB
#'
#' Renames and validates a user's daily field-scale data independently of the
#' packaged USCRN station catalog. The returned object can be supplied through
#' the `data` argument of [calibrate_climb()] and directly to [run_climb()].
#'
#' @param data A data frame containing daily forcing and observations.
#' @param date,precipitation,net_radiation,air_temperature,relative_humidity
#'   Column names in `data` for the required daily inputs.
#' @param SSM Column name for observed surface soil moisture.
#' @param ET,RZSM,OpenET Optional column names for evapotranspiration, root-zone
#'   soil moisture, and independent OpenET observations. Use `NULL` when a
#'   variable is unavailable.
#' @param longitude,latitude Site coordinates in decimal degrees (WGS84).
#' @param aridity_index Optional UNEP aridity index. `NA` uses the package's
#'   broad unknown-climate `dstorm` bounds.
#' @param surface_texture,subsurface_texture Broad texture groups: `"Fine"`,
#'   `"Medium"`, `"Coarse"`, or `"Unknown"`.
#' @param site_id,site_name User-defined site identifier and descriptive name.
#' @return A `climb_input` data frame with standardized CLIMB column names and
#'   site metadata stored as attributes.
#' @export
prepare_climb_input <- function(
    data,
    date = "date",
    precipitation = "precipitation",
    net_radiation = "net_radiation",
    air_temperature = "air_temperature",
    relative_humidity = "relative_humidity",
    SSM = "SMs_obs",
    ET = "ET_obs",
    RZSM = "SMp_obs",
    OpenET = "OpenET_obs",
    longitude,
    latitude,
    aridity_index = NA_real_,
    surface_texture = "Unknown",
    subsurface_texture = "Unknown",
    site_id = "user_site",
    site_name = site_id) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.", call. = FALSE)
  }
  if (nrow(data) < 2L) {
    stop("`data` must contain at least two daily records.", call. = FALSE)
  }

  required_selectors <- list(
    date = date,
    precipitation = precipitation,
    net_radiation = net_radiation,
    air_temperature = air_temperature,
    relative_humidity = relative_humidity,
    SMs_obs = SSM
  )
  validate_selector <- function(selector, argument, optional = FALSE) {
    if (optional && is.null(selector)) return(NULL)
    if (length(selector) != 1L || is.na(selector) || !nzchar(selector)) {
      stop(sprintf("`%s` must be one column name%s.", argument,
        if (optional) " or NULL" else ""), call. = FALSE)
    }
    if (!selector %in% names(data)) {
      if (optional) return(NULL)
      stop(sprintf("Column `%s` selected by `%s` was not found in `data`.",
        selector, argument), call. = FALSE)
    }
    selector
  }
  required_selectors <- Map(
    validate_selector,
    required_selectors,
    names(required_selectors),
    MoreArgs = list(optional = FALSE)
  )
  optional_selectors <- list(
    ET_obs = validate_selector(ET, "ET", optional = TRUE),
    SMp_obs = validate_selector(RZSM, "RZSM", optional = TRUE),
    OpenET_obs = validate_selector(OpenET, "OpenET", optional = TRUE)
  )

  prepared <- data.frame(
    date = .as_climb_date(data[[required_selectors$date]], "the selected date column"),
    precipitation = data[[required_selectors$precipitation]],
    net_radiation = data[[required_selectors$net_radiation]],
    air_temperature = data[[required_selectors$air_temperature]],
    relative_humidity = data[[required_selectors$relative_humidity]],
    SMs_obs = data[[required_selectors$SMs_obs]],
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  for (standard_name in names(optional_selectors)) {
    source_name <- optional_selectors[[standard_name]]
    prepared[[standard_name]] <- if (is.null(source_name)) {
      rep(NA_real_, nrow(data))
    } else {
      data[[source_name]]
    }
  }

  numeric_columns <- setdiff(names(prepared), "date")
  nonnumeric <- numeric_columns[!vapply(prepared[numeric_columns], is.numeric, logical(1))]
  if (length(nonnumeric)) {
    stop("These selected variables must be numeric: ",
      paste(nonnumeric, collapse = ", "), ".", call. = FALSE)
  }
  forcing_columns <- c(
    "precipitation", "net_radiation", "air_temperature", "relative_humidity"
  )
  incomplete_forcing <- forcing_columns[
    !vapply(prepared[forcing_columns], function(x) all(is.finite(x)), logical(1))
  ]
  if (length(incomplete_forcing)) {
    stop("Daily meteorological forcing must be finite; check: ",
      paste(incomplete_forcing, collapse = ", "), ".", call. = FALSE)
  }
  if (!any(is.finite(prepared$SMs_obs))) {
    stop("The selected SSM column must contain at least one finite value.", call. = FALSE)
  }
  moisture_columns <- c("SMs_obs", "SMp_obs")
  invalid_moisture <- moisture_columns[vapply(
    prepared[moisture_columns],
    function(x) any(is.finite(x) & (x < 0 | x > 1)),
    logical(1)
  )]
  if (length(invalid_moisture)) {
    stop("Volumetric soil moisture must be between 0 and 1; check: ",
      paste(invalid_moisture, collapse = ", "), ".", call. = FALSE)
  }
  flux_columns <- c("ET_obs", "OpenET_obs")
  invalid_flux <- flux_columns[vapply(
    prepared[flux_columns],
    function(x) any(is.finite(x) & x < 0),
    logical(1)
  )]
  if (length(invalid_flux)) {
    stop("ET observations cannot be negative; check: ",
      paste(invalid_flux, collapse = ", "), ".", call. = FALSE)
  }
  if (any(prepared$precipitation < 0)) {
    stop("Precipitation cannot contain negative values.", call. = FALSE)
  }
  if (any(prepared$relative_humidity < 0 | prepared$relative_humidity > 100)) {
    stop("Relative humidity must be between 0 and 100 percent.", call. = FALSE)
  }
  if (is.unsorted(prepared$date, strictly = TRUE)) {
    stop("Dates must be strictly increasing with no duplicates.", call. = FALSE)
  }
  if (any(diff(prepared$date) != 1)) {
    stop("CLIMB requires a continuous daily record with no missing dates.", call. = FALSE)
  }

  validate_scalar <- function(value, argument, lower = -Inf, upper = Inf,
                              allow_na = FALSE) {
    valid <- length(value) == 1L && is.numeric(value) &&
      ((allow_na && is.na(value)) ||
       (is.finite(value) && value >= lower && value <= upper))
    if (!valid) {
      stop(sprintf("`%s` must be one %snumber between %s and %s.",
        argument, if (allow_na) "finite or missing " else "finite ",
        lower, upper), call. = FALSE)
    }
    as.numeric(value)
  }
  longitude <- validate_scalar(longitude, "longitude", -180, 180)
  latitude <- validate_scalar(latitude, "latitude", -90, 90)
  aridity_index <- validate_scalar(
    aridity_index, "aridity_index", 0, Inf, allow_na = TRUE
  )
  texture_levels <- c("Fine", "Medium", "Coarse", "Unknown")
  validate_texture <- function(value, argument) {
    if (length(value) != 1L || is.na(value) || !value %in% texture_levels) {
      stop(sprintf("`%s` must be one of: %s.", argument,
        paste(texture_levels, collapse = ", ")), call. = FALSE)
    }
    as.character(value)
  }
  surface_texture <- validate_texture(surface_texture, "surface_texture")
  subsurface_texture <- validate_texture(subsurface_texture, "subsurface_texture")
  for (argument in c("site_id", "site_name")) {
    value <- get(argument, inherits = FALSE)
    if (length(value) != 1L || is.na(value) || !nzchar(as.character(value))) {
      stop(sprintf("`%s` must be one non-empty value.", argument), call. = FALSE)
    }
  }

  attr(prepared, "climb_metadata") <- list(
    site_id = as.character(site_id),
    site_name = as.character(site_name),
    lon = longitude,
    lat = latitude,
    AI_UNEP = aridity_index,
    texture_group_surf = surface_texture,
    texture_group_prof = subsurface_texture
  )
  class(prepared) <- c("climb_input", "data.frame")
  prepared
}

.climb_input_record <- function(data) {
  if (!inherits(data, "climb_input")) {
    stop(
      "`data` must be returned by `prepare_climb_input()`.",
      call. = FALSE
    )
  }
  metadata <- attr(data, "climb_metadata", exact = TRUE)
  required <- c(
    "site_id", "site_name", "lon", "lat", "AI_UNEP",
    "texture_group_surf", "texture_group_prof"
  )
  if (!is.list(metadata) || any(!required %in% names(metadata))) {
    stop("The prepared CLIMB input is missing site metadata.", call. = FALSE)
  }
  data.frame(
    station_id = metadata$site_id,
    station_name = metadata$site_name,
    lon = metadata$lon,
    lat = metadata$lat,
    AI_UNEP = metadata$AI_UNEP,
    texture_class_surf = NA_character_,
    texture_group_surf = metadata$texture_group_surf,
    texture_class_prof = NA_character_,
    texture_group_prof = metadata$texture_group_prof,
    stringsAsFactors = FALSE
  )
}

.climb_validate_ndomain <- function(ndomain) {
  if (length(ndomain) != 1L || is.na(ndomain) ||
      !is.numeric(ndomain) || !ndomain %in% c(1, 2)) {
    stop("`ndomain` must be 1 (single-domain) or 2 (surface and subsurface domains).",
      call. = FALSE)
  }
  as.integer(ndomain)
}

.climb_targets <- function(calibration_targets) {
  configurations <- list(
    `1` = "SSM",
    `2` = c("SSM", "ET"),
    `3` = c("SSM", "ET", "RZSM")
  )
  if (is.numeric(calibration_targets)) {
    if (length(calibration_targets) != 1L || is.na(calibration_targets) ||
        !calibration_targets %in% 1:3) {
      stop("Numeric `calibration_targets` must be 1, 2, or 3.", call. = FALSE)
    }
    return(configurations[[as.character(as.integer(calibration_targets))]])
  }
  targets <- unique(toupper(as.character(calibration_targets)))
  if (!length(targets) || anyNA(targets) || any(!targets %in% c("SSM", "ET", "RZSM"))) {
    stop("`calibration_targets` may contain only SSM, ET, and RZSM.", call. = FALSE)
  }
  matched <- vapply(configurations, function(x) setequal(targets, x), logical(1))
  if (!any(matched)) {
    stop(
      "Use one supported target set: SSM; SSM + ET; or SSM + ET + RZSM.",
      call. = FALSE
    )
  }
  configurations[[which(matched)[1L]]]
}

.climb_validate_target_data <- function(data, targets, minimum = 30L) {
  columns <- c(SSM = "SMs_obs", ET = "ET_obs", RZSM = "SMp_obs")
  for (target in targets) {
    column <- columns[[target]]
    if (!column %in% names(data) || sum(is.finite(data[[column]])) < minimum) {
      stop(sprintf(
        "Calibration target %s requires at least %d finite values in `%s`.",
        target, minimum, column
      ), call. = FALSE)
    }
  }
  invisible(TRUE)
}

.climb_default_bounds <- function(data, record, ndomain) {
  training_n <- floor(0.70 * nrow(data))
  forcing <- data[seq_len(training_n), , drop = FALSE]
  climate <- .climb_classify_climate(as.numeric(record$AI_UNEP[1]))
  table_function <- if (ndomain == 1L) {
    .climb_homogeneous_parameter_table
  } else {
    .climb_parameter_table
  }
  table_function(
    forcing,
    as.character(record$texture_group_surf[1]),
    as.character(record$texture_group_prof[1]),
    climate
  )
}

#' Inspect default CLIMB parameter bounds
#'
#' Returns the manuscript-based lower, upper, and starting values that would be
#' used to calibrate a prepared user dataset. The returned table can be edited
#' and supplied to `parameter_bounds` in [calibrate_climb()].
#'
#' @param data A `climb_input` returned by [prepare_climb_input()].
#' @param ndomain Number of hydrologic parameter domains: `1` uses one shared,
#'   vertically homogeneous parameter set; `2` uses separate surface and
#'   subsurface parameter sets. This does not change the five computational
#'   soil layers.
#' @return A data frame with `param`, `lower`, `upper`, and `start` columns.
#' @export
climb_parameter_bounds <- function(data, ndomain = 2L) {
  ndomain <- .climb_validate_ndomain(ndomain)
  record <- .climb_input_record(data)
  .climb_default_bounds(data, record, ndomain)
}

.climb_validate_bounds <- function(bounds, expected_names) {
  if (!is.data.frame(bounds)) {
    stop("`parameter_bounds` must be a data frame.", call. = FALSE)
  }
  required <- c("param", "lower", "upper", "start")
  missing <- setdiff(required, names(bounds))
  if (length(missing)) {
    stop("`parameter_bounds` is missing: ", paste(missing, collapse = ", "),
      ".", call. = FALSE)
  }
  if (anyDuplicated(bounds$param) || !setequal(as.character(bounds$param), expected_names)) {
    stop("`parameter_bounds$param` must contain each parameter exactly once: ",
      paste(expected_names, collapse = ", "), ".", call. = FALSE)
  }
  bounds <- bounds[match(expected_names, bounds$param), required, drop = FALSE]
  for (column in c("lower", "upper", "start")) {
    if (!is.numeric(bounds[[column]]) || any(!is.finite(bounds[[column]]))) {
      stop(sprintf("`parameter_bounds$%s` must contain finite numeric values.",
        column), call. = FALSE)
    }
  }
  if (any(bounds$lower >= bounds$upper)) {
    stop("Every parameter lower bound must be smaller than its upper bound.",
      call. = FALSE)
  }
  if (any(bounds$start < bounds$lower | bounds$start > bounds$upper)) {
    stop("Every parameter start value must lie within its bounds.", call. = FALSE)
  }
  rownames(bounds) <- NULL
  bounds
}
