.climb_parameter_names <- c("SMTD_ss", "SMWT_ss", "mr", "SMcap_s", "SMcap_ss", "b_s", "b_ss", "kD_s", "kD_ss", "SMWT_s", "SMTD_s", "q", "dstorm")
.climb_homogeneous_parameter_names <- c("SMTD", "SMWT", "mr", "SMcap", "b", "kD", "q", "dstorm")
.climb_homogeneous_legacy_names <- c("wp", "cp", "mr", "por", "b", "Ks", "q", "dstorm")

.expand_homogeneous_parameters <- function(values) {
  supplied_names <- names(values)
  if (!is.null(supplied_names) && all(.climb_homogeneous_parameter_names %in% supplied_names)) {
    values <- values[.climb_homogeneous_parameter_names]
  } else if (!is.null(supplied_names) && all(.climb_homogeneous_legacy_names %in% supplied_names)) {
    values <- values[.climb_homogeneous_legacy_names]
  }
  values <- as.numeric(values)
  if (length(values) != 8L || any(!is.finite(values))) {
    stop("Single-domain parameters must contain eight finite values.", call. = FALSE)
  }
  names(values) <- .climb_homogeneous_parameter_names
  expanded <- c(
    SMTD_ss = values["SMTD"], SMWT_ss = values["SMWT"], mr = values["mr"],
    SMcap_s = values["SMcap"], SMcap_ss = values["SMcap"],
    b_s = values["b"], b_ss = values["b"],
    kD_s = values["kD"], kD_ss = values["kD"],
    SMWT_s = values["SMWT"], SMTD_s = values["SMTD"],
    q = values["q"], dstorm = values["dstorm"]
  )
  unname(expanded)
}

get_climb_parameters <- function(station_id = NULL, station_name = NULL) {
  if (is.null(station_id) == is.null(station_name)) stop("Supply exactly one of 'station_id' or 'station_name'.", call. = FALSE)
  path <- system.file("extdata", "CLIMB_model_parameters.csv", package = "climbR")
  if (!nzchar(path)) stop("The calibrated parameter table is missing from climbR.", call. = FALSE)
  table <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!is.null(station_id)) selected <- table[as.character(table$station_id) == as.character(station_id), , drop = FALSE]
  if (!is.null(station_name)) selected <- table[table$station_name == station_name, , drop = FALSE]
  if (nrow(selected) == 0L) stop("No calibrated parameter set matched the requested station.", call. = FALSE)
  if (nrow(selected) > 1L) stop("More than one calibrated parameter set matched the requested station.", call. = FALSE)
  missing <- setdiff(c(.climb_parameter_names, "station_id", "station_name", "lon", "lat"), names(selected))
  if (length(missing)) stop("The parameter table is missing: ", paste(missing, collapse = ", "), call. = FALSE)
  values <- as.numeric(selected[1, .climb_parameter_names])
  if (any(!is.finite(values))) stop("The selected parameter set contains non-finite model parameters.", call. = FALSE)
  class(selected) <- c("climb_parameters", "data.frame")
  selected
}

print.climb_parameters <- function(x, ...) {
  cat("CLIMB calibrated parameters\nStation:", x$station_id[1], "-", x$station_name[1], "\n")
  print.data.frame(x[, .climb_parameter_names, drop = FALSE], row.names = FALSE)
  invisible(x)
}

.as_climb_parameter_vector <- function(parameters) {
  if (!is.data.frame(parameters) || nrow(parameters) != 1L) stop("'parameters' must be one row returned by get_climb_parameters().", call. = FALSE)
  has_single_domain <- all(.climb_homogeneous_parameter_names %in% names(parameters)) ||
    all(.climb_homogeneous_legacy_names %in% names(parameters))
  if (has_single_domain &&
      (!all(.climb_parameter_names %in% names(parameters)) ||
       identical(as.character(parameters$parameterization[1]), "homogeneous"))) {
    return(.expand_homogeneous_parameters(parameters[1, , drop = FALSE]))
  }
  missing <- setdiff(.climb_parameter_names, names(parameters))
  if (length(missing)) stop("Missing model parameters: ", paste(missing, collapse = ", "), call. = FALSE)
  values <- as.numeric(parameters[1, .climb_parameter_names])
  names(values) <- .climb_parameter_names
  if (any(!is.finite(values))) stop("All model parameters must be finite.", call. = FALSE)
  values
}
