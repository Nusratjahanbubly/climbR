#' List stations available in climbR
#'
#' Returns the authoritative catalog of stations for which calibrated
#' parameters and packaged forcing data are available. Use a value from the
#' `station_id` column with [get_climb_forcing()] and
#' [get_climb_parameters()].
#'
#' @return A data frame with station identifiers, names, coordinates, climate
#'   conditions, and broad surface and profile soil-texture groups.
#' @export
list_climb_stations <- function() {
  path <- system.file(
    "extdata", "CLIMB_model_parameters.csv",
    package = "climbR"
  )
  if (!nzchar(path)) {
    stop("The station catalog is missing from climbR.", call. = FALSE)
  }

  catalog <- utils::read.csv(
    path,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  columns <- c(
    "station_id", "station_name", "lon", "lat", "climate_condition",
    "texture_group_surf", "texture_group_prof"
  )
  missing <- setdiff(columns, names(catalog))
  if (length(missing)) {
    stop(
      "The station catalog is missing: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }

  catalog <- catalog[, columns, drop = FALSE]
  catalog <- catalog[order(as.numeric(catalog$station_id)), , drop = FALSE]
  rownames(catalog) <- NULL
  catalog
}
