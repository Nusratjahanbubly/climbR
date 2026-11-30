#' Retrieve packaged CLIMB forcing and observations
#'
#' @param station_id A calibrated station identifier.
#' @return A data frame ready to pass directly to [run_climb()]. It contains
#'   daily meteorological forcing, surface and profile soil-moisture
#'   observations, and MIRA evapotranspiration estimates.
#' @export
get_climb_forcing <- function(station_id) {
  if (length(station_id) != 1L || is.na(station_id)) {
    stop("`station_id` must be one non-missing station identifier.", call. = FALSE)
  }
  station_id <- as.character(station_id)
  path <- system.file(
    "extdata", "forcing", paste0("station_", station_id, ".rds"),
    package = "climbR"
  )
  if (!nzchar(path)) {
    stop(sprintf("No packaged forcing data were found for station ID %s.", station_id), call. = FALSE)
  }
  forcing <- readRDS(path)
  attr(forcing, "station_id") <- station_id
  forcing
}
