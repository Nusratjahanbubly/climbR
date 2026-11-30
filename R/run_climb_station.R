#' Run a ready-to-use packaged CLIMB station
#'
#' Loads prepared forcing and previously optimized parameters. No calibration
#' is performed.
#'
#' @param station_id One station ID from [list_climb_stations()].
#' @param output_dir Optional directory for simulation, metrics, and plot.
#' @param make_plot Logical; construct the standard five-panel plot.
#' @param plot_args Optional named arguments passed to [plot_climb()].
#' @return A `climb_result`.
#' @export
run_climb_station <- function(station_id, output_dir = NULL,
                              make_plot = TRUE, plot_args = list()) {
  if (length(station_id) != 1L || is.na(station_id) || !nzchar(as.character(station_id))) stop("`station_id` must be one non-missing station ID.", call. = FALSE)
  if (!is.logical(make_plot) || length(make_plot) != 1L || is.na(make_plot)) stop("`make_plot` must be TRUE or FALSE.", call. = FALSE)
  if (!is.list(plot_args) || (length(plot_args) && is.null(names(plot_args)))) stop("`plot_args` must be a named list.", call. = FALSE)
  station_id <- as.character(station_id)
  result <- run_climb(get_climb_forcing(station_id), get_climb_parameters(station_id))
  result$metadata$workflow <- "ready_to_run"
  files <- list(simulation = NULL, metrics = NULL, plot = NULL)
  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    files$simulation <- file.path(output_dir, "daily_simulation.csv")
    files$metrics <- file.path(output_dir, "validation_metrics.csv")
    utils::write.csv(result$data, files$simulation, row.names = FALSE)
    utils::write.csv(result$metrics, files$metrics, row.names = FALSE)
  }
  result$plot <- NULL
  if (make_plot) {
    plot_dir <- if (is.null(output_dir)) NULL else file.path(output_dir, "plots")
    result$plot <- do.call(plot_climb, c(list(result = result, output_dir = plot_dir), plot_args))
    if (!is.null(plot_dir)) {
      safe_name <- gsub("[^A-Za-z0-9_-]+", "_", result$metadata$station_name)
      files$plot <- file.path(plot_dir, paste0("CLIMB_plot_", station_id, "_", safe_name, ".png"))
    }
  }
  result$files <- files
  result
}
