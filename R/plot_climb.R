# Declare data-frame column names used by ggplot2's data-masking interface.
utils::globalVariables(c(
  "date", "SMs", "SMs_obs", "SMp", "SMp_obs", "SMacp",
  "ET", "OpenET_obs", "P", "Q"
))

#' Plot CLIMB simulation and validation time series
#'
#' @param result A `climb_result` returned by [run_climb()].
#' @param base_size Base font size for all five panels.
#' @param output_dir Directory where the PNG file is saved. Use `NULL` to skip saving.
#' @param width,height Output image dimensions in inches.
#' @param dpi Output image resolution in dots per inch.
#' @return A patchwork object containing five vertically aligned panels.
#' @export
plot_climb <- function(
    result,
    base_size = 10,
    output_dir = NULL,
    width = 16,
    height = 9,
    dpi = 300) {
  if (!inherits(result, "climb_result")) {
    stop("`result` must be returned by `run_climb()`.", call. = FALSE)
  }
  d <- result$data
  if (!is.data.frame(d) || !"date" %in% names(d)) {
    stop("`result$data` must contain a `date` column.", call. = FALSE)
  }
  d$date <- .as_climb_date(d$date, "`result$data$date`")
  annotation_date <- max(d$date)
  metric_label <- function(variable) {
    row <- result$metrics[result$metrics$variable == variable, , drop = FALSE]
    if (!nrow(row) || !is.finite(row$R[1]) || !is.finite(row$MAE[1])) return(NULL)
    sprintf("R = %.2f   MAE = %.3f", row$R[1], row$MAE[1])
  }
  add_metric <- function(plot, variable) {
    label <- metric_label(variable)
    if (is.null(label)) return(plot)
    plot + ggplot2::annotate("text", x = annotation_date, y = Inf, label = label,
      hjust = 1.1, vjust = 1.4, size = 3.3)
  }
  theme <- ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(legend.position = "bottom", legend.title = ggplot2::element_blank())

  p_sms <- ggplot2::ggplot(d, ggplot2::aes(x = date)) +
    ggplot2::geom_line(ggplot2::aes(y = SMs, color = "Simulated SMs", linetype = "Simulated SMs")) +
    ggplot2::geom_line(ggplot2::aes(y = SMs_obs, color = "Observed SMs", linetype = "Observed SMs")) +
    ggplot2::scale_color_manual(
      breaks = c("Observed SMs", "Simulated SMs"),
      values = c("Simulated SMs" = "blue", "Observed SMs" = "black")
    ) +
    ggplot2::scale_linetype_manual(
      values = c("Simulated SMs" = "dashed", "Observed SMs" = "solid"),
      guide = "none"
    ) +
    ggplot2::labs(x = NULL, y = "SMs") + theme
  p_sms <- add_metric(p_sms, "SMs")

  p_smp <- ggplot2::ggplot(d, ggplot2::aes(x = date)) +
    ggplot2::geom_line(ggplot2::aes(y = SMp, color = "Simulated SMp", linetype = "Simulated SMp"))
  if (any(is.finite(d$SMp_obs))) {
    p_smp <- p_smp + ggplot2::geom_line(
      ggplot2::aes(y = SMp_obs, color = "Observed SMp", linetype = "Observed SMp")
    )
  }
  p_smp <- p_smp +
    ggplot2::scale_color_manual(
      breaks = c("Observed SMp", "Simulated SMp"),
      values = c("Simulated SMp" = "blue", "Observed SMp" = "black")
    ) +
    ggplot2::scale_linetype_manual(
      values = c("Simulated SMp" = "dashed", "Observed SMp" = "solid"),
      guide = "none"
    ) +
    ggplot2::labs(x = NULL, y = "SMp") + theme
  p_smp <- add_metric(p_smp, "SMp")

  p_smacp <- ggplot2::ggplot(d, ggplot2::aes(x = date)) +
    ggplot2::geom_line(ggplot2::aes(y = SMacp, color = "Simulated SMacp", linetype = "Simulated SMacp"))
  if (any(is.finite(d$SMp_obs))) {
    p_smacp <- p_smacp + ggplot2::geom_line(
      ggplot2::aes(y = SMp_obs, color = "Observed SMp", linetype = "Observed SMp")
    )
  }
  p_smacp <- p_smacp +
    ggplot2::scale_color_manual(
      breaks = c("Observed SMp", "Simulated SMacp"),
      values = c("Simulated SMacp" = "darkgreen", "Observed SMp" = "black")
    ) +
    ggplot2::scale_linetype_manual(
      values = c("Simulated SMacp" = "dashed", "Observed SMp" = "solid"),
      guide = "none"
    ) +
    ggplot2::labs(x = NULL, y = "SMacp") + theme
  p_smacp <- add_metric(p_smacp, "SMacp")

  p_et <- ggplot2::ggplot(d, ggplot2::aes(x = date)) +
    ggplot2::geom_line(
      ggplot2::aes(y = ET, color = "Simulated ET"),
      linewidth = 0.5
    )
  if (any(is.finite(d$OpenET_obs))) {
    p_et <- p_et + ggplot2::geom_point(
      ggplot2::aes(y = OpenET_obs, color = "OpenET ensemble"),
      size = 0.75,
      alpha = 0.25
    )
  }
  p_et <- p_et +
    ggplot2::scale_color_manual(
      breaks = c("OpenET ensemble", "Simulated ET"),
      values = c("OpenET ensemble" = "red", "Simulated ET" = "blue"),
      guide = ggplot2::guide_legend(
        override.aes = list(
          shape = c(16, NA),
          linetype = c(0, 1),
          alpha = c(1, 1),
          linewidth = c(0, 0.7)
        )
      )
    ) +
    ggplot2::labs(x = NULL, y = "ET (mm/day)") + theme
  p_et <- add_metric(p_et, "ET")

  p_water <- ggplot2::ggplot(d, ggplot2::aes(x = date)) +
    ggplot2::geom_col(
      ggplot2::aes(y = P, fill = "Precipitation"),
      width = 5,
      alpha = 1
    ) +
    ggplot2::geom_col(
      ggplot2::aes(y = Q, fill = "Runoff"),
    width = 5,
      alpha = 0.45
    ) +
    ggplot2::scale_fill_manual(
      breaks = c("Precipitation", "Runoff"),
      values = c("Precipitation" = "black", "Runoff" = "red"),
      guide = ggplot2::guide_legend(override.aes = list(alpha = c(1, 0.45)))
    ) +
    ggplot2::labs(x = "Date", y = "P and Q (mm/day)", fill = NULL) + theme

  title <- paste0("CLIMB: ", result$metadata$station_id, " - ", result$metadata$station_name)
  plot <- patchwork::wrap_plots(p_sms, p_smp, p_smacp, p_et, p_water, ncol = 1) +
    patchwork::plot_annotation(title = title)

  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    safe_station_name <- gsub("[^A-Za-z0-9_-]+", "_", result$metadata$station_name)
    output_file <- file.path(
      output_dir,
      paste0("CLIMB_plot_", result$metadata$station_id, "_", safe_station_name, ".png")
    )
    ggplot2::ggsave(
      filename = output_file,
      plot = plot,
      width = width,
      height = height,
      dpi = dpi
    )
    message("CLIMB plot saved to: ", normalizePath(output_file, winslash = "/", mustWork = FALSE))
  }

  plot
}
