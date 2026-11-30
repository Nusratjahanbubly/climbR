\name{plot_climb}
\alias{plot_climb}
\alias{plot.climb_result}
\title{Plot a CLIMB Simulation}
\usage{
plot_climb(
  result,
  base_size = 10,
  output_dir = NULL,
  width = 16,
  height = 9,
  dpi = 300
)

\method{plot}{climb_result}(x, ...)
}
\arguments{
\item{result, x}{A \code{climb_result} returned by \code{run_climb()}.}
\item{base_size}{Base font size for all panels.}
\item{output_dir}{Directory where the PNG file is saved. Use \code{NULL} to skip saving.}
\item{width, height}{Output image dimensions in inches.}
\item{dpi}{Output image resolution in dots per inch.}
\item{...}{Additional arguments passed to \code{plot_climb()}.}
}
\value{A patchwork object with five vertically aligned panels.}
\description{Plots SMs, SMp, SMacp, independent OpenET validation, and
precipitation/runoff. Comparison panels show validation-period R and MAE only.}
