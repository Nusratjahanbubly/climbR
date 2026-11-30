\name{run_climb_station}
\alias{run_climb_station}
\title{Run a Ready-to-Use Packaged CLIMB Station}
\usage{
run_climb_station(
  station_id,
  output_dir = NULL,
  make_plot = TRUE,
  plot_args = list()
)
}
\arguments{
\item{station_id}{One station ID from \code{list_climb_stations()}.}
\item{output_dir}{Optional directory for simulation, metrics, and plot files.}
\item{make_plot}{Logical; construct the standard five-panel plot.}
\item{plot_args}{Optional named arguments passed to \code{plot_climb()}.}
}
\value{A \code{climb_result}.}
\description{Loads prepared forcing and previously optimized parameters and
runs CLIMB immediately. This function does not recalibrate the station and does
not write files unless \code{output_dir} is supplied.}
\examples{
\dontrun{
result <- run_climb_station(75)
plot(result)
}
}
