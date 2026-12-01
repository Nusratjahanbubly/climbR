\name{calibrate_climb}
\alias{calibrate_climb}
\title{Calibrate CLIMB Parameters}
\usage{
calibrate_climb(
  station_id = NULL,
  cores = 1L,
  control = list(),
  seed = 100L,
  output_file = NULL,
  calibration = c("surface_flux", "profile"),
  parameterization = c("surface_subsurface", "homogeneous")
)
}
\arguments{
\item{station_id}{One or more station IDs from \code{list_climb_stations()}.
If \code{NULL}, every packaged station is calibrated.}
\item{cores}{Number of parallel PSOCK worker processes. For one station,
workers evaluate independent PSO particles concurrently. For multiple
stations, workers are assigned across stations.}
\item{control}{Optional named list overriding the original PSO controls.}
\item{seed}{Integer random seed applied independently to each station.}
\item{output_file}{Optional CSV filename for the calibrated parameters.}
\item{calibration}{Calibration constraint. \code{"surface_flux"} uses surface
soil moisture and MIRA ET; \code{"profile"} uses surface and prepared
0--100 cm profile soil moisture.}
\item{parameterization}{\code{"surface_subsurface"} estimates the differentiated
13-parameter structure. \code{"homogeneous"} estimates the eight shared,
vertically homogeneous parameters \code{SMTD}, \code{SMWT}, \code{mr},
\code{SMcap}, \code{b}, \code{kD}, \code{q}, and \code{dstorm}.}
}
\value{
A \code{climb_calibration} data frame with one row per requested station.
}
\description{
Calibrates CLIMB using either surface-flux or profile observational constraints
and either differentiated surface--subsurface or single-domain, vertically
homogeneous parameterization.
OpenET is not used during calibration.
}
\examples{
\dontrun{
library(climbR)
fit <- calibrate_climb(75)
workers <- max(1L, parallel::detectCores(logical = FALSE) - 1L)
fit_parallel <- calibrate_climb(75, cores = workers)
fit_all <- calibrate_climb(cores = 4)
}
}
