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
  parameterization = c("surface_subsurface", "homogeneous"),
  data = NULL,
  ndomain = NULL,
  calibration_targets = NULL,
  parameter_bounds = NULL,
  pso_control = list()
)
}
\arguments{
\item{station_id}{One or more station IDs from \code{list_climb_stations()}.
If \code{NULL}, every packaged station is calibrated.}
\item{cores}{Number of parallel PSOCK worker processes. For one station,
workers evaluate independent PSO particles concurrently. For multiple
stations, workers are assigned across stations.}
\item{control}{Legacy named list overriding the original PSO controls.
New code should use \code{pso_control}.}
\item{seed}{Integer random seed applied independently to each station.}
\item{output_file}{Optional CSV filename for the calibrated parameters.}
\item{calibration}{Calibration constraint. \code{"surface_flux"} uses surface
soil moisture and MIRA ET; \code{"profile"} uses surface and prepared
0--100 cm profile soil moisture. Retained for backward compatibility; new code
should use \code{calibration_targets}.}
\item{parameterization}{\code{"surface_subsurface"} estimates the differentiated
13-parameter structure. \code{"homogeneous"} estimates the eight shared,
vertically homogeneous parameters \code{SMTD}, \code{SMWT}, \code{mr},
\code{SMcap}, \code{b}, \code{kD}, \code{q}, and \code{dstorm}. Retained for
backward compatibility; new code should use \code{ndomain}.}
\item{data}{Optional user dataset returned by \code{prepare_climb_input()}.
When supplied, \code{station_id} must be \code{NULL}.}
\item{ndomain}{Number of parameter domains. \code{1} uses one shared,
vertically homogeneous parameter set. \code{2} uses distinct surface and
subsurface parameter sets. This does not change the five computational soil
layers.}
\item{calibration_targets}{Calibration observations supplied as \code{1}
(SSM), \code{2} (SSM + ET), \code{3} (SSM + ET + RZSM), or the corresponding
character vector.}
\item{parameter_bounds}{An optional edited table returned by
\code{climb_parameter_bounds()}. \code{NULL} uses manuscript-based defaults.}
\item{pso_control}{Optional named PSO overrides. Manuscript defaults are
\code{s = 50}, \code{maxit = 150}, \code{abstol = 1e-5},
\code{reltol = 1e-7}, \code{trace = 10}, \code{REPORT = 10}, and
\code{vectorize = FALSE}. Do not supply both \code{pso_control} and
\code{control}.}
}
\value{
A \code{climb_calibration} data frame with one row per requested station.
}
\description{
Calibrates CLIMB using prepared user data or packaged station data, selectable
SSM, ET, and RZSM targets, and either differentiated surface--subsurface or
single-domain, vertically homogeneous parameterization.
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
