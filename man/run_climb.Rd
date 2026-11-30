\name{run_climb}
\alias{run_climb}
\alias{print.climb_result}
\title{Run the CLIMB Soil Water Model}
\usage{
run_climb(forcing, parameters)
}
\arguments{
\item{forcing}{A data frame containing \code{date}, \code{precipitation},
\code{net_radiation}, \code{air_temperature}, \code{relative_humidity}, and
\code{SMs_obs}. Optional columns are \code{SMp_obs}, \code{ET_obs} (the MIRA
calibration target), and \code{OpenET_obs} (independent ET validation).}
\item{parameters}{One calibrated parameter record.}
}
\value{A \code{climb_result} containing daily output, validation-period R and
MAE, parameters, and station metadata.}
\description{Validates prepared forcing, initializes CLIMB from the first finite
surface-soil-moisture observation, extracts Priestley-Taylor alpha, and runs the
validated C++ model engine.}
\examples{
\dontrun{
parameters <- get_climb_parameters(station_id = 23)
result <- run_climb(forcing_data, parameters)
}
}
