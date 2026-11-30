\name{get_climb_parameters}
\alias{get_climb_parameters}
\alias{print.climb_parameters}
\title{Retrieve Calibrated CLIMB Parameters}
\usage{
get_climb_parameters(station_id = NULL, station_name = NULL)
}
\arguments{
\item{station_id}{A station identifier, such as \code{23}.}
\item{station_name}{A calibrated station name, such as \code{"AL_Fairhope_3_NE"}.}
}
\value{A one-row data frame with class \code{climb_parameters}.}
\description{Retrieves one station-specific calibrated parameter set packaged with climbR. Supply exactly one selector.}
\examples{
get_climb_parameters(station_id = 23)
}
