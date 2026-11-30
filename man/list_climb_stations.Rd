\name{list_climb_stations}
\alias{list_climb_stations}
\title{List stations available in climbR}
\usage{
list_climb_stations()
}
\value{
A data frame with station identifiers, names, coordinates, climate
conditions, and broad surface and profile soil-texture groups.
}
\description{
Returns the authoritative catalog of stations for which calibrated parameters
and packaged forcing data are available. Use a value from the
\code{station_id} column with \code{get_climb_forcing()} and
\code{get_climb_parameters()}.
}
\examples{
stations <- list_climb_stations()
head(stations)

lafayette <- subset(stations, grepl("Lafayette", station_name))
get_climb_parameters(lafayette$station_id[1])
}
