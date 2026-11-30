\name{get_climb_forcing}
\alias{get_climb_forcing}
\title{Retrieve Packaged CLIMB Forcing and Observations}
\usage{
get_climb_forcing(station_id)
}
\arguments{
\item{station_id}{A calibrated station identifier.}
}
\value{A daily data frame ready for \code{run_climb()}, including meteorological forcing, soil-moisture observations, MIRA evapotranspiration estimates, and OpenET observations when available.}
\description{Loads the self-contained forcing and validation data packaged for a calibrated CLIMB station. MIRA evapotranspiration is used by the surface-flux calibration workflow; OpenET is retained as an independent validation product.}
\examples{
forcing <- get_climb_forcing(23)
head(forcing)
}
