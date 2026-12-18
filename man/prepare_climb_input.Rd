\name{prepare_climb_input}
\alias{prepare_climb_input}
\title{Prepare User Data for CLIMB}
\usage{
prepare_climb_input(
  data,
  date = "date",
  precipitation = "precipitation",
  net_radiation = "net_radiation",
  air_temperature = "air_temperature",
  relative_humidity = "relative_humidity",
  SSM = "SMs_obs",
  ET = "ET_obs",
  RZSM = "SMp_obs",
  OpenET = "OpenET_obs",
  longitude,
  latitude,
  aridity_index = NA_real_,
  surface_texture = "Unknown",
  subsurface_texture = "Unknown",
  site_id = "user_site",
  site_name = site_id
)
}
\arguments{
\item{data}{A data frame containing a continuous daily record.}
\item{date, precipitation, net_radiation, air_temperature, relative_humidity}{Column names for date, precipitation (mm day\eqn{^{-1}}), net radiation (MJ m\eqn{^{-2}} day\eqn{^{-1}}), air temperature (degrees C), and relative humidity (percent).}
\item{SSM}{Column name for surface soil moisture (mm\eqn{^3} mm\eqn{^{-3}}).}
\item{ET, RZSM, OpenET}{Optional column names for ET (mm day\eqn{^{-1}}), root-zone soil moisture (mm\eqn{^3} mm\eqn{^{-3}}), and independent OpenET observations. Use \code{NULL} when unavailable.}
\item{longitude, latitude}{Site coordinates in decimal degrees (WGS84).}
\item{aridity_index}{Optional UNEP aridity index. Missing values use broad unknown-climate rainfall-duration bounds.}
\item{surface_texture, subsurface_texture}{One of \code{"Fine"}, \code{"Medium"}, \code{"Coarse"}, or \code{"Unknown"}.}
\item{site_id, site_name}{User-defined site identifier and descriptive name.}
}
\value{A \code{climb_input} data frame with standardized CLIMB columns and site metadata.}
\description{Validates and standardizes user field-scale data independently of the packaged USCRN station catalog.}
