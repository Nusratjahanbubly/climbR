\name{climb_parameter_bounds}
\alias{climb_parameter_bounds}
\title{Inspect Default CLIMB Parameter Bounds}
\usage{
climb_parameter_bounds(data, ndomain = 2L)
}
\arguments{
\item{data}{A \code{climb_input} returned by \code{prepare_climb_input()}.}
\item{ndomain}{Number of parameter domains. \code{1} uses one shared, vertically homogeneous parameter set; \code{2} uses separate surface and subsurface parameter sets. This does not change the five computational soil layers.}
}
\value{A data frame with \code{param}, \code{lower}, \code{upper}, and \code{start} columns.}
\description{Returns manuscript-based calibration bounds that users may inspect, edit, and pass to \code{calibrate_climb(parameter_bounds = ...)}.}
