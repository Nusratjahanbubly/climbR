# climbR

`climbR` is the open-source R implementation of the Conductance-Limited
Moisture Balance (CLIMB) process-based soil-water model. It provides prepared
field-station data, ready-to-run simulations, parameter calibration, validation
statistics, and standard diagnostic figures.

## Installation

Install the package directly from GitHub:

```r
install.packages("remotes")
remotes::install_github("Nusratjahanbubly/climbR")
```

Then load it:

```r
library(climbR)
```

## Ready-to-run station

This is the recommended starting point. It uses the packaged forcing and
previously optimized station parameters; no calibration is performed.

```r
stations <- list_climb_stations()
head(stations)

result <- run_climb_station(75, make_plot = TRUE)
result$metrics
```

The standard five-panel figure shows surface, profile, and atmosphere-coupled
profile soil moisture; evapotranspiration; and precipitation/runoff. Figure
annotations are limited to correlation (`R`) and mean absolute error (`MAE`).
OpenET is used only for independent ET validation.

## Surface-flux calibration

This workflow estimates the differentiated 13-parameter model using surface
soil moisture, MIRA evapotranspiration, and water balance. Use `cores = 1` for a
single station to preserve the established serial optimizer behavior.

```r
fit_surface <- calibrate_climb(
  station_id = 75,
  calibration = "surface_flux",
  parameterization = "surface_subsurface",
  cores = 1,
  seed = 100
)

surface_result <- run_climb(
  get_climb_forcing(75),
  fit_surface[1, ]
)
plot_climb(surface_result)
```

## Profile-informed calibration

When deeper soil-moisture observations are available, profile-informed
calibration uses surface soil moisture, thickness-weighted 0--1,000 mm profile
soil moisture, and water balance.

```r
fit_profile <- calibrate_climb(
  station_id = 75,
  calibration = "profile",
  parameterization = "surface_subsurface",
  cores = 1,
  seed = 100
)
```

## Homogeneous-parameter exploration

The homogeneous formulation shares hydraulic parameters between surface and
subsurface domains. It preserves the supplied homogeneous bounds and the
climate-dependent storm-duration treatment without imposing the differentiated
model's arid subsurface rule.

```r
fit_homogeneous <- calibrate_climb(
  station_id = 75,
  calibration = "surface_flux",
  parameterization = "homogeneous",
  cores = 1,
  seed = 100
)
```

Independent stations can be calibrated concurrently by requesting multiple
station IDs and assigning workers across stations.

## Documentation and data provenance

- [Field-scale guide](https://nusratjahanbubly.github.io/climbR/CLIMB_R_package_field_scale_guide.html)
- The package vignette documents data sources, preprocessing, redistribution,
  and the distinction between MIRA calibration and OpenET validation.

Prepared derivatives are distributed with author permission. This permission
does not replace the licenses, citation requirements, or terms of the original
data providers.

## License

`climbR` is released under the MIT License.
