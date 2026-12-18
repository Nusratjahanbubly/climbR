# climbR: Conductance-Limited Moisture Balance Model

`climbR` is the open-source R implementation of the **Conductance-Limited
Moisture Balance (CLIMB)** model. CLIMB is a vertically discretized,
mass-conservative soil-water balance model designed for field-scale simulation
of soil moisture, evapotranspiration (ET), runoff, drainage, and changing
land-atmosphere coupling.

The package is designed to make CLIMB approachable without hiding its physical
structure. It provides prepared public data for 90 U.S. Climate Reference
Network stations, optimized station parameters, calibration workflows,
independent validation, and standardized figures.

> **Complete tutorial:** [A Field-Scale Guide to the CLIMB R
> Package](https://nusratjahanbubly.github.io/climbR/CLIMB_R_package_field_scale_guide.html)

## Model concept

CLIMB represents the 0-1,000 mm soil profile using five layers:

- 0-50 mm surface layer;
- 50-100 mm;
- 100-200 mm;
- 200-500 mm; and
- 500-1,000 mm.

The model distinguishes bulk profile water storage from the portion of the
profile that is effectively coupled to contemporary atmospheric demand. At each
daily time step, total profile storage follows

```text
change in storage = precipitation - runoff - evapotranspiration - leakage
```

The standard formulation uses differentiated surface and subsurface hydraulic
parameters. A single-domain, vertically homogeneous formulation is also
available to test whether one shared parameter set is sufficient.

## Installation

Install `climbR` directly from GitHub:

```r
install.packages("remotes")
remotes::install_github("Nusratjahanbubly/climbR")

library(climbR)
```

## Calibrating user data

Calibration is not limited to USCRN stations. Prepare and validate an ordinary
daily data frame first, then pass the resulting `climb_input` directly to
`calibrate_climb()`:

Download the [CLIMB input template](https://raw.githubusercontent.com/Nusratjahanbubly/climbR/main/inst/extdata/climb_input_template.csv).
The example rows illustrate the required units and layout; replace them with a
continuous daily record for the field site.

```r
climb_data <- prepare_climb_input(
  data = my_data,
  date = "Date",
  precipitation = "P",
  net_radiation = "Rn",
  air_temperature = "Ta",
  relative_humidity = "RH",
  SSM = "surface_soil_moisture",
  ET = "ET",
  RZSM = "rootzone_soil_moisture",
  longitude = -91.1,
  latitude = 30.2,
  aridity_index = 0.80,
  surface_texture = "Fine",
  subsurface_texture = "Fine",
  site_id = "field_1"
)
```

`ndomain` specifies the number of **parameter domains**, not the number of
computational soil layers:

| `ndomain` | Parameter structure | Meaning |
|---:|---|---|
| `1` | Single-domain, vertically homogeneous | One shared parameter set represents both the surface and subsurface domains |
| `2` | Two-domain, vertically differentiated | Separate parameter sets represent the surface and subsurface domains |

Both configurations retain CLIMB's five computational soil layers. The default
and primary CLIMB formulation is `ndomain = 2`.

Calibration targets may be supplied by number or by name:

| Value | Calibration observations |
|---:|---|
| `1` | SSM |
| `2` | SSM + ET |
| `3` | SSM + ET + RZSM |

```r
bounds <- climb_parameter_bounds(climb_data, ndomain = 2)

# Optional: inspect or edit bounds before calibration.
# bounds$lower[bounds$param == "kD_s"] <- 0.5

fit <- calibrate_climb(
  data = climb_data,
  ndomain = 2,
  calibration_targets = 2,
  parameter_bounds = bounds,
  pso_control = list(s = 50, maxit = 150),
  cores = 1,
  seed = 100
)

result <- run_climb(climb_data, fit[1, ])
plot_climb(result)
```

Leaving `parameter_bounds = NULL` or `pso_control = list()` uses the
manuscript-based parameter ranges and PSO settings.

### Backward compatibility

Existing station-based scripts continue to run. The older argument names are
mapped internally to the new interface and issue guidance messages:

| Earlier argument | Preferred argument |
|---|---|
| `parameterization = "homogeneous"` | `ndomain = 1` |
| `parameterization = "surface_subsurface"` | `ndomain = 2` |
| `calibration = "surface_flux"` | `calibration_targets = 2` |
| `control = list(...)` | `pso_control = list(...)` |

The legacy `calibration = "profile"` workflow is retained for exact
reproducibility of SSM + RZSM calibration. The new target configuration
`calibration_targets = 3` uses SSM + ET + RZSM, as indicated by its name.

## Prepared station data

```r
stations <- list_climb_stations()
head(stations)

forcing <- get_climb_forcing(75)
parameters <- get_climb_parameters(75)
```

The prepared daily records contain meteorological forcing and, when available:

| Variable | Role in `climbR` |
|---|---|
| Surface soil moisture (`SMs_obs`) | Initialization, calibration, and validation |
| Profile soil moisture (`SMp_obs`) | Profile-informed calibration and validation |
| MIRA ET (`ET_obs`) | Surface-flux calibration target |
| OpenET (`OpenET_obs`) | Independent ET validation only |

## Four field-scale approaches

### 1. Ready-to-run simulation

This is the recommended starting point. It uses the packaged forcing and
previously optimized station parameters, so no calibration is required.

```r
result_ready <- run_climb_station(
  station_id = 75,
  make_plot = TRUE
)

result_ready$metrics
```

### 2. Surface-flux calibration

This approach estimates the differentiated 13-parameter model using surface
soil moisture, MIRA ET, and water balance.

```r
fit_surface <- calibrate_climb(
  station_id = 75,
  ndomain = 2,
  calibration_targets = 2,
  cores = 1,
  seed = 100
)

result_surface <- run_climb(
  forcing = get_climb_forcing(75),
  parameters = fit_surface[1, ]
)

plot_climb(result_surface)
```

For a single station, use `cores = 1` to preserve the established serial PSO
behavior. Independent stations may be calibrated concurrently by supplying
multiple station IDs.

### 3. Profile-informed calibration

When deeper observations are available, this approach combines surface soil
moisture, ET, thickness-weighted 0--1,000 mm profile soil moisture, and water
balance. It supports evaluation of whether deeper information improves profile
simulation and helps constrain equifinality.

```r
fit_profile <- calibrate_climb(
  station_id = 75,
  ndomain = 2,
  calibration_targets = 3,
  cores = 1,
  seed = 100
)

result_profile <- run_climb(
  forcing = get_climb_forcing(75),
  parameters = fit_profile[1, ]
)

plot_climb(result_profile)
```

### 4. Single-domain parameterization

This approach asks whether the surface and subsurface domains can be represented
by one vertically homogeneous parameter set. Its eight shared parameters use
the manuscript terminology: `SMTD`, `SMWT`, `mr`, `SMcap`, `b`, `kD`, `q`, and
`dstorm`.

- `SMTD`: effective dry threshold--the boundary between dry and transitional
  regimes and the dry limit of landscape heat conductance and ET extraction;
- `SMWT`: effective critical point--the boundary between moisture- and
  energy-limited regimes and the onset of gravity drainage; and
- `SMcap`: effective wet-storage limit--the upper effective moisture limit of
  the storage domain.

Volumetric soil moisture is reported in mm³ mm⁻³. The package accepts the
legacy names `wp`, `cp`, `por`, and `Ks` for backward compatibility, but all new
calibration results and documentation use `SMTD`, `SMWT`, `SMcap`, and `kD`.

```r
fit_homogeneous <- calibrate_climb(
  station_id = 75,
  ndomain = 1,
  calibration_targets = 2,
  cores = 1,
  seed = 100
)

result_homogeneous <- run_climb(
  forcing = get_climb_forcing(75),
  parameters = fit_homogeneous[1, ]
)

plot_climb(result_homogeneous)
```

The supplied single-domain bounds and climate-dependent `dstorm` treatment are
preserved. The differentiated model's arid subsurface rule is not imposed on
the shared parameters.

## Standard model output

The standard figure contains five panels:

1. observed and simulated surface soil moisture;
2. observed and simulated profile soil moisture;
3. observed profile moisture and atmosphere-coupled profile moisture;
4. simulated ET and independent OpenET observations; and
5. precipitation and simulated runoff.

Validation annotations intentionally report only correlation (`R`) and mean
absolute error (`MAE`). OpenET remains independent of calibration in all four
approaches.

## Data availability and provenance

The analysis-ready station files are prepared from public data sources,
including USCRN meteorological and soil-moisture observations, MIRA ET,
CLARA-A3 surface albedo, SoilGrids soil texture, the global aridity index, and
OpenET.

Preparation included date and unit harmonization, observation screening,
thickness-weighted profile construction, forcing alignment, and station-date
matching of OpenET. The [complete field-scale
guide](https://nusratjahanbubly.github.io/climbR/CLIMB_R_package_field_scale_guide.html)
and package vignette document the workflows and provenance in detail.

Prepared derivatives are distributed with author permission. This permission
does not replace the licenses, citation requirements, or terms of the original
data providers.

## Citation and license

Citation metadata are provided in [`CITATION.cff`](CITATION.cff). The software
is released under the [MIT License](LICENSE.md).
