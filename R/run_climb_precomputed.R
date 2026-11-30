.precompute_climb_forcing <- function(model_forcing, alphaVal) {
  P <- zoo::na.approx(model_forcing$PCP, na.rm = FALSE)
  Tmean <- zoo::na.approx(model_forcing$Tmean, na.rm = FALSE)
  Rn <- zoo::na.approx(model_forcing$Rad, na.rm = FALSE)
  RH <- zoo::na.approx(model_forcing$RH, na.rm = FALSE)
  list(
    P = P, Tmean = Tmean, Rn = Rn, RH = RH,
    PET = priestley_taylor(Rn, Tmean, alphaVal),
    epsilon = sfet_epsilon(Tmean),
    RH_fraction = pmax(0, pmin(1, RH / 100))
  )
}

# Kept for backward-compatible internal benchmarks. run_climb() now uses the
# same precomputed C++ path directly.
.run_climb_precomputed <- function(forcing, parameters) {
  result <- run_climb(forcing, parameters)
  result$metadata$precomputed <- TRUE
  result
}
