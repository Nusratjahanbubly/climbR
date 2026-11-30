# Internal compiled CLIMB engine. The original CLIMB_model() remains the
# scientific reference implementation and is intentionally unchanged.
.CLIMB_model_cpp <- function(ParIn, ini_condition, precomputed) {
  required <- c("P", "PET", "epsilon", "RH_fraction")
  missing <- setdiff(required, names(precomputed))
  if (length(missing)) {
    stop(
      "Missing precomputed fields: ", paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  lengths <- vapply(precomputed[required], length, integer(1))
  if (length(unique(lengths)) != 1L) {
    stop("Precomputed forcing fields must have identical lengths.", call. = FALSE)
  }
  as.data.frame(climb_model_cpp_engine(
    as.numeric(ParIn),
    as.numeric(ini_condition),
    as.numeric(precomputed$P),
    as.numeric(precomputed$PET),
    as.numeric(precomputed$epsilon),
    as.numeric(precomputed$RH_fraction)
  ))
}
