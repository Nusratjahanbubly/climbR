CLIMB_model <- function(ParIn, ini_condition, forcing, alphaVal, precomputed = NULL) {
  # Fixed CLIMB layer thicknesses (mm). Keeping these inside the model makes
  # package runs independent of variables in the user's global environment.
  zs <- 50
  zr <- 950
  zr1 <- 50
  zr2 <- 100
  zr3 <- 300
  zr4 <- 500
  # ---- PARAMETERS ----
  SMTD_ss <- ParIn[1]
  SMWT_ss <- ParIn[2]
  mr <- ParIn[3]
  SMcap_s <- ParIn[4]
  SMcap_ss <- ParIn[5]
  b_s <- ParIn[6]
  b_ss <- ParIn[7]
  kD_s <- ParIn[8]
  kD_ss <- ParIn[9]
  SMWT_s <- ParIn[10]
  SMTD_s <- ParIn[11]
  q <- ParIn[12]
  dstorm <- ParIn[13]
  
  # ---- TIMESTEPS ----
  make_storm_dt <- function(hours) {
    full_hours <- floor(hours)
    remainder <- hours - full_hours
    dt <- if (full_hours > 0) rep(1, full_hours) else numeric(0)
    if (remainder > 1e-8) dt <- c(dt, remainder)
    dt
  }
  
  make_dry_dt <- function(hours, maximum_step = 4) {
    if (!is.finite(hours) || hours <= 1e-8) return(numeric(0))
    full_steps <- floor(hours / maximum_step)
    remainder <- hours - full_steps * maximum_step
    dt <- if (full_steps > 0) rep(maximum_step, full_steps) else numeric(0)
    if (remainder > 1e-8) dt <- c(dt, remainder)
    dt
  }
  
  storm_dt <- make_storm_dt(dstorm)
  remaining_dt <- make_dry_dt(24 - dstorm, maximum_step = 4)
  dry_day_dt <- make_dry_dt(24, maximum_step = 4)
  
  # ---- FORCING ----
  if (is.null(precomputed)) {
    P <- zoo::na.approx(forcing$PCP, na.rm = FALSE)
    Tmean <- zoo::na.approx(forcing$Tmean, na.rm = FALSE)
    Rn <- zoo::na.approx(forcing$Rad, na.rm = FALSE)
    RH <- zoo::na.approx(forcing$RH, na.rm = FALSE)
    PET_precomputed <- NULL
    epsilon_precomputed <- NULL
    RH_fraction_precomputed <- NULL
  } else {
    required_precomputed <- c(
      "P", "Tmean", "Rn", "RH", "PET", "epsilon", "RH_fraction"
    )
    missing_precomputed <- setdiff(required_precomputed, names(precomputed))
    if (length(missing_precomputed)) {
      stop(
        "Missing precomputed fields: ",
        paste(missing_precomputed, collapse = ", "),
        call. = FALSE
      )
    }
    P <- precomputed$P
    Tmean <- precomputed$Tmean
    Rn <- precomputed$Rn
    RH <- precomputed$RH
    PET_precomputed <- precomputed$PET
    epsilon_precomputed <- precomputed$epsilon
    RH_fraction_precomputed <- precomputed$RH_fraction
    expected_length <- length(P)
    precomputed_lengths <- vapply(
      precomputed[required_precomputed], length, integer(1)
    )
    if (any(precomputed_lengths != expected_length)) {
      stop("Precomputed forcing fields must have identical lengths.", call. = FALSE)
    }
  }
  n <- length(P)
  
  # ---- LAYER INFORMATION ----
  layer_depth <- c(zs, zr1, zr2, zr3, zr4)
  subsurface_depth <- layer_depth[2:5]
  
  omega <- c(5, 4, 3, 2, 1)
  omega <- omega / sum(omega)
  
  Wacp_default <- layer_depth * omega
  Wacp_default <- Wacp_default / sum(Wacp_default)
  
  SMTD_layer <- c(SMTD_s, SMTD_ss, SMTD_ss, SMTD_ss, SMTD_ss)
  SMcap_layer <- c(SMcap_s, SMcap_ss, SMcap_ss, SMcap_ss, SMcap_ss)
  
  minimum_storage <- SMTD_layer * layer_depth
  maximum_storage <- SMcap_layer * layer_depth
  
  minimum_subsurface_storage <- SMWT_ss * subsurface_depth
  maximum_subsurface_storage <- SMcap_ss * subsurface_depth
  
  surface_SM_threshold_storage <- SMWT_s * zs
  surface_wetness_denominator <- max(1e-6, SMcap_s - SMWT_s)
  subsurface_wetness_denominator <- max(1e-6, SMcap_ss - SMWT_ss)
  
  kD_s_hourly_storm <- kD_s / max(dstorm, 1)
  kD_s_hourly_dry <- kD_s / 24
  kD_ss_hourly <- kD_ss / 24
  
  # ---- SEQUENTIAL SUBSURFACE ROUTING ----
  route_subsurface_step <- function(storage, dt_hr) {
    flux <- numeric(4)
    
    for (i in 1:4) {
      SM_i <- storage[i] / subsurface_depth[i]
      relative_wetness <- max(
        0,
        min(1, (SM_i - SMWT_ss) / subsurface_wetness_denominator)
      )
      
      drainage_potential <- kD_ss_hourly * dt_hr * relative_wetness^b_ss
      donor_available <- max(0, storage[i] - minimum_subsurface_storage[i])
      
      if (i < 4) {
        receiver_room <- max(
          0,
          maximum_subsurface_storage[i + 1] - storage[i + 1]
        )
        
        flux[i] <- min(drainage_potential, donor_available, receiver_room)
        storage[i] <- storage[i] - flux[i]
        storage[i + 1] <- storage[i + 1] + flux[i]
      } else {
        flux[i] <- min(drainage_potential, donor_available)
        storage[i] <- storage[i] - flux[i]
      }
    }
    
    list(storage = storage, flux = flux)
  }
  
  # ---- OUTPUT VECTORS ----
  SMacp <- SMp <- SMs <- SM2 <- SM3 <- SM4 <- SM5 <-
    CL <- CL_s <- CL_ss <- ET <- PET <- Q <- I <- P_minus_Q <-
    D2 <- D3 <- D4 <- L <-
    ET1 <- ET2 <- ET3 <- ET4 <- ET5 <-
    Wacp_1 <- Wacp_2 <- Wacp_3 <- Wacp_4 <- Wacp_5 <-
    WET_1 <- WET_2 <- WET_3 <- WET_4 <- WET_5 <-
    rep(NA_real_, n)
  
  # ---- INITIAL CONDITIONS ----
  SMs[1] <- min(SMcap_s, max(SMTD_s, ini_condition))
  SMp[1] <- SMs[1]
  SMacp[1] <- SMs[1]
  
  SM_ss_init <- (SMp[1] * (zs + zr) - SMs[1] * zs) / zr
  SM_ss_init <- min(SMcap_ss, max(SMTD_ss, SM_ss_init))
  
  SM2[1] <- SM3[1] <- SM4[1] <- SM5[1] <- SM_ss_init
  
  Wacp_1[1] <- Wacp_default[1]
  Wacp_2[1] <- Wacp_default[2]
  Wacp_3[1] <- Wacp_default[3]
  Wacp_4[1] <- Wacp_default[4]
  Wacp_5[1] <- Wacp_default[5]
  
  # ---- MAIN DAILY LOOP ----
  for (t in 2:n) {
    SM_previous <- c(SMs[t - 1], SM2[t - 1], SM3[t - 1], SM4[t - 1], SM5[t - 1])
    storage_previous <- SM_previous * layer_depth
    
    surface_storage <- storage_previous[1]
    subsurface_storage <- storage_previous[2:5]
    daily_drainage <- numeric(4)
    
    Q[t] <- 0
    I[t] <- 0
    P_minus_Q[t] <- 0
    
    rain_today <- is.finite(P[t]) && P[t] > 0
    
    # ---- HOURLY STORM ROUTING ----
    if (rain_today) {
      rain_intensity <- P[t] / dstorm
      
      for (dt_hr in storm_dt) {
        surface_storage <- surface_storage + rain_intensity * dt_hr
        SM_surface <- min(SMcap_s, surface_storage / zs)
        
        layer2_room <- max(
          0,
          maximum_subsurface_storage[1] - subsurface_storage[1]
        )
        
        relative_surface_wetness <- max(
          0,
          min(
            1,
            (SM_surface - SMWT_s) / surface_wetness_denominator
          )
        )
        
        transfer_potential <-
          kD_s_hourly_storm * dt_hr * relative_surface_wetness^b_s
        
        surface_drainable <- max(
          0,
          surface_storage - surface_SM_threshold_storage
        )
        
        transfer_k <- min(
          transfer_potential,
          surface_drainable,
          layer2_room
        )
        
        surface_storage <- surface_storage - transfer_k
        subsurface_storage[1] <- subsurface_storage[1] + transfer_k
        I[t] <- I[t] + transfer_k
        
        routing_step <- route_subsurface_step(subsurface_storage, dt_hr)
        subsurface_storage <- routing_step$storage
        daily_drainage <- daily_drainage + routing_step$flux
        
        runoff_k <- max(0, surface_storage - maximum_storage[1])
        surface_storage <- surface_storage - runoff_k
        Q[t] <- Q[t] + runoff_k
      }
      
      Q[t] <- min(P[t], max(0, Q[t]))
      P_minus_Q[t] <- P[t] - Q[t]
    }
    
    # ---- PRE-ET STORAGE ----
    storage_pre_ET <- c(surface_storage, subsurface_storage)
    SM_pre_ET <- storage_pre_ET / layer_depth
    SMss_pre_ET <- sum(storage_pre_ET[2:5]) / zr
    
    # ---- POTENTIAL ET AND LAND-ATMOSPHERE COUPLING ----
    PET[t] <- if (is.null(PET_precomputed)) {
      priestley_taylor(Rn[t], Tmean[t], alphaVal)
    } else {
      PET_precomputed[t]
    }
    if (!is.finite(PET[t]) || PET[t] < 0) PET[t] <- 0
    
    CL_s[t] <- max(
      0,
      min(
        1,
        ((SMWT_s - SMTD_s) * mr) *
          (
            1 -
              exp(
                -mr *
                  (SM_pre_ET[1] - SMTD_s) /
                  max(1e-6, SMWT_s - SMTD_s)
              )
          )
      )
    )
    
    CL_ss[t] <- max(
      0,
      min(
        1,
        ((SMWT_ss - SMTD_ss) * mr) *
          (
            1 -
              exp(
                -mr *
                  (SMss_pre_ET - SMTD_ss) /
                  max(1e-6, SMWT_ss - SMTD_ss)
              )
          )
      )
    )
    
    CL[t] <- sqrt(CL_s[t] * CL_ss[t])
    
    rh_t <- if (is.null(RH_fraction_precomputed)) {
      max(0, min(1, RH[t] / 100))
    } else {
      RH_fraction_precomputed[t]
    }
    eps_t <- if (is.null(epsilon_precomputed)) {
      sfet_epsilon(Tmean[t])
    } else {
      epsilon_precomputed[t]
    }
    if (!is.finite(eps_t)) eps_t <- 1
    
    EF_NE <- rh_t * CL[t]
    EF_E <- (rh_t * eps_t) / (rh_t * eps_t + 1)
    
    EF_t <- max(
      0,
      min(1, (1 - CL[t]) * EF_NE + CL[t] * EF_E)
    )
    
    ET_potential <- max(0, PET[t] * EF_t)
    
    # ---- ET EXTRACTION PREFERENCE ----
    A <- c(
      (SM_pre_ET[1] - SMTD_s) / max(1e-6, SMWT_s - SMTD_s),
      (SM_pre_ET[2] - SMTD_ss) / max(1e-6, SMWT_ss - SMTD_ss),
      (SM_pre_ET[3] - SMTD_ss) / max(1e-6, SMWT_ss - SMTD_ss),
      (SM_pre_ET[4] - SMTD_ss) / max(1e-6, SMWT_ss - SMTD_ss),
      (SM_pre_ET[5] - SMTD_ss) / max(1e-6, SMWT_ss - SMTD_ss)
    )
    
    A <- pmax(0, pmin(1, A))
    
    ET_preference <- omega * A^q
    ET_preference[!is.finite(ET_preference)] <- 0
    
    # ---- ITERATIVE ET EXTRACTION ----
    ET_capacity <- pmax(0, storage_pre_ET - minimum_storage)
    ET_capacity[!is.finite(ET_capacity)] <- 0
    
    ET_layer <- numeric(5)
    residual_ET <- ET_potential
    
    while (residual_ET > 1e-9) {
      remaining_capacity <- pmax(0, ET_capacity - ET_layer)
      active <- remaining_capacity > 1e-9
      
      if (!any(active)) break
      
      active_preference <- ET_preference
      active_preference[!active] <- 0
      
      if (sum(active_preference) <= 0) {
        active_preference <- omega
        active_preference[!active] <- 0
      }
      
      active_share <- active_preference / sum(active_preference)
      
      addition <- pmin(
        residual_ET * active_share,
        remaining_capacity
      )
      
      if (sum(addition) <= 1e-12) break
      
      ET_layer <- ET_layer + addition
      residual_ET <- max(0, ET_potential - sum(ET_layer))
    }
    
    ET1[t] <- ET_layer[1]
    ET2[t] <- ET_layer[2]
    ET3[t] <- ET_layer[3]
    ET4[t] <- ET_layer[4]
    ET5[t] <- ET_layer[5]
    ET[t] <- sum(ET_layer)
    
    WET <- if (ET[t] > 0) ET_layer / ET[t] else rep(NA_real_, 5)
    
    WET_1[t] <- WET[1]
    WET_2[t] <- WET[2]
    WET_3[t] <- WET[3]
    WET_4[t] <- WET[4]
    WET_5[t] <- WET[5]
    
    # ---- SMacp WEIGHTS ----
    raw_Wacp <- layer_depth * omega * A
    raw_Wacp[!is.finite(raw_Wacp)] <- 0
    
    Wacp <- if (sum(raw_Wacp) > 0) {
      raw_Wacp / sum(raw_Wacp)
    } else {
      Wacp_default
    }
    
    Wacp_1[t] <- Wacp[1]
    Wacp_2[t] <- Wacp[2]
    Wacp_3[t] <- Wacp[3]
    Wacp_4[t] <- Wacp[4]
    Wacp_5[t] <- Wacp[5]
    
    storage_after_ET <- storage_pre_ET - ET_layer
    
    # ---- FOUR-HOUR RAIN-FREE REDISTRIBUTION ----
    post_ET_dt <- if (rain_today) remaining_dt else dry_day_dt
    
    surface_storage <- storage_after_ET[1]
    subsurface_storage <- storage_after_ET[2:5]
    
    for (dt_hr in post_ET_dt) {
      SM_surface <- surface_storage / zs
      
      layer2_room <- max(
        0,
        maximum_subsurface_storage[1] - subsurface_storage[1]
      )
      
      relative_surface_wetness <- max(
        0,
        min(
          1,
          (SM_surface - SMWT_s) / surface_wetness_denominator
        )
      )
      
      transfer_potential <-
        kD_s_hourly_dry * dt_hr * relative_surface_wetness^b_s
      
      surface_drainable <- max(
        0,
        surface_storage - surface_SM_threshold_storage
      )
      
      transfer_k <- min(
        transfer_potential,
        surface_drainable,
        layer2_room
      )
      
      surface_storage <- surface_storage - transfer_k
      subsurface_storage[1] <- subsurface_storage[1] + transfer_k
      I[t] <- I[t] + transfer_k
      
      routing_step <- route_subsurface_step(subsurface_storage, dt_hr)
      subsurface_storage <- routing_step$storage
      daily_drainage <- daily_drainage + routing_step$flux
    }
    
    D2[t] <- daily_drainage[1]
    D3[t] <- daily_drainage[2]
    D4[t] <- daily_drainage[3]
    L[t] <- daily_drainage[4]
    
    # ---- FINAL STORAGE ----
    final_storage <- c(surface_storage, subsurface_storage)
    SM_final <- final_storage / layer_depth
    SM_final <- pmax(SMTD_layer, pmin(SMcap_layer, SM_final))
    
    SMs[t] <- SM_final[1]
    SM2[t] <- SM_final[2]
    SM3[t] <- SM_final[3]
    SM4[t] <- SM_final[4]
    SM5[t] <- SM_final[5]
    
    SMp[t] <- sum(SM_final * layer_depth) / sum(layer_depth)
    SMacp[t] <- sum(Wacp * SM_final)
  }
  
  data.frame(
    SMacp, SMp, SMs, SM2, SM3, SM4, SM5,
    CL, CL_s, CL_ss, ET, PET, P, Q, I, P_minus_Q,
    D2, D3, D4, L,
    ET1, ET2, ET3, ET4, ET5,
    Wacp_1, Wacp_2, Wacp_3, Wacp_4, Wacp_5,
    WET_1, WET_2, WET_3, WET_4, WET_5,
    q = rep(q, n)
  )
}
