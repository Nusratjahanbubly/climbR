.climb_particle_values <- function(position, objective, cluster = NULL) {
  particles <- lapply(seq_len(ncol(position)), function(i) position[, i])
  if (is.null(cluster)) {
    return(vapply(particles, objective, numeric(1)))
  }
  unlist(parallel::parLapply(cluster, particles, objective), use.names = FALSE)
}

# Generation-synchronous SPSO-2007. This follows pso::psoptim's vectorized
# update equations; only the independent objective evaluations are dispatched
# to workers. CLIMB equations and calibration objective are not changed.
.climb_psoptim_parallel <- function(par, fn, lower, upper, control, cluster) {
  npar <- length(par)
  swarm_size <- as.integer(control$s)
  max_iterations <- as.integer(control$maxit)
  abstol <- control$abstol
  reltol <- control$reltol
  trace <- as.integer(control$trace)
  report <- as.integer(control$REPORT)
  inertia <- 1 / (2 * log(2))
  cognitive <- 0.5 + log(2)
  neighbourhood_probability <- 1 - (1 - 1 / swarm_size)^3
  diameter <- sqrt(sum((upper - lower)^2))
  restart_tolerance <- reltol * diameter

  random_matrix <- function(n, m, low, high) {
    matrix(stats::runif(n * m), nrow = n, ncol = m) * (high - low) + low
  }

  position <- random_matrix(npar, swarm_size, lower, upper)
  if (all(is.finite(par)) && all(par >= lower) && all(par <= upper)) {
    position[, 1L] <- par
  }
  velocity <- (random_matrix(npar, swarm_size, lower, upper) - position) / 2
  fitness <- .climb_particle_values(position, fn, cluster)
  evaluations <- swarm_size
  personal_position <- position
  personal_fitness <- fitness
  best_index <- which.min(personal_fitness)
  error <- personal_fitness[best_index]
  initialize_links <- TRUE
  iteration <- 1L
  restarts <- 0L
  stagnation <- 0L

  if (trace > 0L && report == 1L) {
    message("It 1: fitness=", signif(error, 4))
  }

  lower_matrix <- matrix(lower, nrow = npar, ncol = swarm_size)
  upper_matrix <- matrix(upper, nrow = npar, ncol = swarm_size)

  while (iteration < max_iterations && error > abstol) {
    iteration <- iteration + 1L
    if (initialize_links) {
      links <- matrix(
        stats::runif(swarm_size * swarm_size) <= neighbourhood_probability,
        swarm_size, swarm_size
      )
      diag(links) <- TRUE
    }
    neighbour <- vapply(seq_len(swarm_size), function(i) {
      linked <- which(links[, i])
      linked[which.min(personal_fitness[linked])]
    }, integer(1))

    velocity <- inertia * velocity
    velocity <- velocity +
      random_matrix(npar, swarm_size, 0, cognitive) *
      (personal_position - position)
    has_social <- neighbour != seq_len(swarm_size)
    if (any(has_social)) {
      velocity[, has_social] <- velocity[, has_social, drop = FALSE] +
        random_matrix(npar, sum(has_social), 0, cognitive) *
        (personal_position[, neighbour[has_social], drop = FALSE] -
           position[, has_social, drop = FALSE])
    }

    position <- position + velocity
    below <- position < lower_matrix
    if (any(below)) {
      position[below] <- lower_matrix[below]
      velocity[below] <- 0
    }
    above <- position > upper_matrix
    if (any(above)) {
      position[above] <- upper_matrix[above]
      velocity[above] <- 0
    }

    fitness <- .climb_particle_values(position, fn, cluster)
    evaluations <- evaluations + swarm_size
    improved <- fitness < personal_fitness
    if (any(improved)) {
      personal_position[, improved] <- position[, improved, drop = FALSE]
      personal_fitness[improved] <- fitness[improved]
      best_index <- which.min(personal_fitness)
    }

    if (restart_tolerance != 0) {
      displacement <- position - personal_position[, best_index]
      swarm_diameter <- sqrt(max(colSums(displacement * displacement)))
      if (swarm_diameter < restart_tolerance) {
        position <- random_matrix(npar, swarm_size, lower, upper)
        velocity <- (random_matrix(npar, swarm_size, lower, upper) - position) / 2
        restarts <- restarts + 1L
      }
    } else {
      swarm_diameter <- NA_real_
    }

    initialize_links <- personal_fitness[best_index] == error
    stagnation <- if (initialize_links) stagnation + 1L else 0L
    error <- personal_fitness[best_index]
    if (trace > 0L && iteration %% report == 0L) {
      if (reltol != 0) {
        message(
          "It ", iteration, ": fitness=", signif(error, 4),
          ", swarm diam.=", signif(swarm_diameter, 4)
        )
      } else {
        message("It ", iteration, ": fitness=", signif(error, 4))
      }
    }
  }

  convergence <- if (error <= abstol) 0L else 2L
  message_text <- if (convergence == 0L) {
    "Converged"
  } else {
    "Maximal number of iterations reached"
  }
  if (trace > 0L) message(message_text)
  list(
    par = personal_position[, best_index],
    value = personal_fitness[best_index],
    counts = c(`function` = evaluations, iteration = iteration, restarts = restarts),
    convergence = convergence,
    message = message_text
  )
}
