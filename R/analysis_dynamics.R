generate_initial_state_library <- function(n) {
  basis_states <- lapply(seq_len(n), function(i) {
    vec <- rep(0, n)
    vec[i] <- 1
    list(id = sprintf("basis_%d", i), vector = vec)
  })

  ones <- rep(1 / sqrt(n), n)
  alternating <- rep(c(1, -1), length.out = n)
  alternating <- alternating / sqrt(sum(alternating ^ 2))

  c(
    basis_states,
    list(
      list(id = "uniform", vector = ones),
      list(id = "alternating", vector = alternating)
    )
  )
}

simulate_discrete_trajectory <- function(mat, x0, steps = 12L) {
  states <- matrix(0, nrow = length(x0), ncol = steps + 1L)
  states[, 1] <- x0

  if (steps >= 1L) {
    for (t in seq_len(steps)) {
      states[, t + 1L] <- mat %*% states[, t]
    }
  }

  states
}

simulate_continuous_euler <- function(mat, x0, steps = 40L, dt = 0.1) {
  states <- matrix(0, nrow = length(x0), ncol = steps + 1L)
  states[, 1] <- x0

  if (steps >= 1L) {
    for (t in seq_len(steps)) {
      states[, t + 1L] <- states[, t] + dt * (mat %*% states[, t])
    }
  }

  states
}

trajectory_norms <- function(states) {
  apply(states, 2, function(col) sqrt(sum(col ^ 2)))
}

trajectory_summary_row <- function(system_type, init_id, states) {
  norms <- trajectory_norms(states)
  final_state <- states[, ncol(states)]
  dominant_index <- which.max(abs(final_state))

  data.frame(
    system = system_type,
    initial_state = init_id,
    steps = ncol(states) - 1L,
    initial_norm = norms[1],
    final_norm = norms[length(norms)],
    max_norm = max(norms),
    growth_ratio = if (norms[1] > 0) norms[length(norms)] / norms[1] else NA_real_,
    peak_ratio = if (norms[1] > 0) max(norms) / norms[1] else NA_real_,
    dominant_final_index = dominant_index,
    dominant_final_value = final_state[dominant_index],
    stringsAsFactors = FALSE
  )
}

trajectory_series_frame <- function(system_type, init_id, states, row_labels) {
  times <- seq_len(ncol(states)) - 1L
  data.frame(
    system = system_type,
    initial_state = init_id,
    step = rep(times, each = nrow(states)),
    coordinate = rep(row_labels, times = ncol(states)),
    value = as.vector(states),
    stringsAsFactors = FALSE
  )
}

mode_projection_frame <- function(states, init_id, eig_vectors, row_labels) {
  if (is.null(eig_vectors) || !nrow(eig_vectors) || nrow(eig_vectors) != nrow(states)) {
    return(NULL)
  }

  projections <- tryCatch(solve(eig_vectors, states), error = function(e) NULL)
  if (is.null(projections)) {
    return(NULL)
  }

  dominant_modes <- seq_len(min(3L, nrow(projections)))
  data.frame(
    initial_state = init_id,
    mode = dominant_modes,
    amplitude_modulus = vapply(dominant_modes, function(i) Mod(projections[i, ncol(projections)]), numeric(1)),
    stringsAsFactors = FALSE
  )
}

classify_dynamics_regime <- function(eigen_analysis) {
  if (is.null(eigen_analysis) || !isTRUE(eigen_analysis$available)) {
    return(list(discrete = "unavailable", continuous = "unavailable"))
  }

  discrete <- if (isTRUE(eigen_analysis$unit_disk_strict)) {
    "asymptotically_stable"
  } else if (isTRUE(eigen_analysis$unit_disk_all)) {
    "marginal_or_neutral"
  } else {
    "unstable"
  }

  continuous <- if (is.finite(eigen_analysis$spectral_abscissa) && eigen_analysis$spectral_abscissa < 0) {
    "asymptotically_stable"
  } else if (is.finite(eigen_analysis$spectral_abscissa) && abs(eigen_analysis$spectral_abscissa) <= 1e-08) {
    "marginal_or_neutral"
  } else {
    "unstable"
  }

  list(discrete = discrete, continuous = continuous)
}

analyze_dynamics <- function(mat, eigen_analysis, tol = 1e-08, discrete_steps = 12L, continuous_steps = 40L, dt = 0.1) {
  if (nrow(mat) != ncol(mat)) {
    return(list(available = FALSE))
  }

  row_labels <- rownames(mat)
  initials <- generate_initial_state_library(nrow(mat))

  discrete_runs <- lapply(initials, function(init) {
    states <- simulate_discrete_trajectory(mat, init$vector, steps = discrete_steps)
    list(id = init$id, states = states)
  })
  continuous_runs <- lapply(initials, function(init) {
    states <- simulate_continuous_euler(mat, init$vector, steps = continuous_steps, dt = dt)
    list(id = init$id, states = states)
  })

  summary_rows <- c(
    lapply(discrete_runs, function(run) trajectory_summary_row("discrete", run$id, run$states)),
    lapply(continuous_runs, function(run) trajectory_summary_row("continuous_euler", run$id, run$states))
  )
  trajectory_summary <- do.call(rbind, summary_rows)

  trajectory_series <- do.call(
    rbind,
    c(
      lapply(discrete_runs, function(run) trajectory_series_frame("discrete", run$id, run$states, row_labels)),
      lapply(continuous_runs, function(run) trajectory_series_frame("continuous_euler", run$id, run$states, row_labels))
    )
  )

  mode_projection <- do.call(
    rbind,
    Filter(
      Negate(is.null),
      lapply(discrete_runs, function(run) mode_projection_frame(run$states, run$id, eigen_analysis$eigenvectors, row_labels))
    )
  )

  regimes <- classify_dynamics_regime(eigen_analysis)

  list(
    available = TRUE,
    config = list(discrete_steps = discrete_steps, continuous_steps = continuous_steps, dt = dt),
    regimes = regimes,
    trajectory_summary = trajectory_summary,
    trajectory_series = trajectory_series,
    mode_projection = if (is.null(mode_projection)) NULL else mode_projection
  )
}
