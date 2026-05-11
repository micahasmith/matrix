dynamics_summary_lines <- function(analysis) {
  dyn <- analysis$dynamics
  if (is.null(dyn) || !isTRUE(dyn$available)) {
    return(character(0))
  }

  discrete_top <- dyn$trajectory_summary[
    dyn$trajectory_summary$system == "discrete",
    ,
    drop = FALSE
  ]
  continuous_top <- dyn$trajectory_summary[
    dyn$trajectory_summary$system == "continuous_euler",
    ,
    drop = FALSE
  ]

  top_discrete <- if (nrow(discrete_top)) {
    discrete_top[which.max(discrete_top$growth_ratio), , drop = FALSE]
  } else {
    NULL
  }
  top_continuous <- if (nrow(continuous_top)) {
    continuous_top[which.max(continuous_top$growth_ratio), , drop = FALSE]
  } else {
    NULL
  }

  lines <- c(
    sprintf("Discrete-time regime: %s.", dyn$regimes$discrete),
    sprintf("Continuous-time surrogate regime: %s.", dyn$regimes$continuous)
  )

  if (!is.null(top_discrete)) {
    lines <- c(
      lines,
      sprintf(
        "The most amplified discrete initial condition is %s with growth ratio %s.",
        top_discrete$initial_state[1],
        format_num(top_discrete$growth_ratio[1])
      )
    )
  }
  if (!is.null(top_continuous)) {
    lines <- c(
      lines,
      sprintf(
        "The most amplified continuous-surrogate initial condition is %s with growth ratio %s.",
        top_continuous$initial_state[1],
        format_num(top_continuous$growth_ratio[1])
      )
    )
  }

  lines
}

generate_dynamics_interpretation <- function(analysis) {
  dyn <- analysis$dynamics
  if (is.null(dyn) || !isTRUE(dyn$available)) {
    return(c(
      "Dynamics Interpretation",
      "=======================",
      "",
      "Dynamics analysis is unavailable because the matrix is not square."
    ))
  }

  discrete_summary <- dyn$trajectory_summary[dyn$trajectory_summary$system == "discrete", , drop = FALSE]
  continuous_summary <- dyn$trajectory_summary[dyn$trajectory_summary$system == "continuous_euler", , drop = FALSE]

  c(
    "Dynamics Interpretation",
    "=======================",
    "",
    sprintf("Discrete regime: %s", dyn$regimes$discrete),
    sprintf("Continuous surrogate regime: %s", dyn$regimes$continuous),
    sprintf("Discrete trajectory count: %d", nrow(discrete_summary)),
    sprintf("Continuous surrogate trajectory count: %d", nrow(continuous_summary)),
    "",
    "Interpretive notes",
    "------------------",
    dynamics_summary_lines(analysis),
    "",
    "Suggested next steps",
    "--------------------",
    suggest_dynamics_usages(analysis)
  )
}

suggest_dynamics_usages <- function(analysis) {
  dyn <- analysis$dynamics
  if (is.null(dyn) || !isTRUE(dyn$available)) {
    return(character(0))
  }

  usages <- c(
    "Use the trajectory summaries to identify which initial conditions feed the strongest transient or asymptotic growth.",
    "Use the trajectory tensor to compare coordinate dominance over time instead of only at the endpoint."
  )

  if (identical(dyn$regimes$discrete, "unstable")) {
    usages <- c(usages, "Probe stabilization strategies because the discrete-time dynamics amplify at least some modes.")
  }
  if (identical(dyn$regimes$continuous, "unstable")) {
    usages <- c(usages, "Probe damping or feedback because the continuous-time surrogate contains growing modes.")
  }
  if (!is.null(dyn$mode_projection) && nrow(dyn$mode_projection)) {
    usages <- c(usages, "Use the modal projections to connect trajectory growth back to the leading eigenmodes.")
  }

  unique(usages)
}
