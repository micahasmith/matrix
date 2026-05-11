interpret_eigenvalues <- function(analysis) {
  eig <- analysis$eigen_analysis
  structure <- analysis$structure
  special <- analysis$special_cases

  if (is.null(eig) || !isTRUE(eig$available)) {
    return(character(0))
  }

  notes <- c(
    sprintf("The spectral radius is %s, which sets the dominant eigenvalue scale.", format_num(eig$spectral_radius))
  )

  if (is.finite(eig$spectral_gap_modulus)) {
    notes <- c(notes, sprintf("The modulus spectral gap is %s, so dominant-mode separation is %s.", format_num(eig$spectral_gap_modulus), if (eig$spectral_gap_modulus > 0.1) "clear" else "weak"))
  }
  if (isTRUE(eig$all_real)) {
    notes <- c(notes, "All eigenvalues are real, so the dominant modal behavior is non-oscillatory.")
  } else {
    notes <- c(notes, "Complex eigenvalues are present, which suggests oscillatory or rotational modal behavior.")
  }
  if (isTRUE(eig$positive_semidefinite)) {
    notes <- c(notes, "The eigenvalue signs are consistent with a positive semidefinite matrix.")
  } else if (isTRUE(eig$negative_semidefinite)) {
    notes <- c(notes, "The eigenvalue signs are consistent with a negative semidefinite matrix.")
  } else if (isTRUE(structure$symmetric) && !is.na(eig$symmetric_inertia$positive) && !is.na(eig$symmetric_inertia$negative)) {
    if (eig$symmetric_inertia$positive > 0 && eig$symmetric_inertia$negative > 0) {
      notes <- c(notes, "The symmetric spectrum has mixed signs, so the matrix is indefinite.")
    }
  }
  if (isTRUE(null_to_na(special$eigenvalue_flags$unstable_discrete))) {
    notes <- c(notes, "At least one eigenvalue lies outside the unit disk, so a discrete-time iteration based on this matrix would amplify some modes.")
  }
  if (isTRUE(null_to_na(special$eigenvalue_flags$unstable_continuous))) {
    notes <- c(notes, "The spectral abscissa is positive, so a continuous-time linear system built from this matrix would contain growing modes.")
  }
  if (isTRUE(null_to_na(special$eigenvalue_flags$repeated_modes))) {
    notes <- c(notes, "Repeated or near-repeated eigenvalues are present, which can indicate degenerate or weakly separated modal structure.")
  }
  if (isTRUE(eig$defective_suspected)) {
    notes <- c(notes, "At least one repeated eigenvalue cluster appears to have reduced geometric multiplicity, so defective or nearly defective modal behavior may be present.")
  }
  if (!is.null(eig$degeneracy_sweep$summary$confidence)) {
    notes <- c(
      notes,
      sprintf(
        "The defective-spectrum confidence is %s across the tolerance sweep (hit fraction %s).",
        eig$defective_confidence,
        format_num(eig$degeneracy_sweep$summary$defective_hit_fraction)
      )
    )
  }
  if (isFALSE(eig$degeneracy_sweep$summary$stable_cluster_count)) {
    notes <- c(notes, "The repeated-eigenvalue clustering changes across tolerances, so multiplicity structure is numerically sensitive.")
  }
  if (!is.null(eig$mode_summary$dominant_weights)) {
    top_mode <- head(eig$mode_summary$dominant_order, 3)
    notes <- c(notes, sprintf("The dominant eigenvector is concentrated most strongly on: %s.", paste(top_mode, collapse = ", ")))
  }
  if (!is.null(eig$mode_summary$second_order) && length(eig$mode_summary$second_order)) {
    second_mode <- head(eig$mode_summary$second_order, 3)
    notes <- c(notes, sprintf("The second modal direction is concentrated on: %s.", paste(second_mode, collapse = ", ")))
  }
  if (!is.null(special$graph_like$algebraic_connectivity) && is.finite(special$graph_like$algebraic_connectivity)) {
    notes <- c(notes, sprintf("The graph-style algebraic connectivity is %s.", format_num(special$graph_like$algebraic_connectivity)))
  }
  if (!is.null(special$markov_like$second_largest_modulus) && is.finite(special$markov_like$second_largest_modulus)) {
    notes <- c(notes, sprintf("The second-largest Markov eigenvalue modulus is %s, which informs mixing speed.", format_num(special$markov_like$second_largest_modulus)))
  }

  unique(notes)
}

suggest_eigenvalue_usages <- function(analysis) {
  eig <- analysis$eigen_analysis
  special <- analysis$special_cases

  if (is.null(eig) || !isTRUE(eig$available)) {
    return(character(0))
  }

  usages <- c("Use the eigenvalue spectrum to identify dominant modes, weak modes, and stability boundaries.")

  if (isTRUE(eig$positive_semidefinite)) {
    usages <- c(usages, "Use eigendecomposition for principal-component-style summaries, kernel inspection, or covariance geometry.")
  }
  if (!is.null(eig$mode_summary$dominant_weights)) {
    usages <- c(usages, "Use dominant eigenvector loadings to identify which states, rows, or entities control the leading mode.")
  }
  if (isTRUE(eig$defective_suspected)) {
    usages <- c(usages, "Inspect repeated-eigenvalue clusters carefully because small perturbations may change modal structure disproportionately.")
  }
  if (identical(eig$defective_confidence, "low")) {
    usages <- c(usages, "Because the defect signal is weak across tolerances, validate it with perturbation tests before treating it as structural.")
  }
  if (identical(eig$defective_confidence, "high")) {
    usages <- c(usages, "Because the defect signal is robust across tolerances, prioritize investigating modal fragility and non-diagonalizable behavior.")
  }
  if (!isTRUE(eig$all_real)) {
    usages <- c(usages, "Inspect complex eigenpairs for oscillatory dynamics, rotations, or cyclical state transitions.")
  }
  if (isTRUE(null_to_na(special$eigenvalue_flags$unstable_discrete)) || isTRUE(null_to_na(special$eigenvalue_flags$unstable_continuous))) {
    usages <- c(usages, "Use the unstable eigenmodes to guide regularization, stabilization, or bounded simulation design.")
  }
  if (!is.null(special$graph_like$detected) && isTRUE(special$graph_like$detected)) {
    usages <- c(usages, "Use graph spectral quantities for connectivity ranking, cut structure, or spectral clustering.")
  }
  if (!is.null(special$markov_like$detected) && isTRUE(special$markov_like$detected)) {
    usages <- c(usages, "Use the eigenvalue gap to estimate Markov mixing speed and persistence of transient modes.")
  }

  unique(usages)
}

generate_eigenvalue_interpretation <- function(analysis) {
  eig <- analysis$eigen_analysis
  if (is.null(eig) || !isTRUE(eig$available)) {
    return(c(
      "Eigenvalue Interpretation",
      "=========================",
      "",
      "Eigenvalue analysis is unavailable because the matrix is not square or decomposition failed."
    ))
  }

  c(
    "Eigenvalue Interpretation",
    "=========================",
    "",
    sprintf("Spectral radius: %s", format_num(eig$spectral_radius)),
    sprintf("Spectral abscissa: %s", format_num(eig$spectral_abscissa)),
    sprintf("Spectral gap (modulus): %s", format_num(eig$spectral_gap_modulus)),
    sprintf("All eigenvalues real: %s", yes_no(eig$all_real)),
    sprintf("Complex eigenvalue count: %s", format_num(eig$complex_eigenvalue_count)),
    sprintf("Zero eigenvalue count: %s", format_num(eig$zero_eigenvalue_count)),
    sprintf("Repeated eigenvalue count: %s", format_num(eig$repeated_eigenvalue_count)),
    sprintf("Defective spectrum suspected: %s", yes_no(eig$defective_suspected)),
    sprintf("Defective-spectrum confidence: %s", eig$defective_confidence),
    sprintf("Defective hit fraction across tolerances: %s", format_num(eig$degeneracy_sweep$summary$defective_hit_fraction)),
    sprintf("Repeated-cluster hit fraction across tolerances: %s", format_num(eig$degeneracy_sweep$summary$repeated_hit_fraction)),
    sprintf("Stable cluster count across tolerances: %s", yes_no(isTRUE(eig$degeneracy_sweep$summary$stable_cluster_count))),
    sprintf("Inside unit disk: %s", yes_no(eig$unit_disk_all)),
    sprintf("Strictly inside unit disk: %s", yes_no(eig$unit_disk_strict)),
    if (!is.null(eig$mode_summary$dominant_order)) sprintf("Dominant mode top labels: %s", paste(head(eig$mode_summary$dominant_order, 5), collapse = ", ")) else "Dominant mode top labels: NA",
    if (!is.null(eig$mode_summary$second_order)) sprintf("Second mode top labels: %s", paste(head(eig$mode_summary$second_order, 5), collapse = ", ")) else "Second mode top labels: NA",
    "",
    "Interpretive notes",
    "------------------",
    interpret_eigenvalues(analysis),
    "",
    "Suggested next steps",
    "--------------------",
    suggest_eigenvalue_usages(analysis)
  )
}

generate_span_eigen_comparison_overview <- function(span_analysis) {
  df <- span_analysis$eigen_comparison
  if (is.null(df) || !nrow(df)) {
    return(c(
      "Span Eigen Comparison",
      "=====================",
      "",
      "No square spans with eigenvalue comparisons were available."
    ))
  }

  top_radius <- head(df[order(-df$spectral_radius), c("span_id", "spectral_radius", "spectral_gap_modulus")], 10)
  lines <- apply(top_radius, 1, function(row) {
    sprintf("%s | radius=%s | gap=%s", row[["span_id"]], format_num(as.numeric(row[["spectral_radius"]])), format_num(as.numeric(row[["spectral_gap_modulus"]])))
  })

  c(
    "Span Eigen Comparison",
    "=====================",
    "",
    sprintf("Square spans with eigen analysis: %d", nrow(df)),
    sprintf("Defective-suspected spans: %d", sum(df$defective_suspected, na.rm = TRUE)),
    sprintf("All-real spans: %d", sum(df$all_real, na.rm = TRUE)),
    "",
    "Top spectral-radius spans",
    "-------------------------",
    lines
  )
}

generate_space_eigen_comparison_overview <- function(space_analysis) {
  df <- space_analysis$eigen_comparison
  if (is.null(df) || !nrow(df)) {
    return(c(
      "Space Eigen Comparison",
      "======================",
      "",
      "No space-level eigen comparisons were available."
    ))
  }

  top_changed <- head(df[order(-abs(df$spectral_gap_delta)), c("space_id", "method", "same_eigen_multiset_as_source", "spectral_radius_delta", "spectral_gap_delta")], 10)
  lines <- apply(top_changed, 1, function(row) {
    sprintf(
      "%s | method=%s | same_spectrum=%s | radius_delta=%s | gap_delta=%s",
      row[["space_id"]],
      row[["method"]],
      row[["same_eigen_multiset_as_source"]],
      format_num(as.numeric(row[["spectral_radius_delta"]])),
      format_num(as.numeric(row[["spectral_gap_delta"]]))
    )
  })

  c(
    "Space Eigen Comparison",
    "======================",
    "",
    sprintf("Analyzed spaces with eigen comparisons: %d", nrow(df)),
    sprintf("Spectrum-preserving spaces: %d", sum(df$same_eigen_multiset_as_source, na.rm = TRUE)),
    sprintf("Defective-suspected spaces: %d", sum(df$defective_suspected, na.rm = TRUE)),
    "",
    "Largest spectral changes vs source",
    "----------------------------------",
    lines
  )
}
