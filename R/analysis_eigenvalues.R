count_near_unique_complex <- function(values, tol = 1e-06) {
  if (!length(values)) {
    return(0L)
  }

  used <- rep(FALSE, length(values))
  count <- 0L

  for (i in seq_along(values)) {
    if (used[i]) {
      next
    }
    used[abs(values - values[i]) <= tol] <- TRUE
    count <- count + 1L
  }

  count
}

cluster_eigenvalues <- function(values, tol = 1e-06) {
  if (!length(values)) {
    return(list())
  }

  used <- rep(FALSE, length(values))
  clusters <- list()

  for (i in seq_along(values)) {
    if (used[i]) {
      next
    }

    members <- which(abs(values - values[i]) <= tol)
    used[members] <- TRUE
    clusters[[length(clusters) + 1L]] <- members
  }

  clusters
}

approx_geometric_multiplicity <- function(mat, lambda, tol = 1e-06) {
  shifted <- mat - diag(lambda, nrow(mat), ncol(mat))
  qr_obj <- tryCatch(qr(shifted, tol = tol), error = function(e) NULL)
  if (is.null(qr_obj)) {
    return(NA_integer_)
  }
  ncol(mat) - qr_obj$rank
}

normalize_mode_vector <- function(vec) {
  if (is.null(vec) || !length(vec)) {
    return(NULL)
  }
  abs_vec <- Mod(vec)
  total <- sum(abs_vec)
  if (total <= 0) {
    return(rep(0, length(vec)))
  }
  abs_vec / total
}

extract_mode_summary <- function(values, vectors, row_labels) {
  if (is.null(values) || is.null(vectors) || !length(values)) {
    return(NULL)
  }

  dominant_index <- which.max(Mod(values))
  dominant_vec <- vectors[, dominant_index]
  dominant_weights <- normalize_mode_vector(dominant_vec)

  second_index <- if (length(values) >= 2) order(Mod(values), decreasing = TRUE)[2] else NA_integer_
  second_vec <- if (!is.na(second_index)) vectors[, second_index] else NULL
  second_weights <- normalize_mode_vector(second_vec)

  list(
    dominant_index = dominant_index,
    dominant_eigenvalue = values[dominant_index],
    dominant_weights = dominant_weights,
    dominant_order = if (!is.null(dominant_weights)) row_labels[order(dominant_weights, decreasing = TRUE)] else NULL,
    second_index = second_index,
    second_eigenvalue = if (!is.na(second_index)) values[second_index] else NA_complex_,
    second_weights = second_weights,
    second_order = if (!is.null(second_weights)) row_labels[order(second_weights, decreasing = TRUE)] else NULL
  )
}

build_degeneracy_summary <- function(mat, values, tol = 1e-06) {
  if (!length(values)) {
    return(list(clusters = list(), defective_suspected = FALSE))
  }

  clusters <- cluster_eigenvalues(values, tol = tol)
  summary <- lapply(seq_along(clusters), function(i) {
    idx <- clusters[[i]]
    representative <- values[idx[1]]
    algebraic <- length(idx)
    geometric <- approx_geometric_multiplicity(mat, representative, tol = tol)

    list(
      cluster_id = i,
      representative = representative,
      algebraic_multiplicity = algebraic,
      geometric_multiplicity = geometric,
      defective_suspected = is.finite(geometric) && geometric < algebraic
    )
  })

  list(
    clusters = summary,
    defective_suspected = any(vapply(summary, function(x) isTRUE(x$defective_suspected), logical(1)))
  )
}

build_degeneracy_tolerance_sweep <- function(mat, values, tolerances = c(1e-08, 1e-07, 1e-06, 1e-05, 1e-04)) {
  if (!length(values)) {
    return(list(
      sweeps = list(),
      summary = list(
        defective_hit_fraction = NA_real_,
        repeated_hit_fraction = NA_real_,
        stable_cluster_count = NA,
        confidence = "unavailable"
      )
    ))
  }

  sweeps <- lapply(tolerances, function(tol) {
    deg <- build_degeneracy_summary(mat, values, tol = tol)
    repeated_clusters <- sum(vapply(deg$clusters, function(x) x$algebraic_multiplicity > 1, logical(1)))
    data.frame(
      tolerance = tol,
      cluster_count = length(deg$clusters),
      repeated_cluster_count = repeated_clusters,
      defective_suspected = deg$defective_suspected,
      stringsAsFactors = FALSE
    )
  })

  sweep_df <- do.call(rbind, sweeps)
  defective_fraction <- mean(sweep_df$defective_suspected)
  repeated_fraction <- mean(sweep_df$repeated_cluster_count > 0)
  stable_cluster_count <- length(unique(sweep_df$cluster_count)) == 1

  confidence <- if (defective_fraction >= 0.8) {
    "high"
  } else if (defective_fraction >= 0.4) {
    "medium"
  } else if (defective_fraction > 0) {
    "low"
  } else {
    "none"
  }

  list(
    sweeps = sweep_df,
    summary = list(
      defective_hit_fraction = defective_fraction,
      repeated_hit_fraction = repeated_fraction,
      stable_cluster_count = stable_cluster_count,
      confidence = confidence
    )
  )
}

analyze_eigenvalues <- function(mat, structure, tol = 1e-08) {
  if (nrow(mat) != ncol(mat)) {
    return(list(
      available = FALSE,
      eigenvalues = NULL,
      spectral_radius = NA_real_,
      positive_semidefinite = FALSE,
      negative_semidefinite = FALSE
    ))
  }

  eig <- safe_eigen(mat, symmetric = FALSE)
  if (is.null(eig)) {
    return(list(
      available = FALSE,
      eigenvalues = NULL,
      spectral_radius = NA_real_,
      positive_semidefinite = FALSE,
      negative_semidefinite = FALSE
    ))
  }

  values <- eig$values
  real_parts <- Re(values)
  imag_parts <- Im(values)
  modulus <- Mod(values)
  non_dominant_modulus <- sort(modulus, decreasing = TRUE)

  zero_mask <- modulus <= 1e-06
  repeated_count <- length(values) - count_near_unique_complex(values, tol = 1e-06)
  all_real <- all(abs(imag_parts) <= 1e-08)
  unit_disk_all <- all(modulus <= 1 + 1e-08)
  unit_disk_strict <- all(modulus < 1 - 1e-08)
  symmetric_case <- isTRUE(structure$symmetric)

  positive_count <- if (symmetric_case) sum(real_parts > 1e-06) else NA_integer_
  negative_count <- if (symmetric_case) sum(real_parts < -1e-06) else NA_integer_
  near_zero_count <- if (symmetric_case) sum(abs(real_parts) <= 1e-06) else sum(zero_mask)

  spectral_gap_modulus <- if (length(non_dominant_modulus) >= 2) {
    non_dominant_modulus[1] - non_dominant_modulus[2]
  } else {
    NA_real_
  }

  dominant_index <- if (length(modulus)) which.max(modulus) else NA_integer_
  mode_summary <- extract_mode_summary(values, eig$vectors, rownames(mat))
  degeneracy_summary <- build_degeneracy_summary(mat, values, tol = 1e-06)
  degeneracy_sweep <- build_degeneracy_tolerance_sweep(mat, values)

  list(
    available = TRUE,
    eigenvalues = values,
    eigenvectors = eig$vectors,
    spectral_radius = if (length(modulus)) max(modulus) else NA_real_,
    spectral_abscissa = if (length(real_parts)) max(real_parts) else NA_real_,
    spectral_gap_modulus = spectral_gap_modulus,
    dominant_index = dominant_index,
    dominant_eigenvalue = if (is.na(dominant_index)) NA_complex_ else values[dominant_index],
    mode_summary = mode_summary,
    degeneracy = degeneracy_summary,
    degeneracy_sweep = degeneracy_sweep,
    all_real = all_real,
    complex_eigenvalue_count = sum(abs(imag_parts) > 1e-08),
    zero_eigenvalue_count = sum(zero_mask),
    repeated_eigenvalue_count = repeated_count,
    defective_suspected = degeneracy_summary$defective_suspected,
    defective_confidence = degeneracy_sweep$summary$confidence,
    unit_disk_all = unit_disk_all,
    unit_disk_strict = unit_disk_strict,
    symmetric_inertia = list(
      positive = positive_count,
      negative = negative_count,
      zero = near_zero_count
    ),
    positive_semidefinite = symmetric_case && all(real_parts >= -1e-06),
    negative_semidefinite = symmetric_case && all(real_parts <= 1e-06)
  )
}

eigenvalue_metrics_frame <- function(analysis) {
  eig <- analysis$eigen_analysis
  if (is.null(eig) || !isTRUE(eig$available)) {
    return(NULL)
  }

  data.frame(
    metric = c(
      "spectral_radius",
      "spectral_abscissa",
      "spectral_gap_modulus",
      "all_real",
      "complex_eigenvalue_count",
      "zero_eigenvalue_count",
      "repeated_eigenvalue_count",
      "defective_suspected",
      "defective_confidence",
      "defective_hit_fraction",
      "repeated_hit_fraction",
      "stable_cluster_count_across_tolerances",
      "unit_disk_all",
      "unit_disk_strict",
      "positive_semidefinite",
      "negative_semidefinite",
      "inertia_positive",
      "inertia_negative",
      "inertia_zero"
    ),
    value = c(
      as.character(eig$spectral_radius),
      as.character(eig$spectral_abscissa),
      as.character(eig$spectral_gap_modulus),
      as.character(eig$all_real),
      as.character(eig$complex_eigenvalue_count),
      as.character(eig$zero_eigenvalue_count),
      as.character(eig$repeated_eigenvalue_count),
      as.character(eig$defective_suspected),
      as.character(eig$defective_confidence),
      as.character(eig$degeneracy_sweep$summary$defective_hit_fraction),
      as.character(eig$degeneracy_sweep$summary$repeated_hit_fraction),
      as.character(eig$degeneracy_sweep$summary$stable_cluster_count),
      as.character(eig$unit_disk_all),
      as.character(eig$unit_disk_strict),
      as.character(eig$positive_semidefinite),
      as.character(eig$negative_semidefinite),
      as.character(eig$symmetric_inertia$positive),
      as.character(eig$symmetric_inertia$negative),
      as.character(eig$symmetric_inertia$zero)
    ),
    stringsAsFactors = FALSE
  )
}

eigenvalue_detail_frame <- function(analysis) {
  eig <- analysis$eigen_analysis
  if (is.null(eig) || !isTRUE(eig$available) || is.null(eig$eigenvalues)) {
    return(NULL)
  }

  values <- eig$eigenvalues
  data.frame(
    index = seq_along(values),
    real = Re(values),
    imaginary = Im(values),
    modulus = Mod(values),
    is_near_zero = Mod(values) <= 1e-06,
    stringsAsFactors = FALSE
  )
}

eigenvalue_mode_frame <- function(analysis) {
  eig <- analysis$eigen_analysis
  if (is.null(eig) || !isTRUE(eig$available) || is.null(eig$mode_summary)) {
    return(NULL)
  }

  row_labels <- rownames(analysis$descriptive_statistics$row_summary)
  dominant_weights <- eig$mode_summary$dominant_weights
  second_weights <- eig$mode_summary$second_weights

  data.frame(
    index = seq_along(row_labels),
    label = row_labels,
    dominant_mode_weight = if (is.null(dominant_weights)) NA_real_ else dominant_weights,
    second_mode_weight = if (is.null(second_weights)) NA_real_ else second_weights,
    stringsAsFactors = FALSE
  )
}

eigenvalue_degeneracy_frame <- function(analysis) {
  eig <- analysis$eigen_analysis
  if (is.null(eig) || !isTRUE(eig$available) || !length(eig$degeneracy$clusters)) {
    return(NULL)
  }

  do.call(
    rbind,
    lapply(eig$degeneracy$clusters, function(cluster) {
      data.frame(
        cluster_id = cluster$cluster_id,
        representative_real = Re(cluster$representative),
        representative_imaginary = Im(cluster$representative),
        representative_modulus = Mod(cluster$representative),
        algebraic_multiplicity = cluster$algebraic_multiplicity,
        geometric_multiplicity = cluster$geometric_multiplicity,
        defective_suspected = cluster$defective_suspected,
        stringsAsFactors = FALSE
      )
    })
  )
}

eigenvalue_degeneracy_sweep_frame <- function(analysis) {
  eig <- analysis$eigen_analysis
  if (is.null(eig) || !isTRUE(eig$available) || is.null(eig$degeneracy_sweep$sweeps)) {
    return(NULL)
  }

  eig$degeneracy_sweep$sweeps
}
