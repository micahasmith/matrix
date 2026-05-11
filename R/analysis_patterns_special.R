analyze_patterns <- function(mat) {
  row_cor <- safe_cor(mat)
  col_cor <- safe_cor_cols(mat)
  row_order <- safe_hclust_order(mat, margin = 1L)
  col_order <- safe_hclust_order(mat, margin = 2L)

  duplicated_rows <- duplicated(as.data.frame(mat))
  duplicated_cols <- duplicated(as.data.frame(t(mat)))

  list(
    row_correlation = row_cor,
    column_correlation = col_cor,
    row_cluster_order = if (is.null(row_order)) NULL else rownames(mat)[row_order],
    column_cluster_order = if (is.null(col_order)) NULL else colnames(mat)[col_order],
    row_cluster_index = row_order,
    column_cluster_index = col_order,
    duplicated_row_count = sum(duplicated_rows),
    duplicated_column_count = sum(duplicated_cols)
  )
}

analyze_special_cases <- function(mat, structure, linalg, eigen_analysis, tol = 1e-08) {
  out <- list()

  if (nrow(mat) == ncol(mat) && structure$symmetric && all(mat >= -tol)) {
    if (all(abs(diag(mat)) <= tol) || is_binary_like(mat, tol = tol) || is_integer_like(mat, tol = tol)) {
      degree <- rowSums(mat)
      laplacian <- diag(as.vector(degree), nrow = length(degree), ncol = length(degree)) - mat
      lap_eig <- safe_eigen(laplacian, symmetric = TRUE)

      out$graph_like <- list(
        detected = TRUE,
        weighted = !is_binary_like(mat, tol = tol),
        degree_summary = vector_summary(degree),
        average_degree = mean(degree),
        laplacian_zero_eigenvalues = if (!is.null(lap_eig)) {
          sum(abs(lap_eig$values) <= 1e-06)
        } else {
          NA_integer_
        },
        estimated_connected_components = if (!is.null(lap_eig)) {
          sum(abs(lap_eig$values) <= 1e-06)
        } else {
          NA_integer_
        },
        algebraic_connectivity = if (!is.null(lap_eig) && length(lap_eig$values) >= 2) {
          sort(Re(lap_eig$values))[2]
        } else {
          NA_real_
        }
      )
    }
  }

  if (isTRUE(structure$row_stochastic)) {
    eig <- safe_eigen(t(mat), symmetric = FALSE)
    steady_state <- NULL
    if (!is.null(eig)) {
      idx <- which.min(abs(eig$values - 1))
      vec <- Re(eig$vectors[, idx])
      if (sum(vec) != 0) {
        steady_state <- vec / sum(vec)
      }
    }

    out$markov_like <- list(
      detected = TRUE,
      steady_state = steady_state,
      dominant_eigenvalue_gap = if (!is.null(eig)) {
        ord <- sort(Mod(eig$values), decreasing = TRUE)
        if (length(ord) >= 2) ord[1] - ord[2] else NA_real_
      } else {
        NA_real_
      },
      second_largest_modulus = if (!is.null(eig)) {
        ord <- sort(Mod(eig$values), decreasing = TRUE)
        if (length(ord) >= 2) ord[2] else NA_real_
      } else {
        NA_real_
      }
    )
  }

  if (linalg$rank < min(dim(mat))) {
    out$low_rank_structure <- list(
      detected = TRUE,
      numerical_nullity = linalg$numerical_nullity,
      effective_rank = linalg$effective_rank,
      components_for_90pct_energy = linalg$low_rank_energy_90
    )
  }

  if (isTRUE(eigen_analysis$available)) {
    out$eigenvalue_flags <- list(
      unstable_continuous = is.finite(eigen_analysis$spectral_abscissa) && eigen_analysis$spectral_abscissa > 0,
      unstable_discrete = !isTRUE(eigen_analysis$unit_disk_all),
      oscillatory = !isTRUE(eigen_analysis$all_real),
      repeated_modes = isTRUE(eigen_analysis$repeated_eigenvalue_count > 0)
    )
  }

  out
}
