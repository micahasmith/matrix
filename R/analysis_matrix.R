matrix_signature <- function(mat, digits = 8) {
  paste(format(round(as.vector(mat), digits = digits), scientific = FALSE, trim = TRUE), collapse = "|")
}

analyze_matrix <- function(mat, tol = 1e-08) {
  mat <- safe_numeric_matrix(mat)

  rownames(mat) <- safe_name_vector(rownames(mat), "row_", nrow(mat))
  colnames(mat) <- safe_name_vector(colnames(mat), "col_", ncol(mat))

  meta <- analyze_metadata(mat, tol = tol)
  stats <- analyze_descriptive_statistics(mat)
  structure <- analyze_structure(mat, tol = tol)
  linalg <- analyze_linear_algebra(mat, tol = tol)
  eigen_analysis <- analyze_eigenvalues(mat, structure = structure, tol = tol)
  patterns <- analyze_patterns(mat)
  dynamics <- analyze_dynamics(mat, eigen_analysis = eigen_analysis, tol = tol)

  linalg$eigenvalues <- eigen_analysis$eigenvalues
  linalg$spectral_radius <- eigen_analysis$spectral_radius
  linalg$positive_semidefinite <- eigen_analysis$positive_semidefinite
  linalg$negative_semidefinite <- eigen_analysis$negative_semidefinite

  special <- analyze_special_cases(
    mat,
    structure = structure,
    linalg = linalg,
    eigen_analysis = eigen_analysis,
    tol = tol
  )

  list(
    metadata = meta,
    descriptive_statistics = stats,
    structure = structure,
    linear_algebra = linalg,
    eigen_analysis = eigen_analysis,
    patterns = patterns,
    dynamics = dynamics,
    special_cases = special
  )
}

analyze_metadata <- function(mat, tol = 1e-08) {
  values <- as.vector(mat)
  finite_values <- values[is.finite(values)]

  list(
    n_rows = nrow(mat),
    n_cols = ncol(mat),
    element_count = length(values),
    is_square = nrow(mat) == ncol(mat),
    missing_count = sum(is.na(values)),
    finite_fraction = if (length(values)) mean(is.finite(values)) else NA_real_,
    zero_fraction = if (length(values)) mean(abs(values) <= tol, na.rm = TRUE) else NA_real_,
    nonzero_fraction = if (length(values)) mean(abs(values) > tol, na.rm = TRUE) else NA_real_,
    positive_fraction = if (length(values)) mean(values > 0, na.rm = TRUE) else NA_real_,
    negative_fraction = if (length(values)) mean(values < 0, na.rm = TRUE) else NA_real_,
    binary_like = is_binary_like(values, tol = tol),
    integer_like = is_integer_like(values, tol = tol),
    unique_value_count = length(unique(finite_values)),
    range = if (length(finite_values)) range(finite_values) else c(NA_real_, NA_real_)
  )
}

analyze_descriptive_statistics <- function(mat) {
  values <- as.vector(mat)
  overall <- vector_summary(values)

  row_summary <- do.call(
    rbind,
    lapply(seq_len(nrow(mat)), function(i) vector_summary(mat[i, , drop = TRUE]))
  )
  column_summary <- do.call(
    rbind,
    lapply(seq_len(ncol(mat)), function(j) vector_summary(mat[, j, drop = TRUE]))
  )

  rownames(row_summary) <- rownames(mat)
  rownames(column_summary) <- colnames(mat)

  list(
    overall = overall,
    row_summary = as.data.frame(row_summary, row.names = rownames(mat)),
    column_summary = as.data.frame(column_summary, row.names = colnames(mat))
  )
}

analyze_structure <- function(mat, tol = 1e-08) {
  square <- nrow(mat) == ncol(mat)
  diag_part <- diag(mat)

  off_diag_zero <- FALSE
  if (square) {
    off_diag_zero <- all(abs(mat[row(mat) != col(mat)]) <= tol)
  }

  lower_zero <- FALSE
  upper_zero <- FALSE
  symmetric <- FALSE
  skew_symmetric <- FALSE

  if (square) {
    lower_zero <- all(abs(mat[lower.tri(mat)]) <= tol)
    upper_zero <- all(abs(mat[upper.tri(mat)]) <= tol)
    symmetric <- approx_equal_matrix(mat, t(mat), tol = tol)
    skew_symmetric <- approx_equal_matrix(mat, -t(mat), tol = tol)
  }

  row_sums <- rowSums(mat, na.rm = TRUE)
  col_sums <- colSums(mat, na.rm = TRUE)

  list(
    diagonal = square && off_diag_zero,
    identity_like = square &&
      off_diag_zero &&
      all(abs(diag_part - 1) <= tol),
    upper_triangular = square && lower_zero,
    lower_triangular = square && upper_zero,
    symmetric = symmetric,
    skew_symmetric = skew_symmetric,
    row_sums = row_sums,
    column_sums = col_sums,
    row_sum_range = range(row_sums),
    column_sum_range = range(col_sums),
    row_stochastic = square && all(abs(row_sums - 1) <= 1e-06) && all(mat >= -tol),
    column_stochastic = square && all(abs(col_sums - 1) <= 1e-06) && all(mat >= -tol),
    orthogonal_like = if (square) {
      approx_equal_matrix(t(mat) %*% mat, diag(ncol(mat)), tol = 1e-06)
    } else {
      FALSE
    }
  )
}
