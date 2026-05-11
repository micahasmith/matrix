enumerate_matrix_spans <- function(mat) {
  row_ranges <- unlist(
    lapply(seq_len(nrow(mat)), function(r1) {
      lapply(r1:nrow(mat), function(r2) c(r1, r2))
    }),
    recursive = FALSE
  )
  col_ranges <- unlist(
    lapply(seq_len(ncol(mat)), function(c1) {
      lapply(c1:ncol(mat), function(c2) c(c1, c2))
    }),
    recursive = FALSE
  )

  spans <- vector("list", length(row_ranges) * length(col_ranges))
  idx <- 1L

  for (rr in row_ranges) {
    for (cc in col_ranges) {
      submat <- mat[rr[1]:rr[2], cc[1]:cc[2], drop = FALSE]
      spans[[idx]] <- list(
        span_id = sprintf("r%d_%d__c%d_%d", rr[1], rr[2], cc[1], cc[2]),
        row_start = rr[1],
        row_end = rr[2],
        col_start = cc[1],
        col_end = cc[2],
        n_rows = nrow(submat),
        n_cols = ncol(submat),
        submatrix = submat
      )
      idx <- idx + 1L
    }
  }

  spans
}

summarize_span_analysis <- function(span, analysis) {
  data.frame(
    span_id = span$span_id,
    row_start = span$row_start,
    row_end = span$row_end,
    col_start = span$col_start,
    col_end = span$col_end,
    n_rows = span$n_rows,
    n_cols = span$n_cols,
    element_count = analysis$metadata$element_count,
    rank = analysis$linear_algebra$rank,
    effective_rank = analysis$linear_algebra$effective_rank,
    zero_fraction = analysis$metadata$zero_fraction,
    symmetric = isTRUE(analysis$structure$symmetric),
    diagonal = isTRUE(analysis$structure$diagonal),
    positive_semidefinite = isTRUE(analysis$eigen_analysis$positive_semidefinite),
    row_stochastic = isTRUE(analysis$structure$row_stochastic),
    graph_like = isTRUE(null_to_na(analysis$special_cases$graph_like$detected)),
    low_rank = isTRUE(null_to_na(analysis$special_cases$low_rank_structure$detected)),
    condition_number = analysis$linear_algebra$condition_number,
    stringsAsFactors = FALSE
  )
}

compare_complex_multisets <- function(a, b, tol = 1e-06) {
  if (is.null(a) || is.null(b) || length(a) != length(b)) {
    return(FALSE)
  }

  a_sorted <- a[order(Re(a), Im(a))]
  b_sorted <- b[order(Re(b), Im(b))]
  all(Mod(a_sorted - b_sorted) <= tol)
}

span_eigen_comparison_frame <- function(span_analysis, source_analysis = NULL) {
  if (is.null(source_analysis)) {
    return(NULL)
  }

  source_radius <- source_analysis$eigen_analysis$spectral_radius
  rows <- lapply(span_analysis$spans, function(span_entry) {
    analysis <- span_entry$analysis
    eig <- analysis$eigen_analysis
    if (is.null(eig) || !isTRUE(eig$available)) {
      return(NULL)
    }

    data.frame(
      span_id = span_entry$metadata$span_id,
      n_rows = analysis$metadata$n_rows,
      n_cols = analysis$metadata$n_cols,
      spectral_radius = eig$spectral_radius,
      spectral_gap_modulus = eig$spectral_gap_modulus,
      spectral_abscissa = eig$spectral_abscissa,
      all_real = eig$all_real,
      zero_eigenvalue_count = eig$zero_eigenvalue_count,
      repeated_eigenvalue_count = eig$repeated_eigenvalue_count,
      defective_suspected = eig$defective_suspected,
      spectral_radius_vs_source = if (is.finite(source_radius) && source_radius != 0) eig$spectral_radius / source_radius else NA_real_,
      stringsAsFactors = FALSE
    )
  })

  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) {
    return(NULL)
  }
  do.call(rbind, rows)
}

analyze_matrix_spans <- function(mat, tol = 1e-08, max_spans = 2500L) {
  mat <- safe_numeric_matrix(mat)
  rownames(mat) <- safe_name_vector(rownames(mat), "row_", nrow(mat))
  colnames(mat) <- safe_name_vector(colnames(mat), "col_", ncol(mat))

  total_spans <- (nrow(mat) * (nrow(mat) + 1L) / 2L) * (ncol(mat) * (ncol(mat) + 1L) / 2L)
  if (total_spans > max_spans) {
    stop(sprintf(
      "Refusing to brute-force %d spans because it exceeds max_spans=%d.",
      total_spans,
      max_spans
    ))
  }

  spans <- enumerate_matrix_spans(mat)
  span_analyses <- lapply(spans, function(span) {
    analysis <- analyze_matrix(span$submatrix, tol = tol)
    list(
      metadata = span[setdiff(names(span), "submatrix")],
      submatrix = span$submatrix,
      analysis = analysis
    )
  })

  span_summary <- do.call(
    rbind,
    lapply(seq_along(spans), function(i) summarize_span_analysis(spans[[i]], span_analyses[[i]]$analysis))
  )

  list(
    source_dimensions = dim(mat),
    total_spans = total_spans,
    spans = span_analyses,
    summary = span_summary,
    eigen_comparison = span_eigen_comparison_frame(
      list(spans = span_analyses),
      source_analysis = analyze_matrix(mat, tol = tol)
    )
  )
}

build_permuted_matrix <- function(mat, row_index = seq_len(nrow(mat)), col_index = seq_len(ncol(mat))) {
  out <- mat[row_index, col_index, drop = FALSE]
  rownames(out) <- rownames(mat)[row_index]
  colnames(out) <- colnames(mat)[col_index]
  out
}

get_svd_orders <- function(mat) {
  sv <- safe_svd(mat)
  if (is.null(sv)) {
    return(list(row_index = NULL, col_index = NULL))
  }

  row_index <- if (nrow(sv$u) > 1) safe_order_rank(sv$u[, 1]) else seq_len(nrow(mat))
  col_index <- if (nrow(sv$v) > 1) safe_order_rank(sv$v[, 1]) else seq_len(ncol(mat))

  list(row_index = row_index, col_index = col_index)
}

get_symmetric_spectral_order <- function(mat, tol = 1e-08) {
  if (nrow(mat) != ncol(mat) || !approx_equal_matrix(mat, t(mat), tol = tol)) {
    return(NULL)
  }

  eig <- safe_eigen(mat, symmetric = TRUE)
  if (is.null(eig)) {
    return(NULL)
  }

  if (ncol(eig$vectors) >= 2) {
    safe_order_rank(eig$vectors[, 2])
  } else if (ncol(eig$vectors) == 1) {
    safe_order_rank(eig$vectors[, 1])
  } else {
    NULL
  }
}

enumerate_matrix_spaces <- function(mat, tol = 1e-08) {
  mat <- safe_numeric_matrix(mat)
  rownames(mat) <- safe_name_vector(rownames(mat), "row_", nrow(mat))
  colnames(mat) <- safe_name_vector(colnames(mat), "col_", ncol(mat))

  base_analysis <- analyze_matrix(mat, tol = tol)
  row_cluster_index <- base_analysis$patterns$row_cluster_index
  col_cluster_index <- base_analysis$patterns$column_cluster_index
  svd_orders <- get_svd_orders(mat)
  symmetric_spectral_index <- get_symmetric_spectral_order(mat, tol = tol)

  candidates <- list(
    list(space_id = "original", method = "identity", description = "Original matrix space", row_index = seq_len(nrow(mat)), col_index = seq_len(ncol(mat))),
    list(space_id = "hclust_rows", method = "hierarchical_row_clustering", description = "Rows reordered by hierarchical clustering", row_index = row_cluster_index, col_index = seq_len(ncol(mat))),
    list(space_id = "hclust_cols", method = "hierarchical_column_clustering", description = "Columns reordered by hierarchical clustering", row_index = seq_len(nrow(mat)), col_index = col_cluster_index),
    list(space_id = "hclust_both", method = "hierarchical_row_and_column_clustering", description = "Rows and columns reordered by hierarchical clustering", row_index = row_cluster_index, col_index = col_cluster_index),
    list(space_id = "svd_rows", method = "svd_row_ordering", description = "Rows reordered by the leading left singular vector", row_index = svd_orders$row_index, col_index = seq_len(ncol(mat))),
    list(space_id = "svd_cols", method = "svd_column_ordering", description = "Columns reordered by the leading right singular vector", row_index = seq_len(nrow(mat)), col_index = svd_orders$col_index),
    list(space_id = "svd_both", method = "svd_row_and_column_ordering", description = "Rows and columns reordered by leading singular vectors", row_index = svd_orders$row_index, col_index = svd_orders$col_index),
    list(space_id = "spectral_symmetric", method = "symmetric_spectral_ordering", description = "Simultaneous row and column reordering using a symmetric eigenvector ordering", row_index = symmetric_spectral_index, col_index = symmetric_spectral_index)
  )

  valid_candidates <- Filter(function(candidate) {
    !is.null(candidate$row_index) &&
      !is.null(candidate$col_index) &&
      length(candidate$row_index) == nrow(mat) &&
      length(candidate$col_index) == ncol(mat)
  }, candidates)

  seen_signatures <- character(0)
  spaces <- list()

  for (candidate in valid_candidates) {
    permuted <- build_permuted_matrix(mat, candidate$row_index, candidate$col_index)
    signature <- matrix_signature(permuted)
    if (signature %in% seen_signatures) {
      next
    }

    seen_signatures <- c(seen_signatures, signature)
    spaces[[length(spaces) + 1L]] <- list(
      space_id = candidate$space_id,
      method = candidate$method,
      description = candidate$description,
      row_index = candidate$row_index,
      col_index = candidate$col_index,
      matrix = permuted
    )
  }

  spaces
}

summarize_space_analysis <- function(space, analysis) {
  data.frame(
    space_id = space$space_id,
    method = space$method,
    description = space$description,
    n_rows = analysis$metadata$n_rows,
    n_cols = analysis$metadata$n_cols,
    rank = analysis$linear_algebra$rank,
    effective_rank = analysis$linear_algebra$effective_rank,
    zero_fraction = analysis$metadata$zero_fraction,
    symmetric = isTRUE(analysis$structure$symmetric),
    diagonal = isTRUE(analysis$structure$diagonal),
    positive_semidefinite = isTRUE(analysis$eigen_analysis$positive_semidefinite),
    row_stochastic = isTRUE(analysis$structure$row_stochastic),
    graph_like = isTRUE(null_to_na(analysis$special_cases$graph_like$detected)),
    low_rank = isTRUE(null_to_na(analysis$special_cases$low_rank_structure$detected)),
    duplicated_rows = analysis$patterns$duplicated_row_count,
    duplicated_columns = analysis$patterns$duplicated_column_count,
    condition_number = analysis$linear_algebra$condition_number,
    row_index = collapse_index(space$row_index),
    col_index = collapse_index(space$col_index),
    row_names = paste(rownames(space$matrix), collapse = "|"),
    col_names = paste(colnames(space$matrix), collapse = "|"),
    stringsAsFactors = FALSE
  )
}

space_eigen_comparison_frame <- function(space_analysis) {
  if (!length(space_analysis$spaces)) {
    return(NULL)
  }

  source_analysis <- space_analysis$spaces[[1]]$analysis
  source_eig <- source_analysis$eigen_analysis

  rows <- lapply(space_analysis$spaces, function(space_entry) {
    analysis <- space_entry$analysis
    eig <- analysis$eigen_analysis
    if (is.null(eig) || !isTRUE(eig$available) || is.null(source_eig) || !isTRUE(source_eig$available)) {
      return(NULL)
    }

    data.frame(
      space_id = space_entry$metadata$space_id,
      method = space_entry$metadata$method,
      same_dimension = analysis$metadata$n_rows == source_analysis$metadata$n_rows &&
        analysis$metadata$n_cols == source_analysis$metadata$n_cols,
      same_eigen_multiset_as_source = compare_complex_multisets(eig$eigenvalues, source_eig$eigenvalues),
      spectral_radius = eig$spectral_radius,
      source_spectral_radius = source_eig$spectral_radius,
      spectral_radius_delta = eig$spectral_radius - source_eig$spectral_radius,
      spectral_gap_modulus = eig$spectral_gap_modulus,
      source_spectral_gap_modulus = source_eig$spectral_gap_modulus,
      spectral_gap_delta = eig$spectral_gap_modulus - source_eig$spectral_gap_modulus,
      zero_eigenvalue_delta = eig$zero_eigenvalue_count - source_eig$zero_eigenvalue_count,
      repeated_eigenvalue_delta = eig$repeated_eigenvalue_count - source_eig$repeated_eigenvalue_count,
      defective_suspected = eig$defective_suspected,
      stringsAsFactors = FALSE
    )
  })

  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) {
    return(NULL)
  }

  do.call(rbind, rows)
}

analyze_matrix_spaces <- function(mat, tol = 1e-08, include_spans = FALSE, max_spans = 2500L) {
  mat <- safe_numeric_matrix(mat)
  rownames(mat) <- safe_name_vector(rownames(mat), "row_", nrow(mat))
  colnames(mat) <- safe_name_vector(colnames(mat), "col_", ncol(mat))

  spaces <- enumerate_matrix_spaces(mat, tol = tol)
  analyses <- lapply(spaces, function(space) {
    analysis <- analyze_matrix(space$matrix, tol = tol)
    span_analysis <- if (isTRUE(include_spans)) analyze_matrix_spans(space$matrix, tol = tol, max_spans = max_spans) else NULL

    list(
      metadata = space[setdiff(names(space), "matrix")],
      matrix = space$matrix,
      analysis = analysis,
      span_analysis = span_analysis
    )
  })

  summary <- do.call(
    rbind,
    lapply(seq_along(spaces), function(i) summarize_space_analysis(spaces[[i]], analyses[[i]]$analysis))
  )

  list(
    source_dimensions = dim(mat),
    total_spaces = length(analyses),
    spaces = analyses,
    summary = summary,
    eigen_comparison = space_eigen_comparison_frame(list(spaces = analyses))
  )
}
