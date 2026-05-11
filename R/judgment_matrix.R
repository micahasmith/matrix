yes_no <- function(x) {
  if (isTRUE(x)) "yes" else "no"
}

tree_status <- function(hit, available = TRUE) {
  if (!available) {
    return("[unavailable]")
  }
  if (isTRUE(hit)) {
    return("[hit]")
  }
  "[available]"
}

summarize_findings <- function(analysis) {
  meta <- analysis$metadata
  structure <- analysis$structure
  linalg <- analysis$linear_algebra
  special <- analysis$special_cases

  findings <- c(
    sprintf("The matrix has %d rows and %d columns.", meta$n_rows, meta$n_cols),
    sprintf("Its numerical rank is %d out of a possible %d.", linalg$rank, min(meta$n_rows, meta$n_cols))
  )

  if (meta$zero_fraction > 0.5) {
    findings <- c(findings, "It is sparse enough to suggest compressed or graph-oriented representations.")
  }
  if (isTRUE(structure$symmetric)) {
    findings <- c(findings, "It is symmetric, which often indicates relationships, similarities, covariances, or undirected graph structure.")
  }
  if (isTRUE(analysis$eigen_analysis$positive_semidefinite)) {
    findings <- c(findings, "It is positive semidefinite, so it can behave like a covariance, kernel, or Gram matrix.")
  }
  if (isTRUE(structure$row_stochastic)) {
    findings <- c(findings, "Rows sum to 1 and entries are nonnegative, so it can be interpreted as a transition matrix.")
  }
  if (!is.null(special$graph_like$detected) && isTRUE(special$graph_like$detected)) {
    findings <- c(findings, "Its structure is consistent with an adjacency-style graph matrix.")
  }
  if (!is.null(special$low_rank_structure$detected) && isTRUE(special$low_rank_structure$detected)) {
    findings <- c(findings, "The matrix exhibits low-rank structure, which means latent factors or compression may be useful.")
  }
  if (is.finite(linalg$condition_number) && linalg$condition_number > 1e+06) {
    findings <- c(findings, "The matrix is ill-conditioned, so inverse-based calculations may be numerically unstable.")
  }

  findings
}

interpret_matrix <- function(analysis) {
  meta <- analysis$metadata
  structure <- analysis$structure
  linalg <- analysis$linear_algebra
  stats <- analysis$descriptive_statistics
  special <- analysis$special_cases

  notes <- c()

  if (meta$binary_like) {
    notes <- c(notes, "Because the entries are binary-like, the matrix may encode membership, incidence, adjacency, activation, or presence/absence patterns.")
  } else if (meta$integer_like) {
    notes <- c(notes, "Because the entries are integer-like, the matrix may represent counts, flows, capacities, or event frequencies.")
  } else {
    notes <- c(notes, "Because the entries are continuous-valued, the matrix may represent measurements, weights, intensities, similarities, or coefficients.")
  }

  skewness_value <- unname(stats$overall["skewness"])
  if (is.finite(skewness_value) && skewness_value > 1) {
    notes <- c(notes, "The value distribution is right-skewed, suggesting a concentration of small values with a smaller number of large effects.")
  }
  if (is.finite(skewness_value) && skewness_value < -1) {
    notes <- c(notes, "The value distribution is left-skewed, suggesting many higher values with a tail toward lower values.")
  }
  if (isTRUE(structure$orthogonal_like)) {
    notes <- c(notes, "The matrix is approximately orthogonal, which is typical for rotation, reflection, or numerically stable basis transforms.")
  }
  if (isTRUE(structure$diagonal)) {
    notes <- c(notes, "A diagonal structure means components are acting independently in the current basis.")
  }
  if (isTRUE(linalg$invertible)) {
    notes <- c(notes, "Invertibility means the transformation preserves enough information to be reversed numerically.")
  } else if (meta$is_square) {
    notes <- c(notes, "Non-invertibility means at least one direction in the input space collapses or is redundant.")
  }
  if (!is.null(special$graph_like$detected) && isTRUE(special$graph_like$detected)) {
    notes <- c(notes, sprintf("From a graph perspective, the estimated number of connected components is %s.", format_num(special$graph_like$estimated_connected_components)))
  }

  c(notes, interpret_eigenvalues(analysis), dynamics_summary_lines(analysis))
}

suggest_usages <- function(analysis) {
  structure <- analysis$structure
  linalg <- analysis$linear_algebra
  meta <- analysis$metadata
  special <- analysis$special_cases

  usages <- c(
    "Use the singular values to decide whether dimensionality reduction or matrix compression is appropriate.",
    "Use row and column summaries to identify outlier entities, features, or unstable regions of the matrix."
  )

  if (isTRUE(structure$symmetric)) {
    usages <- c(usages, "Treat the matrix as a similarity, covariance, or relationship matrix for spectral methods or clustering.")
  }
  if (isTRUE(analysis$eigen_analysis$positive_semidefinite)) {
    usages <- c(usages, "Use it directly in optimization, Gaussian-style modeling, kernel methods, or covariance-driven simulations.")
  }
  if (!is.null(special$graph_like$detected) && isTRUE(special$graph_like$detected)) {
    usages <- c(usages, "Use graph analytics such as centrality, community detection, or diffusion analysis on the adjacency interpretation.")
  }
  if (isTRUE(structure$row_stochastic)) {
    usages <- c(usages, "Use it as a Markov transition model for state evolution, steady-state analysis, or random-walk simulation.")
  }
  if (!is.null(special$low_rank_structure$detected) && isTRUE(special$low_rank_structure$detected)) {
    usages <- c(usages, "Use low-rank approximations for denoising, latent-factor modeling, recommendation, or compression.")
  }
  if (meta$zero_fraction > 0.5) {
    usages <- c(usages, "Use sparse-storage strategies and sparsity-aware algorithms if the matrix becomes large.")
  }
  if (is.finite(linalg$condition_number) && linalg$condition_number > 1e+06) {
    usages <- c(usages, "Prefer regularization, pseudoinverses, or SVD-based solvers instead of direct inversion.")
  }

  unique(c(usages, suggest_eigenvalue_usages(analysis), suggest_dynamics_usages(analysis)))
}

generate_interpretation <- function(analysis) {
  meta <- analysis$metadata
  stats <- analysis$descriptive_statistics
  linalg <- analysis$linear_algebra
  special <- analysis$special_cases

  lines <- c(
    "Matrix Analysis Report",
    "======================",
    "",
    sprintf("Dimensions: %d x %d", meta$n_rows, meta$n_cols),
    sprintf("Elements: %d", meta$element_count),
    sprintf("Square matrix: %s", yes_no(meta$is_square)),
    sprintf("Binary-like: %s", yes_no(meta$binary_like)),
    sprintf("Integer-like: %s", yes_no(meta$integer_like)),
    sprintf("Zero fraction: %s", format_num(meta$zero_fraction)),
    sprintf("Value range: [%s, %s]", format_num(meta$range[1]), format_num(meta$range[2])),
    ""
  )

  lines <- c(lines, "High-level findings", "-------------------", summarize_findings(analysis), "")
  lines <- c(lines, "Interpretation", "--------------", interpret_matrix(analysis), "")
  lines <- c(lines, "Potential usages", "----------------", suggest_usages(analysis), "")
  lines <- c(lines, "Core metrics", "------------")
  lines <- c(
    lines,
    sprintf("Overall mean: %s", format_num(stats$overall["mean"])),
    sprintf("Overall standard deviation: %s", format_num(stats$overall["sd"])),
    sprintf("Rank: %s", format_num(linalg$rank)),
    sprintf("Effective rank: %s", format_num(linalg$effective_rank)),
    sprintf("Condition number: %s", format_num(linalg$condition_number)),
    sprintf("Frobenius norm: %s", format_num(linalg$frobenius_norm))
  )

  if (!is.null(linalg$trace)) {
    lines <- c(lines, sprintf("Trace: %s", format_num(linalg$trace)))
  }
  if (!is.null(linalg$determinant_modulus)) {
    lines <- c(lines, sprintf("Determinant: %s", format_num(linalg$determinant_modulus)))
  }
  if (!is.null(analysis$eigen_analysis$spectral_radius) && !is.na(analysis$eigen_analysis$spectral_radius)) {
    lines <- c(lines, sprintf("Spectral radius: %s", format_num(analysis$eigen_analysis$spectral_radius)))
  }
  if (!is.null(special$markov_like$steady_state)) {
    lines <- c(lines, "", "Steady-state distribution", "-------------------------")
    names_vec <- names(special$markov_like$steady_state)
    steady_lines <- paste0(
      if (is.null(names_vec)) seq_along(special$markov_like$steady_state) else names_vec,
      ": ",
      vapply(special$markov_like$steady_state, format_num, character(1))
    )
    lines <- c(lines, steady_lines)
  }

  lines
}

generate_analysis_dendrogram <- function(analysis, include_spans = FALSE, include_spaces = FALSE) {
  meta <- analysis$metadata
  structure <- analysis$structure
  linalg <- analysis$linear_algebra
  special <- analysis$special_cases
  stats <- analysis$descriptive_statistics
  eig <- analysis$eigen_analysis

  sparse_hit <- isTRUE(meta$zero_fraction > 0.5)
  skew_right_hit <- is.finite(unname(stats$overall["skewness"])) && unname(stats$overall["skewness"]) > 1
  skew_left_hit <- is.finite(unname(stats$overall["skewness"])) && unname(stats$overall["skewness"]) < -1
  ill_conditioned_hit <- is.finite(linalg$condition_number) && linalg$condition_number > 1e+06
  graph_hit <- isTRUE(null_to_na(special$graph_like$detected))
  markov_hit <- isTRUE(null_to_na(special$markov_like$detected))
  low_rank_hit <- isTRUE(null_to_na(special$low_rank_structure$detected))

  c(
    "Matrix Analysis Dendrogram",
    "==========================",
    "",
    "ROOT: matrix input",
    sprintf("|- metadata scan %s", tree_status(TRUE)),
    sprintf("|  |- dimensions (%d x %d)", meta$n_rows, meta$n_cols),
    sprintf("|  |- element count (%d)", meta$element_count),
    sprintf("|  |- finite / missing / zero fractions (%s finite, %s zero)", format_num(meta$finite_fraction), format_num(meta$zero_fraction)),
    sprintf("|  |- value typing -> binary-like %s / integer-like %s", tree_status(meta$binary_like), tree_status(meta$integer_like)),
    sprintf("|  `- value range [%s, %s]", format_num(meta$range[1]), format_num(meta$range[2])),
    sprintf("|- descriptive statistics %s", tree_status(TRUE)),
    "|  |- overall distribution moments",
    "|  |- row-wise summaries",
    "|  `- column-wise summaries",
    sprintf("|- structural detection %s", tree_status(TRUE)),
    sprintf("|  |- square matrix %s", tree_status(meta$is_square)),
    sprintf("|  |- symmetry %s", tree_status(structure$symmetric, available = meta$is_square)),
    sprintf("|  |- skew-symmetry %s", tree_status(structure$skew_symmetric, available = meta$is_square)),
    sprintf("|  |- diagonal %s", tree_status(structure$diagonal, available = meta$is_square)),
    sprintf("|  |- upper triangular %s", tree_status(structure$upper_triangular, available = meta$is_square)),
    sprintf("|  |- lower triangular %s", tree_status(structure$lower_triangular, available = meta$is_square)),
    sprintf("|  |- orthogonal-like %s", tree_status(structure$orthogonal_like, available = meta$is_square)),
    sprintf("|  |- row-stochastic %s", tree_status(structure$row_stochastic, available = meta$is_square)),
    sprintf("|  `- column-stochastic %s", tree_status(structure$column_stochastic, available = meta$is_square)),
    sprintf("|- linear algebra %s", tree_status(TRUE)),
    "|  |- QR / numerical rank",
    "|  |- norms (L1, L2/Frobenius, infinity)",
    "|  |- singular value decomposition",
    sprintf("|  |- low-rank signature %s", tree_status(low_rank_hit)),
    sprintf("|  |- condition number %s", tree_status(ill_conditioned_hit)),
    sprintf("|  |- trace %s", tree_status(!is.null(linalg$trace), available = meta$is_square)),
    sprintf("|  `- determinant %s", tree_status(!is.null(linalg$determinant_modulus), available = meta$is_square)),
    sprintf("|- eigenvalue analysis %s", tree_status(isTRUE(eig$available), available = meta$is_square)),
    sprintf("|  |- eigen spectrum %s", tree_status(!is.null(eig$eigenvalues), available = meta$is_square)),
    sprintf("|  |- spectral radius %s", tree_status(is.finite(eig$spectral_radius), available = meta$is_square)),
    sprintf("|  |- spectral gap %s", tree_status(is.finite(eig$spectral_gap_modulus), available = meta$is_square)),
    sprintf("|  |- all-real spectrum %s", tree_status(eig$all_real, available = meta$is_square)),
    sprintf("|  |- positive semidefinite %s", tree_status(eig$positive_semidefinite, available = meta$is_square)),
    sprintf("|  |- negative semidefinite %s", tree_status(eig$negative_semidefinite, available = meta$is_square)),
    sprintf("|  |- oscillatory modes %s", tree_status(isTRUE(null_to_na(special$eigenvalue_flags$oscillatory)), available = meta$is_square)),
    sprintf("|  `- unstable modes %s", tree_status(isTRUE(null_to_na(special$eigenvalue_flags$unstable_discrete)) || isTRUE(null_to_na(special$eigenvalue_flags$unstable_continuous)), available = meta$is_square)),
    sprintf("|- pattern analysis %s", tree_status(TRUE)),
    "|  |- row correlations",
    "|  |- column correlations",
    "|  |- hierarchical row ordering",
    "|  |- hierarchical column ordering",
    "|  `- duplicated row / column checks",
    sprintf("|- special-case detectors %s", tree_status(TRUE)),
    sprintf("|  |- graph-like interpretation %s", tree_status(graph_hit, available = meta$is_square)),
    sprintf("|  |- Markov / transition interpretation %s", tree_status(markov_hit, available = meta$is_square)),
    sprintf("|  `- latent low-rank interpretation %s", tree_status(low_rank_hit)),
    sprintf("|- interpretation flow %s", tree_status(TRUE)),
    sprintf("|  |- value semantics -> binary branch %s", tree_status(meta$binary_like)),
    sprintf("|  |- value semantics -> integer/count branch %s", tree_status(!meta$binary_like && meta$integer_like)),
    sprintf("|  |- value semantics -> continuous branch %s", tree_status(!meta$binary_like && !meta$integer_like)),
    sprintf("|  |- distribution -> right-skew interpretation %s", tree_status(skew_right_hit)),
    sprintf("|  |- distribution -> left-skew interpretation %s", tree_status(skew_left_hit)),
    sprintf("|  |- structure -> diagonal independence interpretation %s", tree_status(structure$diagonal, available = meta$is_square)),
    sprintf("|  |- structure -> orthogonal transform interpretation %s", tree_status(structure$orthogonal_like, available = meta$is_square)),
    sprintf("|  |- invertibility / redundancy interpretation %s", tree_status(meta$is_square, available = meta$is_square)),
    sprintf("|  |- graph connectivity interpretation %s", tree_status(graph_hit, available = meta$is_square)),
    sprintf("|  `- eigenvalue-specific interpretation %s", tree_status(isTRUE(eig$available), available = meta$is_square)),
    sprintf("|- usage suggestion flow %s", tree_status(TRUE)),
    "|  |- universal -> SVD / compression guidance",
    "|  |- universal -> row / column outlier guidance",
    sprintf("|  |- sparse-matrix guidance %s", tree_status(sparse_hit)),
    sprintf("|  |- similarity / covariance guidance %s", tree_status(structure$symmetric, available = meta$is_square)),
    sprintf("|  |- PSD / kernel guidance %s", tree_status(eig$positive_semidefinite, available = meta$is_square)),
    sprintf("|  |- graph analytics guidance %s", tree_status(graph_hit, available = meta$is_square)),
    sprintf("|  |- Markov simulation guidance %s", tree_status(markov_hit, available = meta$is_square)),
    sprintf("|  |- low-rank compression guidance %s", tree_status(low_rank_hit)),
    sprintf("|  |- eigenmode / stability guidance %s", tree_status(isTRUE(eig$available), available = meta$is_square)),
    sprintf("|  |- dynamical trajectory guidance %s", tree_status(isTRUE(analysis$dynamics$available), available = meta$is_square)),
    sprintf("|  `- regularization / pseudoinverse guidance %s", tree_status(ill_conditioned_hit)),
    sprintf("|- recursive expansion modes %s", tree_status(include_spans || include_spaces)),
    sprintf("|  |- contiguous span brute-force mode %s", tree_status(include_spans)),
    "|  |  `- runs the full analysis tree on every contiguous submatrix",
    sprintf("|  `- reordered space mode %s", tree_status(include_spaces)),
    "|     |- original space",
    "|     |- hierarchical row ordering",
    "|     |- hierarchical column ordering",
    "|     |- hierarchical row+column ordering",
    "|     |- SVD row ordering",
    "|     |- SVD column ordering",
    "|     |- SVD row+column ordering",
    "|     `- symmetric spectral ordering when eligible",
    "`- outputs",
    "   |- analysis_summary.txt",
    "   |- analysis_dendrogram.txt",
    "   |- eigenvalue_interpretation.txt",
    "   |- dynamics_interpretation.txt",
    "   |- analysis_results.rds",
    "   |- row_summary.csv / column_summary.csv",
    "   |- singular_values.csv / eigenvalues.csv / eigenvalue_metrics.csv",
    "   |- dynamics_summary.csv / trajectory_series.csv / mode_projection.csv",
    "   |- span_* artifacts when span mode is enabled",
    "   `- space_* artifacts when space mode is enabled"
  )
}

generate_span_overview <- function(span_analysis) {
  summary <- span_analysis$summary
  finite_condition <- summary[is.finite(summary$condition_number), , drop = FALSE]
  top_condition_lines <- if (nrow(finite_condition)) {
    head(
      apply(
        finite_condition[order(-finite_condition$condition_number), c("span_id", "condition_number", "n_rows", "n_cols")],
        1,
        function(row) sprintf("%s | condition=%s | shape=%sx%s", row[["span_id"]], format_num(as.numeric(row[["condition_number"]])), row[["n_rows"]], row[["n_cols"]])
      ),
      10
    )
  } else {
    "No finite condition numbers were available."
  }

  c(
    "Span Analysis Overview",
    "======================",
    "",
    sprintf("Source dimensions: %d x %d", span_analysis$source_dimensions[1], span_analysis$source_dimensions[2]),
    sprintf("Total contiguous spans analyzed: %d", span_analysis$total_spans),
    sprintf("Symmetric spans: %d", sum(summary$symmetric, na.rm = TRUE)),
    sprintf("Diagonal spans: %d", sum(summary$diagonal, na.rm = TRUE)),
    sprintf("Positive semidefinite spans: %d", sum(summary$positive_semidefinite, na.rm = TRUE)),
    sprintf("Row-stochastic spans: %d", sum(summary$row_stochastic, na.rm = TRUE)),
    sprintf("Graph-like spans: %d", sum(summary$graph_like, na.rm = TRUE)),
    sprintf("Low-rank spans: %d", sum(summary$low_rank, na.rm = TRUE)),
    sprintf("Infinite condition-number spans: %d", sum(is.infinite(summary$condition_number), na.rm = TRUE)),
    "",
    "Highest-condition spans",
    "-----------------------",
    paste(top_condition_lines, collapse = "\n")
  )
}

generate_space_overview <- function(space_analysis) {
  summary <- space_analysis$summary
  finite_condition <- summary[is.finite(summary$condition_number), , drop = FALSE]
  top_condition_lines <- if (nrow(finite_condition)) {
    head(
      apply(
        finite_condition[order(-finite_condition$condition_number), c("space_id", "condition_number", "method")],
        1,
        function(row) sprintf("%s | condition=%s | method=%s", row[["space_id"]], format_num(as.numeric(row[["condition_number"]])), row[["method"]])
      ),
      10
    )
  } else {
    "No finite condition numbers were available."
  }

  c(
    "Space Analysis Overview",
    "=======================",
    "",
    sprintf("Source dimensions: %d x %d", space_analysis$source_dimensions[1], space_analysis$source_dimensions[2]),
    sprintf("Total analyzed spaces: %d", space_analysis$total_spaces),
    sprintf("Symmetric spaces: %d", sum(summary$symmetric, na.rm = TRUE)),
    sprintf("Diagonal spaces: %d", sum(summary$diagonal, na.rm = TRUE)),
    sprintf("Positive semidefinite spaces: %d", sum(summary$positive_semidefinite, na.rm = TRUE)),
    sprintf("Row-stochastic spaces: %d", sum(summary$row_stochastic, na.rm = TRUE)),
    sprintf("Graph-like spaces: %d", sum(summary$graph_like, na.rm = TRUE)),
    sprintf("Low-rank spaces: %d", sum(summary$low_rank, na.rm = TRUE)),
    "",
    "Highest-condition spaces",
    "------------------------",
    paste(top_condition_lines, collapse = "\n")
  )
}
