write_analysis_dumps <- function(analysis, output_dir) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(analysis, file.path(output_dir, "analysis_results.rds"))

  write.csv(analysis$descriptive_statistics$row_summary, file.path(output_dir, "row_summary.csv"), row.names = TRUE)
  write.csv(analysis$descriptive_statistics$column_summary, file.path(output_dir, "column_summary.csv"), row.names = TRUE)

  sv <- data.frame(index = seq_along(analysis$linear_algebra$singular_values), singular_value = analysis$linear_algebra$singular_values)
  write.csv(sv, file.path(output_dir, "singular_values.csv"), row.names = FALSE)

  if (!is.null(analysis$dynamics) && isTRUE(analysis$dynamics$available)) {
    write.csv(analysis$dynamics$trajectory_summary, file.path(output_dir, "dynamics_summary.csv"), row.names = FALSE)
    write.csv(analysis$dynamics$trajectory_series, file.path(output_dir, "trajectory_series.csv"), row.names = FALSE)
    if (!is.null(analysis$dynamics$mode_projection)) {
      write.csv(analysis$dynamics$mode_projection, file.path(output_dir, "mode_projection.csv"), row.names = FALSE)
    }
  }

  eig_detail <- eigenvalue_detail_frame(analysis)
  if (!is.null(eig_detail)) {
    write.csv(eig_detail, file.path(output_dir, "eigenvalues.csv"), row.names = FALSE)
    write.csv(eigenvalue_metrics_frame(analysis), file.path(output_dir, "eigenvalue_metrics.csv"), row.names = FALSE)
    mode_df <- eigenvalue_mode_frame(analysis)
    if (!is.null(mode_df)) {
      write.csv(mode_df, file.path(output_dir, "eigenvector_modes.csv"), row.names = FALSE)
    }
    degeneracy_df <- eigenvalue_degeneracy_frame(analysis)
    if (!is.null(degeneracy_df)) {
      write.csv(degeneracy_df, file.path(output_dir, "eigenvalue_degeneracy.csv"), row.names = FALSE)
    }
    sweep_df <- eigenvalue_degeneracy_sweep_frame(analysis)
    if (!is.null(sweep_df)) {
      write.csv(sweep_df, file.path(output_dir, "eigenvalue_degeneracy_sweep.csv"), row.names = FALSE)
    }
  }
}

write_span_analysis_dumps <- function(span_analysis, output_dir) {
  span_dir <- file.path(output_dir, "spans")
  dir.create(span_dir, recursive = TRUE, showWarnings = FALSE)

  saveRDS(span_analysis, file.path(output_dir, "span_analysis_results.rds"))
  write.csv(span_analysis$summary, file.path(output_dir, "span_summary.csv"), row.names = FALSE)
  if (!is.null(span_analysis$eigen_comparison)) {
    write.csv(span_analysis$eigen_comparison, file.path(output_dir, "span_eigen_comparison.csv"), row.names = FALSE)
  }

  for (span_entry in span_analysis$spans) {
    current_dir <- file.path(span_dir, span_entry$metadata$span_id)
    write_analysis_dumps(span_entry$analysis, current_dir)
    write.csv(span_entry$submatrix, file.path(current_dir, "submatrix.csv"), row.names = TRUE)
  }
}

write_space_analysis_dumps <- function(space_analysis, output_dir, include_spans = FALSE) {
  spaces_dir <- file.path(output_dir, "spaces")
  dir.create(spaces_dir, recursive = TRUE, showWarnings = FALSE)

  write.csv(space_analysis$summary, file.path(output_dir, "space_summary.csv"), row.names = FALSE)
  saveRDS(space_analysis, file.path(output_dir, "space_analysis_results.rds"))
  if (!is.null(space_analysis$eigen_comparison)) {
    write.csv(space_analysis$eigen_comparison, file.path(output_dir, "space_eigen_comparison.csv"), row.names = FALSE)
  }

  for (space_entry in space_analysis$spaces) {
    current_dir <- file.path(spaces_dir, space_entry$metadata$space_id)
    dir.create(current_dir, recursive = TRUE, showWarnings = FALSE)

    write.csv(space_entry$matrix, file.path(current_dir, "matrix.csv"), row.names = TRUE)
    write.csv(
      data.frame(
        axis = c("rows", "columns"),
        index = c(collapse_index(space_entry$metadata$row_index), collapse_index(space_entry$metadata$col_index)),
        names = c(paste(rownames(space_entry$matrix), collapse = "|"), paste(colnames(space_entry$matrix), collapse = "|")),
        stringsAsFactors = FALSE
      ),
      file.path(current_dir, "permutation.csv"),
      row.names = FALSE
    )
    write_analysis_dumps(space_entry$analysis, current_dir)

    if (isTRUE(include_spans) && !is.null(space_entry$span_analysis)) {
      write_span_analysis_dumps(space_entry$span_analysis, current_dir)
    }
  }
}
