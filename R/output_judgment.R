write_analysis_judgment <- function(analysis, output_dir, include_spans = FALSE, include_spaces = FALSE) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  writeLines(generate_interpretation(analysis), file.path(output_dir, "analysis_summary.txt"))
  writeLines(generate_eigenvalue_interpretation(analysis), file.path(output_dir, "eigenvalue_interpretation.txt"))
  writeLines(generate_dynamics_interpretation(analysis), file.path(output_dir, "dynamics_interpretation.txt"))
  writeLines(
    generate_analysis_dendrogram(
      analysis,
      include_spans = include_spans,
      include_spaces = include_spaces
    ),
    file.path(output_dir, "analysis_dendrogram.txt")
  )
}

write_analysis_outputs <- function(analysis, output_dir, include_spans = FALSE, include_spaces = FALSE) {
  write_analysis_dumps(analysis, output_dir)
  write_analysis_judgment(analysis, output_dir, include_spans = include_spans, include_spaces = include_spaces)
}

write_span_analysis_judgment <- function(span_analysis, output_dir) {
  span_dir <- file.path(output_dir, "spans")
  dir.create(span_dir, recursive = TRUE, showWarnings = FALSE)

  writeLines(generate_span_overview(span_analysis), file.path(output_dir, "span_overview.txt"))
  writeLines(generate_span_eigen_comparison_overview(span_analysis), file.path(output_dir, "span_eigen_comparison.txt"))

  for (span_entry in span_analysis$spans) {
    current_dir <- file.path(span_dir, span_entry$metadata$span_id)
    write_analysis_judgment(span_entry$analysis, current_dir)
  }
}

write_span_analysis_outputs <- function(span_analysis, output_dir) {
  write_span_analysis_dumps(span_analysis, output_dir)
  write_span_analysis_judgment(span_analysis, output_dir)
}

write_space_analysis_judgment <- function(space_analysis, output_dir, include_spans = FALSE) {
  spaces_dir <- file.path(output_dir, "spaces")
  dir.create(spaces_dir, recursive = TRUE, showWarnings = FALSE)

  writeLines(generate_space_overview(space_analysis), file.path(output_dir, "space_overview.txt"))
  writeLines(generate_space_eigen_comparison_overview(space_analysis), file.path(output_dir, "space_eigen_comparison.txt"))

  for (space_entry in space_analysis$spaces) {
    current_dir <- file.path(spaces_dir, space_entry$metadata$space_id)
    write_analysis_judgment(space_entry$analysis, current_dir, include_spans = include_spans, include_spaces = TRUE)

    if (isTRUE(include_spans) && !is.null(space_entry$span_analysis)) {
      write_span_analysis_judgment(space_entry$span_analysis, current_dir)
    }
  }
}

write_space_analysis_outputs <- function(space_analysis, output_dir, include_spans = FALSE) {
  write_space_analysis_dumps(space_analysis, output_dir, include_spans = include_spans)
  write_space_analysis_judgment(space_analysis, output_dir, include_spans = include_spans)
}

write_run_manifest <- function(output_dir, config) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  manifest <- list(
    version = 1L,
    generated_at = as.character(Sys.time()),
    config = config
  )

  saveRDS(manifest, file.path(output_dir, "run_manifest.rds"))
  write.csv(
    data.frame(
      key = names(config),
      value = vapply(config, function(x) paste(x, collapse = ","), character(1)),
      stringsAsFactors = FALSE
    ),
    file.path(output_dir, "run_manifest.csv"),
    row.names = FALSE
  )
}

load_run_manifest <- function(input_dir) {
  manifest_path <- file.path(input_dir, "run_manifest.rds")
  if (!file.exists(manifest_path)) {
    return(NULL)
  }
  readRDS(manifest_path)
}

analyze_dump_tree <- function(root_dir, current_is_space = FALSE) {
  analysis_path <- file.path(root_dir, "analysis_results.rds")
  if (file.exists(analysis_path)) {
    analysis <- readRDS(analysis_path)
    write_analysis_judgment(
      analysis,
      root_dir,
      include_spans = dir.exists(file.path(root_dir, "spans")),
      include_spaces = current_is_space || dir.exists(file.path(root_dir, "spaces"))
    )
  }

  span_path <- file.path(root_dir, "span_analysis_results.rds")
  if (file.exists(span_path)) {
    span_analysis <- readRDS(span_path)
    write_span_analysis_judgment(span_analysis, root_dir)
  }

  space_path <- file.path(root_dir, "space_analysis_results.rds")
  if (file.exists(space_path)) {
    space_analysis <- readRDS(space_path)
    include_spans <- length(space_analysis$spaces) > 0 &&
      dir.exists(file.path(root_dir, "spaces", space_analysis$spaces[[1]]$metadata$space_id, "spans"))
    write_space_analysis_judgment(space_analysis, root_dir, include_spans = include_spans)
  }
}
