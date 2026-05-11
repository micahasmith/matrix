source("scripts/common.R")

main <- function() {
  args <- parse_common_args(commandArgs(trailingOnly = TRUE))
  if (identical(args$output, "outputs/latest")) {
    args$output <- "outputs/dumps_latest"
  }

  mat <- load_input_matrix(args$input)
  analysis <- analyze_matrix(mat)

  write_run_manifest(
    args$output,
    list(
      input = if (is.null(args$input)) "generated_example_matrix" else args$input,
      output = args$output,
      all_spans = args$all_spans,
      all_spaces = args$all_spaces,
      max_spans = args$max_spans
    )
  )
  write_analysis_dumps(analysis, args$output)

  span_analysis <- NULL
  if (isTRUE(args$all_spans)) {
    span_analysis <- analyze_matrix_spans(mat, max_spans = args$max_spans)
    write_span_analysis_dumps(span_analysis, args$output)
  }

  space_analysis <- NULL
  if (isTRUE(args$all_spaces)) {
    space_analysis <- analyze_matrix_spaces(
      mat,
      include_spans = args$all_spans,
      max_spans = args$max_spans
    )
    write_space_analysis_dumps(space_analysis, args$output, include_spans = args$all_spans)
  }

  cat(sprintf("Dump production completed at %s\n", args$output))
  cat("Artifacts written: analysis_results.rds")
  if (isTRUE(args$all_spans)) {
    cat(", span_analysis_results.rds")
  }
  if (isTRUE(args$all_spaces)) {
    cat(", space_analysis_results.rds")
  }
  cat(", run_manifest.rds\n")
}

main()
