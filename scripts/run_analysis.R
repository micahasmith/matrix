source("scripts/common.R")

main <- function() {
  args <- parse_common_args(commandArgs(trailingOnly = TRUE))
  mat <- load_input_matrix(args$input)

  analysis <- analyze_matrix(mat)
  write_analysis_outputs(
    analysis,
    args$output,
    include_spans = args$all_spans,
    include_spaces = args$all_spaces
  )
  span_analysis <- NULL
  space_analysis <- NULL

  if (isTRUE(args$all_spans)) {
    span_analysis <- analyze_matrix_spans(mat, max_spans = args$max_spans)
    write_span_analysis_outputs(span_analysis, args$output)
  }

  if (isTRUE(args$all_spaces)) {
    space_analysis <- analyze_matrix_spaces(
      mat,
      include_spans = args$all_spans,
      max_spans = args$max_spans
    )
    write_space_analysis_outputs(space_analysis, args$output, include_spans = args$all_spans)
  }

  cat(paste(generate_interpretation(analysis), collapse = "\n"))
  cat("\n")

  if (isTRUE(args$all_spans)) {
    cat("\n")
    cat(sprintf(
      "Span analysis completed for %d contiguous submatrices.\n",
      (nrow(mat) * (nrow(mat) + 1L) / 2L) * (ncol(mat) * (ncol(mat) + 1L) / 2L)
    ))
  }

  if (isTRUE(args$all_spaces)) {
    cat(sprintf(
      "Space analysis completed for %d reordered matrix spaces.\n",
      space_analysis$total_spaces
    ))
  }
}

main()
