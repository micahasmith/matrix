source("scripts/common.R")

main <- function() {
  args <- parse_common_args(commandArgs(trailingOnly = TRUE))
  input_dir <- if (is.null(args$input)) "outputs/dumps_latest" else args$input

  if (!dir.exists(input_dir)) {
    stop(sprintf("Dump directory does not exist: %s", input_dir))
  }

  manifest <- load_run_manifest(input_dir)
  analyze_dump_tree(input_dir, current_is_space = FALSE)

  cat(sprintf("Dump analysis completed for %s\n", input_dir))
  if (!is.null(manifest)) {
    cat(sprintf(
      "Manifest settings: all_spaces=%s, all_spans=%s, max_spans=%s\n",
      manifest$config$all_spaces,
      manifest$config$all_spans,
      manifest$config$max_spans
    ))
  }
}

main()
