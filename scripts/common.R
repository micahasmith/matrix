script_file_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_file_arg)) {
  normalizePath(sub("^--file=", "", script_file_arg[1]))
} else {
  normalizePath("scripts/common.R")
}
project_root <- dirname(dirname(script_path))
setwd(project_root)

source("R/interpretation.R")

parse_common_args <- function(args) {
  out <- list(
    input = NULL,
    output = "outputs/latest",
    all_spans = FALSE,
    all_spaces = FALSE,
    max_spans = 2500L
  )

  for (arg in args) {
    if (startsWith(arg, "--input=")) {
      out$input <- sub("^--input=", "", arg)
    } else if (startsWith(arg, "--output=")) {
      out$output <- sub("^--output=", "", arg)
    } else if (identical(arg, "--all-spans")) {
      out$all_spans <- TRUE
    } else if (identical(arg, "--all-spaces")) {
      out$all_spaces <- TRUE
    } else if (startsWith(arg, "--max-spans=")) {
      out$max_spans <- as.integer(sub("^--max-spans=", "", arg))
    }
  }

  out
}

load_matrix_from_csv <- function(path) {
  raw <- tryCatch(
    read.csv(path, header = FALSE, check.names = FALSE),
    error = function(e) NULL
  )

  mat <- suppressWarnings(if (!is.null(raw)) safe_numeric_matrix(as.matrix(raw)) else NULL)
  if (!is.null(mat) && !anyNA(mat)) {
    return(mat)
  }

  raw_header <- tryCatch(
    read.csv(path, header = TRUE, row.names = 1, check.names = FALSE),
    error = function(e) NULL
  )
  mat_header <- suppressWarnings(if (!is.null(raw_header)) safe_numeric_matrix(as.matrix(raw_header)) else NULL)

  if (!is.null(mat_header) && !anyNA(mat_header)) {
    return(mat_header)
  }

  stop("Could not parse the CSV as a fully numeric matrix.")
}

generate_example_matrix <- function() {
  base <- matrix(
    c(
      4, 1, 0, 2, 1,
      1, 3, 1, 1, 0,
      0, 1, 2, 0, 1,
      2, 1, 0, 5, 2,
      1, 0, 1, 2, 4
    ),
    nrow = 5,
    byrow = TRUE
  )

  rownames(base) <- paste0("state_", seq_len(nrow(base)))
  colnames(base) <- paste0("feature_", seq_len(ncol(base)))
  base
}

load_input_matrix <- function(input) {
  if (is.null(input)) {
    generate_example_matrix()
  } else {
    load_matrix_from_csv(input)
  }
}
