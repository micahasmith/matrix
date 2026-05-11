safe_numeric_matrix <- function(x) {
  if (is.data.frame(x)) {
    x <- as.matrix(x)
  }

  if (!is.matrix(x)) {
    stop("Input must be a matrix or data frame.")
  }

  suppressWarnings(storage.mode(x) <- "double")

  if (!is.numeric(x)) {
    stop("Input matrix must be numeric.")
  }

  x
}

safe_name_vector <- function(x, prefix, n) {
  if (is.null(x) || length(x) != n || anyNA(x) || any(x == "")) {
    paste0(prefix, seq_len(n))
  } else {
    as.character(x)
  }
}

null_to_na <- function(x) {
  if (is.null(x)) {
    NA
  } else {
    x
  }
}

safe_cor <- function(x) {
  if (nrow(x) < 2 || ncol(x) < 2) {
    return(NULL)
  }

  out <- tryCatch(suppressWarnings(cor(t(x), use = "pairwise.complete.obs")), error = function(e) NULL)
  out
}

safe_cor_cols <- function(x) {
  if (nrow(x) < 2 || ncol(x) < 2) {
    return(NULL)
  }

  out <- tryCatch(suppressWarnings(cor(x, use = "pairwise.complete.obs")), error = function(e) NULL)
  out
}

safe_hclust_order <- function(x, margin = 1L) {
  target <- if (margin == 1L) x else t(x)
  if (nrow(target) < 2) {
    return(NULL)
  }

  d <- tryCatch(dist(target), error = function(e) NULL)
  if (is.null(d)) {
    return(NULL)
  }

  hc <- tryCatch(hclust(d), error = function(e) NULL)
  if (is.null(hc)) {
    return(NULL)
  }

  hc$order
}

safe_order_rank <- function(x) {
  if (is.null(x) || !length(x)) {
    return(NULL)
  }

  order(x, na.last = TRUE)
}

skewness_base <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 3) {
    return(NA_real_)
  }

  m <- mean(x)
  s <- sd(x)
  if (is.na(s) || s == 0) {
    return(0)
  }

  mean(((x - m) / s) ^ 3)
}

kurtosis_base <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 4) {
    return(NA_real_)
  }

  m <- mean(x)
  s <- sd(x)
  if (is.na(s) || s == 0) {
    return(0)
  }

  mean(((x - m) / s) ^ 4) - 3
}

vector_summary <- function(x) {
  x_finite <- x[is.finite(x)]
  zeros <- sum(x == 0, na.rm = TRUE)
  positives <- sum(x > 0, na.rm = TRUE)
  negatives <- sum(x < 0, na.rm = TRUE)

  c(
    count = length(x),
    finite_count = length(x_finite),
    missing_count = sum(is.na(x)),
    mean = if (length(x_finite)) mean(x_finite) else NA_real_,
    median = if (length(x_finite)) median(x_finite) else NA_real_,
    sd = if (length(x_finite) > 1) sd(x_finite) else NA_real_,
    variance = if (length(x_finite) > 1) var(x_finite) else NA_real_,
    min = if (length(x_finite)) min(x_finite) else NA_real_,
    q25 = if (length(x_finite)) unname(quantile(x_finite, 0.25)) else NA_real_,
    q75 = if (length(x_finite)) unname(quantile(x_finite, 0.75)) else NA_real_,
    max = if (length(x_finite)) max(x_finite) else NA_real_,
    iqr = if (length(x_finite)) IQR(x_finite) else NA_real_,
    skewness = skewness_base(x_finite),
    excess_kurtosis = kurtosis_base(x_finite),
    l1_norm = sum(abs(x_finite)),
    l2_norm = sqrt(sum(x_finite ^ 2)),
    zero_count = zeros,
    positive_count = positives,
    negative_count = negatives
  )
}

is_binary_like <- function(x, tol = 1e-08) {
  x <- x[is.finite(x)]
  if (!length(x)) {
    return(FALSE)
  }
  all(abs(x - round(x)) <= tol) && all(x %in% c(0, 1))
}

is_integer_like <- function(x, tol = 1e-08) {
  x <- x[is.finite(x)]
  if (!length(x)) {
    return(FALSE)
  }
  all(abs(x - round(x)) <= tol)
}

approx_equal_matrix <- function(a, b, tol = 1e-08) {
  isTRUE(all.equal(a, b, tolerance = tol, check.attributes = FALSE))
}

safe_eigen <- function(x, symmetric = FALSE) {
  tryCatch(eigen(x, symmetric = symmetric), error = function(e) NULL)
}

safe_svd <- function(x) {
  tryCatch(svd(x), error = function(e) NULL)
}

safe_chol <- function(x) {
  tryCatch(chol(x), error = function(e) NULL)
}

safe_determinant <- function(x) {
  tryCatch(determinant(x, logarithm = TRUE), error = function(e) NULL)
}

format_num <- function(x, digits = 4) {
  if (length(x) == 0 || is.null(x) || anyNA(x)) {
    return("NA")
  }
  formatC(x, digits = digits, format = "fg", flag = "#")
}

collapse_index <- function(x) {
  paste(x, collapse = ",")
}
