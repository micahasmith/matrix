analyze_linear_algebra <- function(mat, tol = 1e-08) {
  sv <- safe_svd(mat)
  singular_values <- if (!is.null(sv)) sv$d else numeric(0)
  matrix_rank <- if (length(singular_values)) sum(singular_values > tol) else qr(mat)$rank
  effective_rank <- if (length(singular_values)) {
    total_sv <- sum(singular_values)
    if (total_sv <= tol) {
      0
    } else {
      probs <- singular_values / total_sv
      entropy <- -sum(probs[probs > 0] * log(probs[probs > 0]))
      exp(entropy)
    }
  } else {
    NA_real_
  }

  out <- list(
    rank = matrix_rank,
    full_row_rank = matrix_rank == nrow(mat),
    full_column_rank = matrix_rank == ncol(mat),
    frobenius_norm = sqrt(sum(mat ^ 2, na.rm = TRUE)),
    one_norm = norm(mat, type = "O"),
    infinity_norm = norm(mat, type = "I"),
    singular_values = singular_values,
    condition_number = if (length(singular_values) && min(singular_values) > tol) {
      max(singular_values) / min(singular_values)
    } else {
      Inf
    },
    numerical_nullity = min(dim(mat)) - matrix_rank,
    effective_rank = effective_rank,
    low_rank_energy_90 = if (length(singular_values)) {
      energy_total <- sum(singular_values ^ 2)
      if (energy_total <= tol) {
        0L
      } else {
        cumulative <- cumsum(singular_values ^ 2) / energy_total
        which(cumulative >= 0.90)[1]
      }
    } else {
      NA_integer_
    }
  )

  if (nrow(mat) == ncol(mat)) {
    det_obj <- safe_determinant(mat)

    out$trace <- sum(diag(mat))
    out$determinant_modulus <- if (!is.null(det_obj)) {
      as.numeric(det_obj$sign) * exp(as.numeric(det_obj$modulus))
    } else {
      NA_real_
    }
    out$invertible <- matrix_rank == nrow(mat)
    out$cholesky_available <- !is.null(safe_chol(mat))
  }

  out
}
