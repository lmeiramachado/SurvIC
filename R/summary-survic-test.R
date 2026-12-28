summary.survic_test <- function(object, ...) {
  .turnbull_summary_dots(...)
  result <- unclass(object)[c("call", "method", "calibration", "statistic", "p.value",
                             "status", "groups", "exceedances", "permutations", "monte_carlo")]
  result$formula <- attr(object, "formula", exact = TRUE)
  result$n <- sum(object$groups$n)
  result$n_groups <- nrow(object$groups)
  cert <- object$certification
  result$certification <- cert[setdiff(names(cert), c("mass", "scores"))]
  result$fit_converged <- object$fit$converged
  if (isFALSE(result$fit_converged)) {
    attr(result, "em_limit") <- object$fit$diagnostics$maxit
  }
  class(result) <- "summary_survic_test"
  .survic_attach_cases(result, attr(object, "analysis_sample", exact = TRUE))
}

print.survic_test <- function(x, digits = 5L, ...) {
  print(summary(x), digits = digits, ...)
  invisible(x)
}

print.summary_survic_test <- function(x, digits = 5L, ...) {
  .turnbull_summary_dots(...)
  if (!.turnbull_em_real_vector(digits) || length(digits) != 1L ||
      !digits %in% seq_len(22L)) {
    stop("`digits` must be an integer-valued scalar between 1 and 22.", call. = FALSE)
  }
  number <- function(z) .survic_number(z, digits)
  cat(x$method, "\n", sep = "")
  cat("Formula: ", x$formula, "\n", sep = "")
  cat("Observations: ", x$n, "   Groups: ", x$n_groups, "\n", sep = "")
  .survic_print_cases(x)
  cat("Statistic: ", if (is.na(x$statistic)) "unavailable" else number(x$statistic), "\n", sep = "")
  calibration <- switch(x$calibration, permutation = "Monte Carlo permutation",
                        exact = "permutation enumeration", x$calibration)
  cat("Calibration: ", calibration, "\n", sep = "")
  if (x$permutations > 0) cat("Permutations: ", x$permutations, "\n", sep = "")
  .survic_test_print_p(x, number, digits)
  if (identical(x$status, "no_contrast")) cat("No contrast among the observation scores.\n")
  if (isFALSE(x$fit_converged)) {
    .survic_test_print_em_limit("Pooled Turnbull fit",
      attr(x, "em_limit", exact = TRUE), point = !is.na(x$p.value),
      bounds = identical(x$certification$status, "certified_bounds"),
      retry = identical(x$status, "fit_not_converged"), caller = "survic_test")
  }
  if (identical(x$status, "numerical_unresolved")) cat("Test statistic is numerically unresolved.\n")
  if (identical(x$status, "certification_unavailable")) {
    cat("Certification unavailable (", x$certification$reason, ").\n", sep = "")
  }

  groups <- x$groups[c("group", "n")]
  names(groups) <- c("Group", "n")
  if ("score_sum" %in% names(x$groups) && any(!is.na(x$groups$score_sum))) {
    groups[["Score sum"]] <- x$groups$score_sum
  }
  cat("\n")
  print(.survic_display_table(groups, digits), row.names = FALSE, right = TRUE)
  invisible(x)
}

.survic_test_print_em_limit <- function(label, limit, point, bounds, retry, caller) {
  limit_text <- if (length(limit) && !is.na(limit)) {
    paste0(" (maxit = ", format(limit, scientific = FALSE, trim = TRUE), ")")
  } else ""
  availability <- if (point) {
    "A p-value remains available."
  } else if (bounds) {
    "Certified p-value bounds remain available."
  } else "No p-value is available."
  cat(label, " did not meet the EM stopping criterion", limit_text,
      ". ", availability, "\n", sep = "")
  if (retry && !point && !bounds) {
    cat("Increase `maxit` in `", caller, "()` to allow more EM updates.\n", sep = "")
  }
}

.survic_test_print_p <- function(x, number, digits) {
  cert <- x$certification
  if (identical(cert$status, "certified_bounds")) {
    cat("p-value: unavailable as a point estimate\n")
    if (!is.null(cert$n_total)) {
      lower <- cert$n_more_extreme + cert$n_equal
      cat("Certified p-value bounds: [", lower, "/", cert$n_total, ", ",
          lower + cert$n_unresolved, "/", cert$n_total, "]\n", sep = "")
    } else {
      bounds <- .survic_bound_display(cert$p.lower, cert$p.upper, digits)
      cat("Certified p-value bounds (rounded for display): [",
          bounds$lower, ", ", bounds$upper, "]\n", sep = "")
    }
    return(invisible(NULL))
  }
  if (is.na(x$p.value)) {
    cat("p-value: unavailable\n")
    return(invisible(NULL))
  }
  mc <- x$monte_carlo
  status <- if (identical(cert$status, "certified")) {
    "certified exact"
  } else if (!is.null(mc)) {
    "Monte Carlo approximation"
  } else if (identical(x$status, "no_contrast")) {
    "no contrast"
  } else {
    "uncertified approximation"
  }
  cat("p-value: ", number(x$p.value), " (", status, ")\n", sep = "")
  if (!is.null(mc)) {
    bounds <- .survic_bound_display(mc$conf.int[1L], mc$conf.int[2L], digits)
    cat(number(100 * mc$confidence_level), "% Monte Carlo interval: [",
        bounds$lower, ", ", bounds$upper, "]\n", sep = "")
  }
  invisible(NULL)
}
