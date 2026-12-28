.survic_imputation_counts <- function(outcomes) {
  failed <- .survic_imputation_failed(outcomes)
  c(observations = nrow(outcomes), imputed = sum(outcomes$imputed),
    exact = sum(outcomes$censoring %in% "exact"), right_censored = sum(outcomes$status %in% 0L),
    bounds = sum(outcomes$diagnosis == "conditional_bounds"),
    failures = sum(failed))
}

.survic_imputation_failed <- function(outcomes) {
  !outcomes$imputed & (outcomes$diagnosis == "missing_response" |
    (outcomes$status %in% 1L & !outcomes$censoring %in% "exact" &
       outcomes$diagnosis != "conditional_bounds"))
}

.survic_print_imputation <- function(x, counts, diagnostics, details) {
  cat(if (identical(x$representation, "bounds")) "Single imputation identification bounds\n" else
    "Single imputation\n")
  cat("Method:", x$method, "\n")
  if (!is.null(x$representation)) cat("Representation:", x$representation, "\n")
  if (!is.null(x$rule)) cat("Rule:", x$rule, "\n")
  cat("Observations:", counts[["observations"]], "\n")
  sample <- attr(x, "imputation_sample", exact = TRUE)
  if (!is.null(sample)) {
    if (length(sample$training_exclusions) || length(sample$training_rows)) {
      cat("Number of observations used for fitting:", length(sample$training_rows), "\n")
    }
    if (length(sample$training_exclusions)) {
      cat("(", length(sample$training_exclusions), " observations excluded from fitting)\n", sep = "")
    }
    if (details && length(sample$missing_response)) {
      cat("Missing censoring response:", length(sample$missing_response), "\n")
    }
  }
  cat("Imputed:", counts[["imputed"]], "| Recorded times preserved:",
      counts[["exact"]] + counts[["right_censored"]], "\n")
  if (!is.null(x$identification)) {
    cat("Conditional bounds:", counts[["bounds"]], "\n")
    if (!details) cat("Identification conditional on ",
      if (x$method == "ph") "fitted PH anchors and coefficients" else "fitted Turnbull masses",
      ".\n", sep = "")
  }
  if (counts[["failures"]]) {
    unavailable <- diagnostics[!names(diagnostics) %in%
      c("exact", "right_censored", "conditional_bounds", "ok", "midpoint_rounded_to_upper")]
    tally <- paste0(.survic_readable_status(names(unavailable)), ": ", as.integer(unavailable))
    cat("Unavailable imputations:", counts[["failures"]], "\n")
    if (length(tally)) cat("Reasons:", paste(tally, collapse = ", "), "\n")
  }
}

print.survic_impute <- function(x, ..., details = FALSE) {
  .turnbull_summary_dots(...)
  .turnbull_print_args(5L, details = details)
  if (details) {
    print(summary(x), details = TRUE)
  } else {
    .survic_print_imputation(x, .survic_imputation_counts(x$outcomes),
                            x$diagnostics, details)
  }
  invisible(x)
}

.survic_imputation_range <- function(x) {
  x <- x[is.finite(x)]
  values <- if (length(x)) as.numeric(stats::quantile(x, c(0, .25, .5, .75, 1))) else rep(NA_real_, 5L)
  c(n = length(x), stats::setNames(values, c("min", "q1", "median", "q3", "max")),
    mean = if (length(x)) mean(x) else NA_real_)
}

.survic_imputation_precision <- function(audit) {
  max_finite <- function(x) if (any(is.finite(x))) max(abs(x[is.finite(x)])) else NA_real_
  list(status = table(audit$status), max_relative_width_error = max_finite(audit$relative_width_error),
       max_relative_displacement = max_finite(audit$relative_displacement))
}

summary.survic_impute <- function(object, ...) {
  .turnbull_summary_dots(...)
  out <- object$outcomes
  model <- object$fit
  finite <- is.finite(out$left) & is.finite(out$right) & out$left < out$right
  interval <- out$censoring %in% c("left", "interval")
  widths <- out$right[finite] - out$left[finite]
  fitting <- object$fitting
  fitting$class <- if (!is.null(model)) class(model)[1L]
  fitting$converged <- model$converged
  fitting$identification <- if (object$method == "ph") model$diagnostics$identification$status else
    if (object$method == "parametric") model$existence$status
  local <- if (object$method == "turnbull_cond") {
    list(bandwidth = object$configuration$bandwidth, active = .survic_imputation_range(out$n_local),
         effective = .survic_imputation_range(out$n_eff),
         kkt_residual = .survic_imputation_range(out$kkt_residual),
         status = table(out$fit_status, useNA = "ifany"))
  }
  precision <- if (object$method == "xgboost" && !is.null(model$precision)) {
    result <- list(training = .survic_imputation_precision(model$precision))
    if (!is.null(model$tuning$precision)) {
      result$tuning <- lapply(model$tuning$precision, .survic_imputation_precision)
    }
    result
  }
  bounds <- if (!is.null(object$identification)) {
    rows <- which(out$diagnosis == "conditional_bounds")
    list(scope = object$identification, lower = .survic_imputation_range(out$conditional_lower[rows]),
         upper = .survic_imputation_range(out$conditional_upper[rows]),
         infinite_lower = sum(is.infinite(out$conditional_lower[rows])),
         infinite_upper = sum(is.infinite(out$conditional_upper[rows])),
         lower_attained = table(out$lower_attained[rows], useNA = "ifany"),
         upper_attained = table(out$upper_attained[rows], useNA = "ifany"),
         possible_zero_probability = sum(out$probability_may_be_zero[rows]))
  }
  result <- c(object[c("call", "method", "representation", "rule", "identification", "configuration")],
              list(counts = .survic_imputation_counts(out),
                   imputed_times = .survic_imputation_range(out$time[out$imputed]),
                   interval_widths = .survic_imputation_range(widths),
                   one_sided = sum(interval & !is.finite(out$left)),
                   unrepresentable_widths = sum(!is.finite(widths)),
                   diagnostics = object$diagnostics, fitting = fitting,
                   local = local, precision = precision, bounds = bounds))
  structure(result, class = "summary_survic_impute",
            imputation_sample = attr(object, "imputation_sample", exact = TRUE))
}

print.summary_survic_impute <- function(x, digits = 5L, ..., details = FALSE) {
  .turnbull_summary_dots(...)
  .turnbull_print_args(digits, details = details)
  .survic_print_imputation(x, x$counts, x$diagnostics, details)
  if (!details) {
    if (!x$fitting$status %in% c("ok", "not_needed")) {
      cat("Fit:", .survic_readable_status(x$fitting$status), "\n")
    }
    if (!is.null(x$fitting$error)) cat("Fit or prediction error:", x$fitting$error, "\n")
    if (length(x$fitting$warnings)) cat("Warnings recorded with the fit:", length(x$fitting$warnings), "\n")
    return(invisible(x))
  }
  cat("\nFit status:", x$fitting$status, "\n")
  if (!is.null(x$fitting$class)) cat("Model:", x$fitting$class, "\n")
  if (!is.null(x$fitting$converged)) cat("Converged:", x$fitting$converged, "\n")
  if (!is.null(x$fitting$identification)) cat("Model identification:", x$fitting$identification, "\n")
  if (!is.null(x$fitting$error)) cat("Fit or prediction error:", x$fitting$error, "\n")
  if (length(x$fitting$warnings)) cat("Stored warning messages:", length(x$fitting$warnings), "\n")
  if (x$imputed_times[["n"]] > 0) {
    cat("\nImputed times\n")
    print(stats::setNames(.survic_number(x$imputed_times, digits), names(x$imputed_times)), quote = FALSE)
  }
  cat("\nFinite original interval widths\n")
  print(stats::setNames(.survic_number(x$interval_widths, digits), names(x$interval_widths)), quote = FALSE)
  if (x$one_sided || x$unrepresentable_widths) {
    cat("One-sided event intervals:", x$one_sided, "| Unrepresentable widths:", x$unrepresentable_widths, "\n")
  }
  cat("\nObservation diagnostics\n")
  print(x$diagnostics)
  if (!is.null(x$local)) {
    cat("\nLocal effective sample sizes\n")
    print(stats::setNames(.survic_number(x$local$effective, digits), names(x$local$effective)), quote = FALSE)
    print(x$local$status)
  }
  if (!is.null(x$precision)) {
    cat("\nXGBoost training label precision\n")
    print(x$precision$training$status)
  }
  if (!is.null(x$bounds)) {
    cat("\nIdentification conditional on ",
        if (x$method == "ph") "fitted PH anchors and coefficients" else "fitted Turnbull masses",
        ".\n", sep = "")
    print(.survic_display_matrix(rbind(lower = x$bounds$lower, upper = x$bounds$upper), digits),
          quote = FALSE, right = TRUE)
    cat("Possibly zero conditioning probability:", x$bounds$possible_zero_probability, "\n")
  }
  invisible(x)
}

as.data.frame.survic_impute <- function(x, row.names = NULL, optional = FALSE, ...,
                                       prefix = "impute_", diagnostics = FALSE) {
  .turnbull_summary_dots(...)
  if (!is.character(prefix) || length(prefix) != 1L || is.na(prefix)) {
    stop("Supply prefix as one character string.", call. = FALSE)
  }
  if (!is.logical(diagnostics) || length(diagnostics) != 1L ||
      is.na(diagnostics) || !is.null(dim(diagnostics))) {
    stop("diagnostics must be TRUE or FALSE.", call. = FALSE)
  }
  outcomes <- x$outcomes
  bounds <- !is.null(x$identification)
  if (bounds) outcomes$time <- NULL
  if (!diagnostics) {
    values <- if (bounds) c("conditional_lower", "conditional_upper", "lower_attained",
                             "upper_attained", "probability_may_be_zero") else "time"
    columns <- c(values, "status", "imputed")
    if (any(.survic_imputation_failed(outcomes))) columns <- c(columns, "diagnosis")
    outcomes <- outcomes[columns]
  }
  added <- paste0(prefix, names(outcomes))
  data <- as.data.frame(x$data, optional = TRUE)
  collision <- intersect(names(data), added)
  if (length(collision)) {
    stop("Output column names already exist: ", paste(collision, collapse = ", "),
         ". Supply a different prefix.", call. = FALSE)
  }
  names(outcomes) <- added
  data[added] <- outcomes
  if (!is.null(row.names)) row.names(data) <- row.names
  data
}
