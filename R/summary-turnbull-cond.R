NULL

print.survic_turnbull_cond <- function(x, digits = 5L, ..., details = FALSE,
                                       max_targets = 20L) {
  .turnbull_summary_dots(...)
  .turnbull_print_args(digits, details = details)
  s <- .turnbull_cond_summary_data(x, keep_summaries = FALSE)
  rows <- .turnbull_cond_display_rows(nrow(s$table), NULL, max_targets)
  .turnbull_cond_print_table(s, rows, digits, details = details)
  invisible(x)
}

summary.survic_turnbull_cond <- function(object, ..., digits = 5L, show_all = FALSE,
                                         details = FALSE, at_index = NULL) {
  .turnbull_summary_dots(...)
  .turnbull_print_args(digits, show_all, details)
  result <- .turnbull_cond_summary_data(object, keep_summaries = TRUE)
  if (!is.null(at_index)) {
    attr(result, "at_index") <- .turnbull_cond_display_rows(nrow(result$table), at_index, Inf)
  }
  affected <- result$table$at_index[result$table$converged %in% FALSE]
  if (length(affected)) {
    warning("Summary: convergence not confirmed at at_index: ",
            paste(affected, collapse = ", "), ". Stored marginal summaries are retained.",
            call. = FALSE)
  }
  class(result) <- "summary_survic_turnbull_cond"
  .turnbull_summary_style(result, digits, show_all, details)
}

print.summary_survic_turnbull_cond <- function(x, digits = 5L, max_regions = Inf, ...,
                                               show_all = FALSE, details = FALSE,
                                               at_index = NULL, max_targets = 20L) {
  .turnbull_summary_dots(...)
  style <- attr(x, "print_options", exact = TRUE)
  if (!is.null(style)) {
    if (missing(digits)) digits <- style$digits
    if (missing(show_all)) show_all <- style$show_all
    if (missing(details)) details <- style$details
  }
  if (missing(at_index)) at_index <- attr(x, "at_index", exact = TRUE)
  .turnbull_print_args(digits, show_all, details, max_regions)
  if (!is.data.frame(x$table) || !nrow(x$table) || !is.list(x$summaries) ||
      length(x$summaries) != nrow(x$table)) {
    stop("Invalid conditional Turnbull summary: target structure is inconsistent.", call. = FALSE)
  }
  rows <- .turnbull_cond_display_rows(nrow(x$table), at_index, max_targets)
  .turnbull_cond_print_table(x, rows, digits, details = details,
                             overview = is.null(at_index))
  if (!is.null(at_index)) {
    s <- x$summaries[[rows]]
    if (is.null(s)) {
      cat("Unavailable: no positive local weights.\n")
    } else {
      .turnbull_print_regions(s$regions, digits, show_all, max_regions)
      if (details) .turnbull_print_diagnostics(s, digits)
    }
  }
  invisible(x)
}

.turnbull_cond_summary_data <- function(object, keep_summaries) {
  fail <- function(field) {
    stop("Invalid conditional Turnbull fit: ", field, " is inconsistent.", call. = FALSE)
  }
  tab <- object$diagnostics
  fits <- object$fits
  fields <- c("at_index", "at", "n_active", "n_eff", "status", "converged",
              "iterations", "kkt_residual", "loglik", "weight_rescaled")
  if (!is.call(object$call) || !is.data.frame(tab) || !nrow(tab) ||
      !all(fields %in% names(tab)) || !is.list(fits) || length(fits) != nrow(tab) ||
      !identical(tab$at_index, seq_len(nrow(tab)))) fail("target structure")
  available <- !vapply(fits, is.null, logical(1))
  if (!any(available) || !identical(available, tab$status != "no_local_weight") ||
      !identical(available, tab$n_active > 0L) ||
      !identical(available, !is.na(tab$converged))) fail("target availability")

  n_observations <- NULL
  summaries <- if (keep_summaries) vector("list", length(fits)) else NULL
  tab$n_regions <- rep(NA_integer_, nrow(tab))
  tab$loglik_monotonicity_warning <- tab$gradient_finite <- rep(NA, nrow(tab))
  for (j in which(available)) {
    fit <- fits[[j]]
    if (!inherits(fit, "survic_turnbull")) fail(paste("fit at at_index", j))
    n <- fit$dimensions[["n_observations"]]
    if (is.null(n_observations)) n_observations <- n
    if (is.null(n) || !identical(n, n_observations) ||
        !identical(tab$n_active[j], fit$dimensions[["n_active"]]) ||
        !identical(tab$status[j], fit$status) || !identical(tab$converged[j], fit$converged) ||
        !identical(tab$iterations[j], fit$iterations) ||
        !identical(tab$kkt_residual[j], fit$kkt_residual) ||
        !identical(tab$loglik[j], fit$loglik)) fail(paste("fit at at_index", j))
    tab$n_regions[j] <- fit$dimensions[["n_regions"]]
    tab$loglik_monotonicity_warning[j] <- fit$diagnostics$em$loglik_monotonicity_warning
    tab$gradient_finite[j] <- fit$diagnostics$em$gradient_finite
    # The shared marginal builder retains diagnostics without repeating its
    # convergence warning for every target.
    if (keep_summaries) summaries[[j]] <- .turnbull_summary_data(fit)
  }
  expr <- object$call[["x"]]
  if (is.call(expr) && length(expr) == 3L &&
      (identical(expr[[1L]], quote(`$`)) ||
       (identical(expr[[1L]], quote(`[[`)) && is.character(expr[[3L]])))) expr <- expr[[3L]]
  label <- if (is.symbol(expr) || is.character(expr)) as.character(expr) else NULL
  result <- list(call = object$call, covariate = label, kernel = object$kernel,
       bandwidth_requested = object$bandwidth_requested, bandwidth = object$bandwidth,
       n_observations = n_observations, table = tab, diagnostics = object$diagnostics,
       summaries = summaries, time_origin = object$time_origin, control = object$control)
  .survic_attach_cases(result, attr(object, "analysis_sample", exact = TRUE))
}

.turnbull_cond_display_rows <- function(n, at_index, max_targets) {
  if (!is.numeric(max_targets) || is.complex(max_targets) ||
      is.object(max_targets) || !is.null(dim(max_targets)) ||
      length(max_targets) != 1L || is.na(max_targets) || max_targets < 1 ||
      max_targets != floor(max_targets)) {
    stop("`max_targets` must be a positive whole number or Inf.", call. = FALSE)
  }
  if (is.null(at_index)) return(seq_len(min(n, max_targets)))
  if (!.turnbull_cond_numeric(at_index) || length(at_index) != 1L ||
      at_index < 1 || at_index > n || at_index != floor(at_index)) {
    stop("`at_index` must be one whole-number position in the target table.", call. = FALSE)
  }
  as.integer(at_index)
}

.turnbull_cond_print_table <- function(x, rows, digits, details, overview = TRUE) {
  fmt <- function(z) .survic_number(z, digits)
  cat("Conditional Turnbull interval-censored survival fit\n")
  if (length(x$covariate)) cat("Conditioning covariate: ", encodeString(x$covariate), "\n", sep = "")
  cat("Kernel: ", x$kernel, "\n", sep = "")
  if (is.numeric(x$bandwidth_requested) && isTRUE(x$bandwidth_requested == x$bandwidth)) {
    cat("Bandwidth: ", fmt(x$bandwidth), "\n", sep = "")
  } else {
    values <- if (is.numeric(x$bandwidth_requested)) {
      .survic_distinct(c(x$bandwidth_requested, x$bandwidth), digits)
    } else c(x$bandwidth_requested, fmt(x$bandwidth))
    cat("Bandwidth requested: ", values[1L], "\nBandwidth used: ", values[2L], "\n", sep = "")
  }
  cat("Observations: ", x$n_observations, "\n", sep = "")
  .survic_print_cases(x)
  cat("Targets: ", nrow(x$table), " (", sum(is.na(x$table$converged)), " unavailable, ",
      sum(x$table$converged %in% FALSE), " not converged)\n\n", sep = "")

  tab <- x$table[rows, , drop = FALSE]
  status <- ifelse(is.na(tab$converged), "unavailable: no local weight",
                   ifelse(tab$converged, "converged", paste("NOT CONVERGED:", tab$status)))
  display <- data.frame(at = .survic_distinct(tab$at, digits), n_active = tab$n_active,
                        n_eff = fmt(tab$n_eff), status = status)
  if (details || !overview || anyDuplicated(x$table$at)) {
    display <- data.frame(at_index = tab$at_index, display)
  }
  if (details) {
    display$iter <- tab$iterations
    display$KKT <- fmt(tab$kkt_residual)
    display$regions <- tab$n_regions
    display$loglik <- ifelse(is.na(tab$loglik), NA_character_, fmt(tab$loglik))
    display$weight_rescaled <- ifelse(is.na(tab$converged), NA, tab$weight_rescaled)
  }
  # Keep the target index beside its diagnostics, even in a narrow console.
  columns <- Map(function(name, values) {
    format(c(name, ifelse(is.na(values), "-", values)), justify = "right")
  }, names(display), display)
  writeLines(do.call(paste, unname(columns)))
  if (overview && length(rows) < nrow(x$table)) {
    cat(length(rows), "of", nrow(x$table), "targets shown. Use max_targets = Inf for all targets.\n")
  }
  for (i in which(tab$loglik_monotonicity_warning %in% TRUE | tab$gradient_finite %in% FALSE)) {
    cat("Target at_index = ", tab$at_index[i], ": ", sep = "")
    .turnbull_print_anomalies(tab$loglik_monotonicity_warning[i], tab$gradient_finite[i])
  }
}
