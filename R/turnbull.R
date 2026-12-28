turnbull <- function(left, right = NULL, weights = NULL, ids = NULL,
                     time_origin = NULL, init = NULL, tol = 1e-8,
                     maxit = 10000L, representation = c("auto", "dense", "sparse"),
                     trace = FALSE, na.action = stats::na.omit) {
  call <- match.call()
  representation <- match.arg(representation)
  cases <- .survic_cases(left, right, weights = weights, ids = ids, na.action = na.action,
                         time_origin = time_origin)
  if (!is.null(cases)) {
    keep <- cases$rows
    left <- if (inherits(left, "Surv")) left[keep, , drop = FALSE] else left[keep]
    right <- right[keep]
    weights <- weights[keep]
    ids <- if (is.null(ids)) keep else ids[keep]
  }
  data <- .ic_validate(left, right, weights, ids, time_origin)
  support <- .ic_support(data, positive_weights_only = TRUE)
  incidence <- .ic_incidence(data, support, representation = representation)
  em <- .turnbull_em(incidence, init = init, tol = tol, maxit = maxit, trace = trace)
  result <- list(
    call = call, data = data, regions = support$intervals, mass = em$mass,
    active_rows = incidence$rows,
    fitted_probabilities = as.numeric(incidence$A %*% em$mass),
    loglik = em$loglik, converged = em$converged, iterations = em$iterations,
    status = em$status, kkt_residual = em$kkt_residual, gradient = em$gradient,
    loglik_change = em$loglik_change, mass_change = em$mass_change,
    dimensions = c(n_observations = nrow(data), n_active = length(incidence$rows),
                   n_regions = nrow(support$intervals)),
    time_origin = support$time_origin, representation = incidence$representation,
    control = list(init = init, tol = em$diagnostics$tolerance,
                   maxit = em$diagnostics$maxit, representation = representation,
                   trace = trace),
    diagnostics = list(support = support$diagnostics,
                       incidence = incidence[c("nnz", "density")], em = em$diagnostics),
    history = em$history
  )
  class(result) <- "survic_turnbull"
  if (!em$converged) {
    warning(sprintf("EM did not converge (%s): KKT residual %s exceeds tolerance %s after %d iterations.",
                    em$status, format(em$kkt_residual, digits = 6),
                    format(tol, digits = 6), em$iterations), call. = FALSE)
  }
  .survic_attach_cases(result, cases)
}

print.survic_turnbull <- function(x, digits = 5L, ..., details = FALSE) {
  .turnbull_print_args(digits, details = details)
  s <- .turnbull_summary_data(x)
  .turnbull_print_header(s)
  if (details) .turnbull_print_diagnostics(s)
  invisible(x)
}

summary.survic_turnbull <- function(object, ..., digits = 5L, show_all = FALSE,
                                    details = FALSE) {
  .turnbull_summary_dots(...)
  .turnbull_print_args(digits, show_all, details)
  result <- .turnbull_summary_data(object)
  if (!result$converged) {
    warning("Summary of a fit whose convergence has not been confirmed (`converged = FALSE`); the stored iterate and diagnostics are retained without refitting.",
            call. = FALSE)
  }
  .turnbull_summary_style(result, digits, show_all, details)
}

.turnbull_summary_data <- function(object) {
  result <- .survic_attach_cases(.turnbull_summary_check(object),
                                 attr(object, "analysis_sample", exact = TRUE))
  result$regions$mass <- object$mass
  kinds <- c("exact", "interval", "left", "right")
  w <- object$data$weight
  positive <- w > 0
  code <- match(object$data$type, kinds)
  result$censoring_counts <- data.frame(type = kinds, n = tabulate(code, 4L),
                                        n_active = tabulate(code[positive], 4L))
  wp <- w[positive]
  total <- sum(w)
  result$weight_summary <- list(n_positive = sum(positive), n_zero = sum(!positive),
    min_positive = min(wp), max_positive = max(wp), sum = total,
    sum_finite = is.finite(total), all_positive_equal = all(wp == wp[1L]),
    all_positive_unit = all(wp == 1))
  class(result) <- "summary_survic_turnbull"
  result
}

print.summary_survic_turnbull <- function(x, digits = 5L, max_regions = Inf, ...,
                                          show_all = FALSE, details = FALSE) {
  .turnbull_summary_dots(...)
  style <- attr(x, "print_options", exact = TRUE)
  if (!is.null(style)) {
    if (missing(digits)) digits <- style$digits
    if (missing(show_all)) show_all <- style$show_all
    if (missing(details)) details <- style$details
  }
  .turnbull_print_args(digits, show_all, details, max_regions)
  .turnbull_summary_check(x, summarized = TRUE)
  .turnbull_print_header(x)
  .turnbull_print_regions(x$regions, digits, show_all, max_regions)
  if (details) .turnbull_print_diagnostics(x, digits)
  invisible(x)
}

# Reject unused promises without evaluating them (e.g. an unsupported times).
.turnbull_summary_dots <- function(...) {
  args <- as.list(substitute(list(...)))[-1L]
  if (length(args)) {
    labels <- names(args)
    if (is.null(labels)) labels <- rep("", length(args))
    unnamed <- !nzchar(labels)
    labels[unnamed] <- paste0("position ", which(unnamed))
    stop("Unknown summary argument(s): ", paste(labels, collapse = ", "), ".",
         call. = FALSE)
  }
  invisible(NULL)
}

# Validate only the summary contract. Reuse normalized-input checks for the
# observation data; never rebuild support/incidence, recompute scores or call surv_at.
# Return the existing summary fields verbatim, for summary() to extend.
.turnbull_summary_check <- function(x, summarized = FALSE) {
  fail <- function(field) stop("Invalid summary input: `", field, "` is missing or inconsistent.", call. = FALSE)
  real <- function(v) (is.double(v) || is.integer(v)) && !is.object(v) && is.null(dim(v))
  scalar <- function(v, finite = TRUE) real(v) && length(v) == 1L && !is.na(v) && (!finite || is.finite(v))
  flag <- function(v) is.logical(v) && !is.object(v) && is.null(dim(v)) && length(v) == 1L && !is.na(v)
  record <- function(v, required, field) {
    if (!is.list(v) || !is.null(dim(v)) || is.null(names(v)) || anyNA(names(v)) ||
        any(!nzchar(names(v))) || anyDuplicated(names(v)) || !all(required %in% names(v))) fail(field)
  }
  fields <- c("call", "regions", "loglik", "converged", "iterations", "status",
              "kkt_residual", "gradient", "loglik_change", "mass_change",
              "dimensions", "time_origin", "representation", "control", "diagnostics")
  extra <- if (summarized) c("censoring_counts", "weight_summary") else c("mass", "data", "active_rows")
  if (!inherits(x, if (summarized) "summary_survic_turnbull" else "survic_turnbull")) fail("class")
  record(x, c(fields, extra), "object")
  if (!is.call(x$call)) fail("call")
  r <- x$regions
  columns <- c("region", "left", "right", "left_closed", "right_closed", "point", "unbounded")
  if (!is.data.frame(r) || !identical(names(r), c(columns, if (summarized) "mass")) || nrow(r) < 1L) fail("regions")
  m <- nrow(r)
  for (name in columns) {
    v <- r[[name]]
    ok <- if (name %in% c("region", "left", "right")) real(v) else
      is.logical(v) && !is.object(v) && is.null(dim(v))
    if (!ok || length(v) != m || anyNA(v)) fail(paste0("regions$", name))
  }
  if (!identical(r$region, seq_len(m))) fail("regions$region")
  if (any(r$left > r$right | r$left == Inf | r$right == -Inf) ||
      any(is.infinite(r$left) & r$left_closed) || any(is.infinite(r$right) & r$right_closed) ||
      any(r$left == r$right & !(r$left_closed & r$right_closed)) ||
      any(r$point != (r$left == r$right & r$left_closed & r$right_closed)) ||
      any(r$unbounded != (!is.finite(r$left) | !is.finite(r$right)))) fail("region endpoints/flags")
  if (m > 1L) {
    j <- seq.int(2L, m)
    if (any(r$left[j] < r$right[j-1L] |
            (r$left[j] == r$right[j-1L] & r$left_closed[j] & r$right_closed[j-1L]))) fail("region order/disjointness")
  }
  p <- if (summarized) r$mass else x$mass
  if (!real(p) || length(p) != m || any(!is.finite(p)) || any(p < 0) ||
      !is.finite(sum(p)) || abs(sum(p)-1) > 64*.Machine$double.eps) fail("mass")
  dims <- x$dimensions
  if (!real(dims) || !identical(names(dims), c("n_observations", "n_active", "n_regions")) ||
      any(!is.finite(dims)) || any(dims < 1 | dims != floor(dims)) ||
      dims["n_active"] > dims["n_observations"] || dims["n_regions"] != m) fail("dimensions")
  if (!is.null(x$time_origin) && (!scalar(x$time_origin) || any(r$left < x$time_origin))) fail("time_origin")
  if (!identical(x$representation, "dense") && !identical(x$representation, "sparse")) fail("representation")
  record(x$control, c("tol", "maxit"), "control")
  if (!scalar(x$control$tol) || x$control$tol <= 0 || x$control$tol >= 1) fail("control$tol")
  if (!scalar(x$control$maxit) || x$control$maxit < 1 || x$control$maxit != floor(x$control$maxit)) fail("control$maxit")
  if (!flag(x$converged) || !scalar(x$kkt_residual, FALSE) || x$kkt_residual < 0 ||
      x$converged != (is.finite(x$kkt_residual) && x$kkt_residual <= x$control$tol) ||
      !identical(x$status, if (x$converged) "kkt_satisfied" else "maxit_reached")) fail("convergence metadata")
  if (!scalar(x$iterations) || x$iterations < 0 || x$iterations != floor(x$iterations) ||
      x$iterations > x$control$maxit) fail("iterations")
  if (!scalar(x$loglik)) fail("loglik")
  for (name in c("loglik_change", "mass_change")) {
    v <- x[[name]]
    if (!real(v) || length(v) != 1L ||
        (if (x$iterations == 0) !is.na(v) else !is.finite(v))) fail(name)
  }
  if (!real(x$gradient) || length(x$gradient) != m || anyNA(x$gradient) || any(x$gradient < 0)) fail("gradient")
  record(x$diagnostics, c("support", "incidence", "em"), "diagnostics")
  d <- x$diagnostics
  record(d$support, names(dims), "diagnostics$support")
  record(d$em, c("n_observations", "n_regions", "tolerance", "gradient_finite",
                "loglik_monotonicity_warning"), "diagnostics$em")
  for (name in names(dims)) if (!scalar(d$support[[name]]) || d$support[[name]] != dims[[name]]) fail(paste0("diagnostics$support$", name))
  for (name in c("n_observations", "n_regions", "tolerance")) {
    expected <- switch(name, n_observations = dims[["n_active"]], n_regions = m, tolerance = x$control$tol)
    if (!scalar(d$em[[name]]) || d$em[[name]] != expected) fail(paste0("diagnostics$em$", name))
  }
  if (!flag(d$em$gradient_finite) || d$em$gradient_finite != all(is.finite(x$gradient)) ||
      !flag(d$em$loglik_monotonicity_warning)) fail("diagnostics$em flags")
  if (!summarized) {
    .ic_check_intervals(x$data)
    if (nrow(x$data) != dims[["n_observations"]] ||
        !identical(x$active_rows, which(x$data$weight > 0)) ||
        length(x$active_rows) != dims[["n_active"]] ||
        !identical(attr(x$data, "time_origin", exact = TRUE), x$time_origin)) fail("data/active_rows/dimensions/origin")
  } else {
    cc <- x$censoring_counts
    if (!is.data.frame(cc) || !identical(names(cc), c("type", "n", "n_active")) ||
        !identical(cc$type, c("exact", "interval", "left", "right"))) fail("censoring_counts")
    for (name in c("n", "n_active")) {
      v <- cc[[name]]
      if (!real(v) || length(v) != 4L || any(!is.finite(v)) || any(v < 0 | v != floor(v))) fail("censoring_counts")
    }
    if (any(cc$n_active > cc$n) || sum(cc$n) != dims[["n_observations"]] ||
        sum(cc$n_active) != dims[["n_active"]]) fail("censoring_counts totals")
    w <- x$weight_summary
    record(w, c("n_positive", "n_zero", "min_positive", "max_positive", "sum", "sum_finite",
                "all_positive_equal", "all_positive_unit"), "weight_summary")
    if (!scalar(w$n_positive) || !scalar(w$n_zero) || w$n_positive != dims[["n_active"]] ||
        w$n_zero != dims[["n_observations"]]-dims[["n_active"]] ||
        !scalar(w$min_positive) || !scalar(w$max_positive) || w$min_positive <= 0 ||
        w$max_positive < w$min_positive || !scalar(w$sum, FALSE) || w$sum <= 0 ||
        !flag(w$sum_finite) || w$sum_finite != is.finite(w$sum) ||
        !flag(w$all_positive_equal) || w$all_positive_equal != (w$min_positive == w$max_positive) ||
        !flag(w$all_positive_unit) || w$all_positive_unit != (w$min_positive == 1 && w$max_positive == 1)) fail("weight_summary")
    if (w$sum_finite) {
      # Dimensionless checks avoid overflow in n * max(weight).
      average_scaled <- (w$sum / w$max_positive) / w$n_positive
      if (average_scaled > 1 + 64*.Machine$double.eps ||
          average_scaled < w$min_positive/w$max_positive - 64*.Machine$double.eps) fail("weight_summary$sum")
    } else if (w$n_positive <= .Machine$double.xmax / w$max_positive) fail("weight_summary$sum")
  }
  invisible(x[fields])
}

# Display preferences are separate from the full-precision summary fields.
.turnbull_summary_style <- function(x, digits, show_all, details) {
  if (digits != 5L || show_all || details)
    attr(x, "print_options") <- list(digits = digits, show_all = show_all, details = details)
  x
}

.turnbull_print_args <- function(digits, show_all = FALSE, details = FALSE,
                                 max_regions = Inf) {
  real <- function(z) (is.double(z) || is.integer(z)) && !is.object(z) &&
    is.null(dim(z)) && length(z) == 1L && !is.na(z)
  flag <- function(z) is.logical(z) && !is.object(z) && is.null(dim(z)) &&
    length(z) == 1L && !is.na(z)
  if (!real(digits) || !is.finite(digits) || digits != floor(digits) || digits < 0 || digits > 22)
    stop("`digits` must be an integer-valued scalar between 0 and 22.", call. = FALSE)
  if (!flag(show_all)) stop("`show_all` must be TRUE or FALSE.", call. = FALSE)
  if (!flag(details)) stop("`details` must be TRUE or FALSE.", call. = FALSE)
  if (!real(max_regions) || max_regions < 1 ||
      (is.finite(max_regions) && max_regions != floor(max_regions)))
    stop("`max_regions` must be a positive whole number or Inf.", call. = FALSE)
}

.turnbull_print_header <- function(x) {
  d <- x$dimensions
  n <- x$censoring_counts$n
  cat("Turnbull interval-censored survival fit\n")
  cat("Observations: ", d[["n_observations"]], " (", n[2L], " interval, ",
      n[3L], " left, ", n[4L], " right, ", n[1L], " exact)\n", sep = "")
  .survic_print_cases(x)
  cat("Convergence: ", if (x$converged) "converged" else "NOT CONVERGED", "\n", sep = "")
  cat("Support regions: ", d[["n_regions"]], "\n", sep = "")
  em <- x$diagnostics$em
  .turnbull_print_anomalies(em$loglik_monotonicity_warning, em$gradient_finite)
}

.turnbull_print_anomalies <- function(likelihood_decreased, gradient_finite, group = NULL) {
  notes <- c(if (likelihood_decreased) "A log-likelihood decrease was detected.",
             if (!gradient_finite) "The final gradient is not finite.")
  if (length(notes)) {
    prefix <- if (is.null(group)) "Note: " else paste0("Note for group ", group, ": ")
    cat(prefix, paste(notes, collapse = " "), "\n", sep = "")
  }
}

.turnbull_print_regions <- function(regions, digits, show_all, max_regions) {
  rounded <- round(regions$mass, digits)
  keep <- if (show_all) seq_len(nrow(regions)) else which(rounded != 0)
  shown <- utils::head(keep, min(length(keep), max_regions))
  cat("\nSupport regions and probability masses:\n")
  if (length(shown)) {
    r <- regions[shown, , drop = FALSE]
    endpoints <- unique(c(r$left, r$right))
    labels <- format(endpoints, digits = 7L, trim = TRUE)
    if (anyDuplicated(labels)) labels <- format(endpoints, digits = 17L, trim = TRUE)
    interval <- paste0(ifelse(r$left_closed, "[", "("), labels[match(r$left, endpoints)],
                       ", ", labels[match(r$right, endpoints)], ifelse(r$right_closed, "]", ")"))
    tab <- data.frame(region = r$region, interval = interval)
    if (show_all && any(rounded[shown] == 0)) {
      tab$note <- ifelse(r$mass == 0, "exactly zero",
                         ifelse(rounded[shown] == 0, "rounded to zero", ""))
    }
    shown_mass <- rounded[shown]
    tiny <- shown_mass == 0 & r$mass > 0
    shown_mass[tiny] <- r$mass[tiny]
    tab$mass <- .survic_number(shown_mass, digits)
    print(tab, row.names = FALSE, right = TRUE, max = .Machine$integer.max)
  } else {
    cat("No regions at this display precision.\n")
  }
  omitted <- nrow(regions) - length(keep)
  if (omitted) {
    exact <- sum(regions$mass == 0)
    cat(sprintf("%d %s omitted at %d decimal %s (%d rounded to zero; %d exactly zero).\n",
      omitted, if (omitted == 1L) "region" else "regions",
      digits, if (digits == 1L) "place" else "places", omitted - exact, exact))
    cat("Use show_all = TRUE to include these regions.\n")
  }
  if (length(shown) < length(keep)) {
    cat(length(shown), "of", length(keep), "regions shown;",
        length(keep) - length(shown), "omitted by max_regions.\n")
  }
}

.turnbull_print_diagnostics <- function(x, digits = 5L) {
  fmt <- function(z) if (is.numeric(z)) .survic_number(z, digits) else format(z)
  w <- x$weight_summary
  cat("\nFit diagnostics\n")
  cat(sprintf("EM iterations: %d (%s); normalized weighted log-likelihood: %s\n",
    x$iterations, x$status, fmt(x$loglik)))
  cat(sprintf("KKT residual: %s (tolerance: %s); incidence representation: %s\n",
    fmt(x$kkt_residual), fmt(x$control$tol), x$representation))
  cat(sprintf("Final changes: log-likelihood %s, mass %s; time origin: %s\n",
    fmt(x$loglik_change), fmt(x$mass_change),
    if (is.null(x$time_origin)) "unspecified" else fmt(x$time_origin)))
  cat(sprintf("Weights: %d positive, %d zero; positive range %s to %s; total %s\n",
    w$n_positive, w$n_zero, fmt(w$min_positive), fmt(w$max_positive),
    if (w$sum_finite) fmt(w$sum) else "Inf (not representable as a finite double)"))
  cat(sprintf("Positive weights equal: %s; all unit: %s\n",
    w$all_positive_equal, w$all_positive_unit))
  n <- x$censoring_counts$n_active
  cat(sprintf("Positive-weight censoring: %d interval, %d left, %d right, %d exact\n",
    n[2L], n[3L], n[4L], n[1L]))
  for (section in names(x$diagnostics)) {
    values <- x$diagnostics[[section]]
    cat(section, ": ", paste(paste0(names(values), "=", vapply(values, fmt, character(1))),
                              collapse = ", "), "\n", sep = "")
  }
}
