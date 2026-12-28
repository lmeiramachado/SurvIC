.ph_inference_capture <- function(expr) {
  warnings <- character()
  value <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = identity)
  list(value = value, warnings = warnings)
}

.ph_inference_status <- function(fit, tol) {
  if (inherits(fit, "error")) {
    if (grepl("rank.deficient design|design matrix is numerically rank deficient|design matrix contains a constant",
              conditionMessage(fit), ignore.case = TRUE)) return("not_identified")
    return("fit_error")
  }
  diagnostics <- fit$diagnostics
  id <- diagnostics$identification$status
  if (startsWith(id, "separation_") || id %in% c("not_identified", "weak_identification")) return(id)
  if (!diagnostics$feasible_internal || !diagnostics$objective_finite ||
      !diagnostics$original_scale_available) return("numerical_failure")
  if (!fit$converged || fit$kkt_residual > tol || fit$beta_residual > tol) return("not_converged")
  "ok"
}

# Internal callers supplying a fit must use the matching problem and controls.
.ph_inference <- function(problem, fit = NULL, tol = 1e-6, maxit = 500L) {
  if (!ncol(problem$z)) stop("Coefficient inference requires at least one predictor.", call. = FALSE)
  if (!is.numeric(tol) || is.complex(tol) || length(tol) != 1L ||
      !is.finite(tol) || tol <= 0 ||
      !is.numeric(maxit) || is.complex(maxit) || length(maxit) != 1L ||
      !is.finite(maxit) || maxit < 1L || maxit > .Machine$integer.max || maxit != trunc(maxit)) {
    stop("Invalid inference fit controls.", call. = FALSE)
  }
  warnings <- character()
  if (is.null(fit)) {
    original <- .ph_inference_capture(.ph_fit(problem, tol = tol, maxit = maxit))
    fit <- original$value
    warnings <- original$warnings
    if (inherits(fit, "error")) stop(fit)
  }
  if (!inherits(fit, "survic_ph") || length(fit$beta) != ncol(problem$z) ||
      !identical(fit$baseline$time, problem$knots) ||
      !identical(fit$time_origin, attr(problem$data, "time_origin")) ||
      !identical(fit$scaling, problem$scaling[names(fit$scaling)]) ||
      identical(fit$diagnostics$identification$status, "baseline_only")) {
    stop("Supply the corresponding unconstrained PH fit.", call. = FALSE)
  }
  working <- problem
  working$z <- problem$scaling$design
  checked <- .ph_likelihood(working, fit$internal$baseline$increment[seq_len(problem$finite_count)],
                            fit$internal$beta, gradient = FALSE)
  if (!identical(checked$log_probability, fit$log_probability)) {
    stop("The supplied PH fit does not match the observed data.", call. = FALSE)
  }
  list(problem = problem, fit = fit, status = .ph_inference_status(fit, tol), tol = tol,
       maxit = maxit, warnings = warnings, profiles = new.env(parent = emptyenv()))
}

.ph_inference_index <- function(index, fit) {
  if (is.character(index)) index <- match(index, names(fit$beta))
  if (!is.numeric(index) || is.complex(index) || !length(index) ||
      any(!is.finite(index) | index < 1 | index > length(fit$beta) | index != trunc(index)) ||
      anyDuplicated(index)) stop("Invalid coefficient indices.", call. = FALSE)
  as.integer(index)
}

.ph_inference_level <- function(level) {
  if (!is.numeric(level) || is.complex(level) || length(level) != 1L ||
      !is.finite(level) || level <= 0 || level >= 1) {
    stop("level must lie strictly between zero and one.", call. = FALSE)
  }
  level
}

.ph_inference_table <- function(state, bootstrap = NULL, level = 0.95,
                                interval = c("profile", "wald")) {
  interval <- match.arg(interval)
  beta <- state$fit$beta
  ci <- .ph_confint(state, level = level, method = interval, bootstrap = bootstrap)
  tests <- lapply(seq_along(beta), function(j) .ph_lr(state, null = 0, index = j))
  se <- if (is.null(bootstrap)) rep(NA_real_, length(beta)) else bootstrap$se[names(beta)]
  table <- data.frame(term = names(beta), estimate = unname(beta), se = unname(se),
    se_method = ifelse(is.na(se), NA_character_, "individual_bootstrap"),
    hazard_ratio = unname(state$fit$hazard_ratio), lower = ci$hazard_ratio[, 1L],
    upper = ci$hazard_ratio[, 2L], interval_method = ci$method,
    lower_status = ci$endpoints[, 1L], upper_status = ci$endpoints[, 2L],
    statistic = vapply(tests, function(x) x$statistic, 0),
    p.value = vapply(tests, function(x) x$p.value, 0), test_method = "profile_lr_chisq",
    test_status = vapply(tests, function(x) x$status, ""), row.names = NULL)
  list(table = table, level = level, original_status = state$status,
       identification = state$fit$diagnostics$identification, bootstrap = bootstrap,
       intervals = ci, tests = tests)
}
