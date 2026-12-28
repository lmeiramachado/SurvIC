# The public wrapper retains the problem for inference on the original data.
survic_ph <- function(formula, data, time_origin = NULL, control = list(),
                      na.action = stats::na.omit) {
  supplied <- names(control)
  if (!is.list(control) || is.object(control) ||
      (length(control) && (is.null(supplied) || anyDuplicated(supplied) ||
                           !all(supplied %in% c("tol", "maxit"))))) {
    stop("control must be a named list with optional tol and maxit entries.", call. = FALSE)
  }
  settings <- list(tol = 1e-6, maxit = 500L)
  settings[supplied] <- control
  .ph_formula_fit(formula, data, time_origin, settings$tol, settings$maxit,
                  match.call(), retain_problem = TRUE, na.action = na.action)
}

coef.survic_ph <- function(object, ...) {
  .turnbull_summary_dots(...)
  object$beta
}

predict.survic_ph <- function(object, newdata, times = object$baseline$time,
                              type = c("step", "linear", "bounds"), ...) {
  .turnbull_summary_dots(...)
  .survic_prediction(.ph_predict(object, newdata, times, match.arg(type)))
}

.ph_public_state <- function(object) {
  if (is.null(object$problem) || is.null(object$control)) {
    stop("Inference requires a fit from survic_ph().", call. = FALSE)
  }
  if (!length(object$beta)) {
    return(list(status = "no_coefficients", fit = object, problem = object$problem))
  }
  .ph_inference(object$problem, fit = object, tol = object$control$tol,
                maxit = object$control$maxit)
}

# Store the data and corresponding fitted quantities, shared on copy. A
# covariance can be reused after serialization, or with an identical fit.
.ph_bootstrap_source <- function(object) {
  object[c("problem", "control", "baseline", "beta", "loglik", "status")]
}

.ph_public_bootstrap <- function(object, bootstrap) {
  if (is.null(bootstrap)) return(NULL)
  result <- attr(bootstrap, "bootstrap", exact = TRUE)
  source <- attr(bootstrap, "survic_ph_source", exact = TRUE)
  if (!is.matrix(bootstrap) || is.null(result) ||
      !identical(source, .ph_bootstrap_source(object)) ||
      !identical(dimnames(bootstrap), dimnames(result$covariance)) ||
      !identical(as.numeric(bootstrap), as.numeric(result$covariance))) {
    stop("Supply an unmodified result from vcov() for this PH fit.", call. = FALSE)
  }
  result
}

vcov.survic_ph <- function(object, B = 199L, seed = NULL, ...) {
  .turnbull_summary_dots(...)
  result <- .ph_bootstrap(.ph_public_state(object), B = B, seed = seed)
  covariance <- result$covariance
  attr(covariance, "bootstrap") <- result
  attr(covariance, "survic_ph_source") <- .ph_bootstrap_source(object)
  class(covariance) <- c("survic_ph_vcov", "matrix", "array")
  covariance
}

.ph_print_bootstrap <- function(boot) {
  cat("Bootstrap:", boot$valid, "valid of", boot$attempted, "attempted (",
      boot$requested, "requested),", boot$recovered, "recovered.", boot$status, "\n")
  if (length(boot$failures)) print(boot$failures)
}

print.survic_ph_vcov <- function(x, digits = 5L, ...) {
  .turnbull_summary_dots(...)
  boot <- attr(x, "bootstrap", exact = TRUE)
  .turnbull_print_args(digits)
  print(.survic_display_matrix(x, digits), quote = FALSE, right = TRUE)
  .ph_print_bootstrap(boot)
  invisible(x)
}

.ph_empty_intervals <- function(level, method) {
  limits <- matrix(numeric(), 0L, 2L, dimnames = list(NULL, c("lower", "upper")))
  status <- matrix(character(), 0L, 2L, dimnames = dimnames(limits))
  list(coefficient = limits, hazard_ratio = limits, endpoints = status,
       hazard_ratio_status = status, original_status = "no_coefficients", level = level,
       method = if (method == "profile") "profile_lr_chisq" else "normal_bootstrap_wald")
}

confint.survic_ph <- function(object, parm = seq_along(object$beta), level = 0.95,
                              method = c("profile", "wald"), bootstrap = NULL,
                              scale = c("coefficient", "hazard_ratio"), ...) {
  .turnbull_summary_dots(...)
  method <- match.arg(method)
  scale <- match.arg(scale)
  level <- .ph_inference_level(level)
  result <- .ph_public_bootstrap(object, bootstrap)
  state <- .ph_public_state(object)
  ci <- if (state$status == "no_coefficients" && !length(parm)) {
    .ph_empty_intervals(level, method)
  } else .ph_confint(state, index = parm, level = level, method = method, bootstrap = result)
  out <- ci[[scale]]
  attr(out, "status") <- if (scale == "coefficient") ci$endpoints else ci$hazard_ratio_status
  attr(out, "fit_status") <- object$status
  attr(out, "inference_status") <- ci$original_status
  attr(out, "identification") <- object$diagnostics$identification
  attr(out, "level") <- ci$level
  attr(out, "method") <- ci$method
  if (method == "wald" && !is.null(result)) {
    attr(out, "bootstrap") <- result[c("status", "requested", "attempted", "valid",
                                      "recovered", "failed", "failures")]
  }
  attr(out, "scale") <- scale
  .survic_confint(out)
}

summary.survic_ph <- function(object, level = 0.95, interval = c("profile", "wald"),
                              bootstrap = NULL, ...) {
  .turnbull_summary_dots(...)
  level <- .ph_inference_level(level)
  interval <- match.arg(interval)
  result <- .ph_public_bootstrap(object, bootstrap)
  state <- .ph_public_state(object)
  out <- if (state$status == "no_coefficients") {
    list(table = data.frame(), level = level, original_status = state$status,
         identification = object$diagnostics$identification, bootstrap = result,
         intervals = .ph_empty_intervals(level, interval), tests = list())
  } else .ph_inference_table(state, result, level, interval)
  if (nrow(out$table)) {
    out$table$lower_status <- out$intervals$hazard_ratio_status[, 1L]
    out$table$upper_status <- out$intervals$hazard_ratio_status[, 2L]
  }
  out$call <- object$call
  out$n <- length(object$log_probability)
  out$loglik <- object$loglik
  out$status <- object$status
  out$diagnostics <- object$diagnostics
  class(out) <- "summary_survic_ph"
  .survic_attach_cases(out, attr(object, "analysis_sample", exact = TRUE))
}

.ph_print_header <- function(call, n, loglik, status, identification, digits, details) {
  .turnbull_print_args(digits, details = details)
  cat("Semiparametric proportional hazards model\n")
  print(call)
  cat("Observations:", n, "  Log-likelihood:", .survic_number(loglik, digits), "\n")
  cat("Fit:", .survic_readable_status(status), "\n")
  if (details || !identification$status %in% c("finite_identified", "finite_stationary")) {
    cat("Identification:", .survic_readable_status(identification$status), "\n")
  }
}

print.survic_ph <- function(x, digits = 5L, ..., details = FALSE) {
  .turnbull_summary_dots(...)
  .ph_print_header(x$call, stats::nobs(x), x$loglik, x$status,
                   x$diagnostics$identification, digits, details)
  .survic_print_cases(x)
  if (length(x$beta)) {
    table <- cbind(coefficient = x$beta, HR = x$hazard_ratio)
    print(.survic_display_matrix(table, digits), quote = FALSE, right = TRUE)
  }
  if (details) print(x$diagnostics)
  invisible(x)
}

print.summary_survic_ph <- function(x, digits = 5L, ..., details = FALSE) {
  .turnbull_summary_dots(...)
  .ph_print_header(x$call, x$n, x$loglik, x$status, x$identification, digits, details)
  .survic_print_cases(x)
  if (nrow(x$table)) {
    tab <- x$table[c("term", "estimate", "se", "hazard_ratio", "lower", "upper", "statistic", "p.value")]
    names(tab) <- c("Term", "Coefficient", "s.e.", "HR", "Lower HR", "Upper HR", "LR", "p-value")
    if (is.null(x$bootstrap) && !details) tab[["s.e."]] <- NULL
    tab[["p-value"]] <- .survic_lr_p_display(x$table$p.value, x$table$statistic, digits)
    print(.survic_display_table(tab, digits, list(c("Lower HR", "Upper HR"))),
          row.names = FALSE, right = TRUE)
    if (any(startsWith(tab[["p-value"]], "exp("), na.rm = TRUE)) {
      cat("p-values shown as exp(log(p)) are positive and underflow in double precision.\n")
    }
    method <- if (x$intervals$method == "profile_lr_chisq") "profile likelihood ratio" else
      "Wald (bootstrap)"
    cat("p-values: profile LR (chi-square). Intervals:", method,
        paste0("(", .survic_number(100 * x$level, digits), "%)."), "\n")
    if (x$original_status != "ok") {
      cat("Regular inference unavailable:", x$original_status, "\n")
    } else {
      unavailable <- setdiff(unique(c(x$table$test_status, x$intervals$hazard_ratio_status)), "ok")
      if (length(unavailable)) cat("Unavailable results:", paste(unavailable, collapse = ", "), "\n")
    }
    if (is.null(x$bootstrap)) cat("Bootstrap standard errors were not requested.\n")
  }
  if (!is.null(x$bootstrap)) .ph_print_bootstrap(x$bootstrap)
  if (details) print(x$diagnostics)
  invisible(x)
}
