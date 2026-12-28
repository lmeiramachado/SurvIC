.parametric_public_scale <- function(object, scale) {
  scale <- match.arg(scale, c("aft", "ph"))
  if (scale == "ph" && .parametric_is_symmetric(object$family)) {
    stop("The PH scale is available only for exponential and Weibull models.", call. = FALSE)
  }
  scale
}

.parametric_public_coefficients <- function(object, scale) {
  terms <- colnames(object$problem$x)
  estimates <- rep(NA_real_, length(terms))
  if (object$status == "ok") estimates <- unname(object$location)
  if (scale == "ph") {
    terms[1L] <- "log_baseline_multiplier"
    if (object$status == "ok") estimates <- -object$shape * estimates
  }
  names(estimates) <- terms
  if (is.null(object$fixed_sigma)) {
    log_sigma <- if (object$status == "ok") object$log_sigma else NA_real_
    estimates <- if (scale == "aft") c(estimates, log_sigma = log_sigma) else
      c(estimates, log_shape = -log_sigma)
  }
  estimates[!is.finite(estimates)] <- NA_real_
  estimates
}

coef.survic_parametric <- function(object, scale = c("aft", "ph"),
                                   include_scale = FALSE, ...) {
  .turnbull_summary_dots(...)
  scale <- .parametric_public_scale(object, scale)
  if (!is.logical(include_scale) || length(include_scale) != 1L || is.na(include_scale)) {
    stop("include_scale must be TRUE or FALSE.", call. = FALSE)
  }
  estimates <- .parametric_public_coefficients(object, scale)
  if (!include_scale) estimates <- estimates[seq_len(ncol(object$problem$x))]
  estimates
}

vcov.survic_parametric <- function(object, scale = c("aft", "ph"),
                                   include_scale = TRUE, ...) {
  estimates <- coef.survic_parametric(object, scale, include_scale, ...)
  scale <- .parametric_public_scale(object, scale)
  inference <- .parametric_inference(object)[[scale]]
  terms <- names(estimates)
  if (identical(inference$status, "ok")) {
    return(inference$covariance[terms, terms, drop = FALSE])
  }
  result <- matrix(NA_real_, length(terms), length(terms), dimnames = list(terms, terms))
  attr(result, "status") <- if (is.null(inference)) object$status else inference$status
  result
}

.parametric_profile_availability <- function(fit, term, scale) {
  if (fit$status != "ok") return(fit$status)
  scale_term <- if (scale == "aft") "log_sigma" else "log_shape"
  # With only current-status observations an unrestricted interior
  # likelihood gap need not persist for restricted models with free shape.
  if (is.null(fit$fixed_sigma) && term != scale_term &&
      !length(intersect(fit$problem$before, fit$problem$events))) {
    return("restricted_existence_inconclusive")
  }
  "ok"
}

.parametric_public_lr <- function(fit, term, value, scale) {
  status <- .parametric_profile_availability(fit, term, scale)
  if (status != "ok") return(list(status = status, statistic = NA_real_, p.value = NA_real_))
  if (!is.finite(value)) {
    return(list(status = "restriction_outside_numeric_range", statistic = NA_real_, p.value = NA_real_))
  }
  if (scale == "aft") return(.parametric_lr(fit, stats::setNames(value, term), allow_intercept = TRUE))
  if (term == "log_shape") return(.parametric_lr(fit, c(log_sigma = -value)))
  raw_term <- if (term == "log_baseline_multiplier") "(Intercept)" else term
  if (!is.null(fit$fixed_sigma) || value == 0) {
    return(.parametric_lr(fit, stats::setNames(-value / fit$shape, raw_term), allow_intercept = TRUE))
  }
  # Weibull PH constraints are affine in gamma = beta_work / sigma.
  # Fixing a PH slope in the original AFT coordinates would fix the
  # wrong quantity when the Weibull scale is estimated.
  problem <- fit$problem
  p <- ncol(problem$x)
  index <- match(raw_term, colnames(problem$x))
  start <- fit$working$theta
  start[seq_len(p)] <- exp(-start[p + 1L]) * start[seq_len(p)]
  if (index == 1L) {
    J <- .parametric_intercept_transform(problem, length(start))
    start[1L] <- -value
  } else {
    J <- NULL
    j <- index - 1L
    start[index] <- (-value * problem$spread[j]) * problem$magnitude[j]
  }
  .parametric_restricted_lr(fit, start, index, NULL, .parametric_gamma_likelihood, J)
}

confint.survic_parametric <- function(object, parm, level = .95,
                                      method = c("profile", "wald"),
                                      scale = c("aft", "ph"), ...) {
  .turnbull_summary_dots(...)
  method <- match.arg(method)
  scale <- .parametric_public_scale(object, scale)
  estimates <- .parametric_public_coefficients(object, scale)
  if (missing(parm)) parm <- names(estimates)[seq_len(ncol(object$problem$x))]
  if (is.numeric(parm) && !is.complex(parm) && is.null(dim(parm)) &&
      all(is.finite(parm) & parm == trunc(parm) & parm >= 1 & parm <= length(estimates))) {
    parm <- names(estimates)[parm]
  }
  if (!is.character(parm) || !is.null(dim(parm)) || anyNA(parm) ||
      any(!parm %in% names(estimates))) stop("Unknown confidence interval parameter.", call. = FALSE)
  inference <- .parametric_inference(object, level)[[scale]]
  cols <- c("lower", "upper")
  interval <- matrix(NA_real_, length(parm), 2L, dimnames = list(parm, cols))
  endpoint_status <- matrix(object$status, length(parm), 2L, dimnames = dimnames(interval))
  if (!is.null(inference)) endpoint_status[] <- inference$status
  if (identical(inference$status, "ok")) {
    for (i in seq_along(parm)) {
      term <- parm[i]
      wald <- inference$wald[term, ]
      if (method == "wald") {
        interval[i, ] <- wald[cols]
        next
      }
      status <- .parametric_profile_availability(object, term, scale)
      endpoint_status[i, ] <- status
      if (status != "ok") next
      profile <- .parametric_profile_limits(wald[["estimate"]], wald[["se"]], level, 14L,
        function(value) .parametric_public_lr(object, term, value, scale))
      interval[i, ] <- profile$interval
      endpoint_status[i, ] <- profile$endpoint_status
    }
  }
  attr(interval, "status") <- endpoint_status
  attr(interval, "method") <- if (method == "profile") "profile_lr_chisq" else
    "normal_observed_information_wald"
  attr(interval, "scale") <- scale
  attr(interval, "level") <- level
  .survic_confint(interval)
}

.parametric_print_header <- function(call, family, n, scale, loglik, diagnostics, digits, details) {
  .turnbull_print_args(digits, details = details)
  cat("Interval-censored parametric survival regression\n")
  cat("Distribution:", family, " | Observations:", n, " | Scale:", toupper(scale), "\n")
  cat("Call:\n")
  print(call)
  if (diagnostics$status == "ok") {
    cat("Fit: converged | Log-likelihood:", .survic_number(loglik, digits), "\n")
  } else cat("Results unavailable:", .survic_readable_status(diagnostics$status), "\n")
  cat("MLE existence:", .survic_readable_status(diagnostics$existence$status), "\n")
  if (details) cat("Existence diagnostic:", diagnostics$existence$reason, "\n")
}

print.survic_parametric <- function(x, scale = c("aft", "ph"), digits = 5L, ..., details = FALSE) {
  .turnbull_summary_dots(...)
  scale <- .parametric_public_scale(x, scale)
  .parametric_print_header(x$call, x$family, nrow(x$problem$x), scale, x$loglik, x, digits, details)
  .survic_print_cases(x)
  if (x$status == "ok") {
    cat(toupper(scale), " coefficients:\n", sep = "")
    beta <- coef.survic_parametric(x, scale)
    print(stats::setNames(.survic_number(beta, digits), names(beta)), quote = FALSE)
    cat("AFT scale (sigma):", .survic_number(x$sigma, digits), "\n")
  }
  if (details && length(x$working$score)) {
    cat("Scaled score norm:", .survic_number(x$working$score, digits), "\n")
  }
  invisible(x)
}

summary.survic_parametric <- function(object, scale = c("aft", "ph"), level = .95,
                                      interval = c("profile", "wald"), ...) {
  .turnbull_summary_dots(...)
  scale <- .parametric_public_scale(object, scale)
  interval <- match.arg(interval)
  estimates <- coef.survic_parametric(object, scale, include_scale = TRUE)
  terms <- names(estimates)
  ci <- confint.survic_parametric(object, terms, level, interval, scale)
  variance <- vcov.survic_parametric(object, scale)
  tests <- lapply(terms, function(term) .parametric_public_lr(object, term, 0, scale))
  ratio <- exp(cbind(estimates, ci))
  ratio[1L, ] <- NA_real_
  if (is.null(object$fixed_sigma)) ratio[length(terms), ] <- NA_real_
  colnames(ratio) <- paste0(if (scale == "aft") "time_ratio" else "hazard_ratio",
                           c("", "_lower", "_upper"))
  tab <- data.frame(estimate = estimates, se_observed = sqrt(diag(variance)),
                    lower = ci[, 1L], upper = ci[, 2L], ratio,
                    lr = vapply(tests, function(x) x$statistic, 0),
                    p.value_lr = vapply(tests, function(x) x$p.value, 0),
                    lr_status = vapply(tests, function(x) x$status, ""),
                    lower_status = attr(ci, "status")[, 1L],
                    upper_status = attr(ci, "status")[, 2L], check.names = FALSE)
  result <- structure(list(call = object$call, family = object$family, n = stats::nobs(object),
                 scale = scale, loglik = object$loglik, coefficients = tab,
                 sigma = if (object$status == "ok") object$sigma else NA_real_,
                 inference = list(se = "observed_information", test = "profile_lr_chisq",
                                  interval = attr(ci, "method"), level = level),
                 diagnostics = list(status = object$status, existence = object$existence,
                                    numerical_status = object$numerical_status,
                                    optimizer_status = object$working$status,
                                    score = object$working$score,
                                    evaluations = object$evaluations,
                                    covariance_status = attr(variance, "status", exact = TRUE)),
                 aic = stats::AIC(object), bic = stats::BIC(object)),
            class = "summary_survic_parametric")
  .survic_attach_cases(result, attr(object, "analysis_sample", exact = TRUE))
}

print.summary_survic_parametric <- function(x, digits = 5L, ..., details = FALSE) {
  .turnbull_summary_dots(...)
  .parametric_print_header(x$call, x$family, x$n, x$scale, x$loglik, x$diagnostics, digits, details)
  .survic_print_cases(x)
  if (length(x$aic) && is.finite(x$aic) && is.finite(x$bic)) {
    cat("AIC:", .survic_number(x$aic, digits), "  BIC:", .survic_number(x$bic, digits), "\n")
  }
  cat("Standard errors: observed information\n")
  cat("Tests: profile likelihood ratio (chi-squared)\n")
  cat(format(100 * x$inference$level), "% intervals: ",
      if (x$inference$interval == "profile_lr_chisq") "profile likelihood ratio" else
        "Wald (observed information)", "\n", sep = "")
  estimates <- x$coefficients
  display <- estimates[seq_len(ncol(estimates) - 3L)]
  display$p.value_lr <- .survic_lr_p_display(estimates$p.value_lr, estimates$lr, digits)
  hidden <- if (details) rep(FALSE, nrow(estimates)) else
    row.names(estimates) %in% c("(Intercept)", "log_baseline_multiplier", "log_sigma", "log_shape")
  display$lr <- .survic_number(estimates$lr, digits)
  display$lr[hidden] <- display$p.value_lr[hidden] <- ""
  pairs <- list(c("lower", "upper"),
                c("time_ratio_lower", "time_ratio_upper"),
                c("hazard_ratio_lower", "hazard_ratio_upper"))
  print(.survic_display_table(display, digits, pairs), right = TRUE)
  if (any(startsWith(display$p.value_lr, "exp("), na.rm = TRUE)) {
    cat("p-values shown as exp(log(p)) are positive and underflow in double precision.\n")
  }
  states <- unique(c(estimates$lr_status[!hidden], estimates$lower_status, estimates$upper_status))
  states <- setdiff(c(states, x$diagnostics$covariance_status), "ok")
  if (length(states)) cat("Unavailable inference:", paste(states, collapse = ", "), "\n")
  if (details && length(x$diagnostics$score)) {
    cat("Scaled score norm:", .survic_number(x$diagnostics$score, digits), "\n")
  }
  invisible(x)
}
