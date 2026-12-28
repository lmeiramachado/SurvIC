nobs.survic_parametric <- function(object, ...) {
  .turnbull_summary_dots(...)
  nrow(object$problem$x)
}

nobs.survic_ph <- function(object, ...) {
  .turnbull_summary_dots(...)
  if (is.null(object$problem)) length(object$log_probability) else nrow(object$problem$data)
}

logLik.survic_parametric <- function(object, ...) {
  .turnbull_summary_dots(...)
  value <- if (identical(object$status, "ok") && is.finite(object$loglik)) {
    object$loglik
  } else NA_real_
  n <- stats::nobs(object)
  df <- ncol(object$problem$x) + as.integer(is.null(object$fixed_sigma))
  structure(value, df = df, nobs = n, status = object$status, class = "logLik")
}

logLik.survic_ph <- function(object, ...) {
  .turnbull_summary_dots(...)
  value <- if (isTRUE(object$converged) && is.finite(object$loglik)) {
    object$loglik
  } else NA_real_
  # NA prevents the stats defaults from treating the baseline as costless.
  structure(value, df = NA_integer_, nobs = stats::nobs(object),
            status = object$status, class = "logLik")
}

.survic_lr_p_display <- function(p, statistic, digits) {
  # Each coefficient test in the printed regression summaries has df = 1.
  tiny <- which(p == 0 & is.finite(statistic))
  display <- .survic_number(p, digits)
  log_p <- stats::pchisq(statistic[tiny], df = 1L, lower.tail = FALSE, log.p = TRUE)
  display[tiny] <- if (length(tiny)) paste0("exp(", .survic_number(log_p, digits), ")") else character()
  display
}
