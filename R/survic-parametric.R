# Internal matrix interface. Build the prepared problem before fitting.
.survic_parametric <- function(left, right, z = NULL,
                               family = c("weibull", "exponential", "lognormal", "loglogistic"),
                               fixed_sigma = NULL, tol = 1e-8, maxit = 500L) {
  problem <- .parametric_problem(left, right, z)
  .parametric_fit(problem, match.arg(family), fixed_sigma, tol, maxit)
}

.parametric_is_symmetric <- function(family) family %in% c("lognormal", "loglogistic")

.parametric_likelihood <- function(family) {
  if (!.parametric_is_symmetric(family)) return(.parametric_weibull_likelihood)
  force(family)
  function(problem, theta, log_sigma, information = FALSE) {
    .parametric_symmetric_likelihood(problem, theta, log_sigma, information, family)
  }
}

.parametric_fit <- function(problem, family = c("weibull", "exponential", "lognormal", "loglogistic"),
                    fixed_sigma = NULL,
                    tol = 1e-8, maxit = 500L) {
  family <- match.arg(family)
  symmetric <- .parametric_is_symmetric(family)
  scalar <- function(x) is.numeric(x) && !is.complex(x) && length(x) == 1L &&
    is.finite(x) && x > 0
  if (!scalar(tol) || !scalar(maxit) || maxit != trunc(maxit) || maxit > .Machine$integer.max) {
    stop("Invalid optimizer controls.")
  }
  if (!is.null(fixed_sigma) && (!scalar(fixed_sigma) || family == "exponential" && fixed_sigma != 1)) {
    stop("fixed_sigma must be positive and equal to one for the exponential family.")
  }
  if (family == "exponential") fixed_sigma <- 1
  log_sigma <- if (is.null(fixed_sigma)) NULL else log(fixed_sigma)
  out <- list(problem = problem, family = family, fixed_sigma = fixed_sigma,
              tol = tol, maxit = maxit, loglik = NA_real_)
  out$existence <- .parametric_existence(problem, is.null(log_sigma), symmetric)
  boundary_check <- out$existence$boundary_check
  out$existence$boundary_check <- NULL
  provisional <- symmetric && out$existence$status == "existence_inconclusive"
  if (symmetric) out$numerical_status <- "not_attempted"
  if (out$existence$status != "finite" && is.null(boundary_check) && !provisional) {
    out$status <- out$existence$status
    return(out)
  }
  if (symmetric) {
    problem <- .parametric_time_problem(problem)
    out$problem <- problem
    if (!is.null(log_sigma)) log_sigma <- log_sigma - log(problem$time_scale)
  }

  p <- ncol(problem$x)
  location <- c(problem$start, numeric(p - 1L))
  starts <- if (is.null(log_sigma)) lapply(log(c(1, .65, 1.5)), function(q) c(location, q)) else
    list(location)
  kernel <- .parametric_likelihood(family)
  runs <- lapply(starts, function(t) {
    .parametric_optimize(problem, t, log_sigma, seq_along(t), tol, maxit, kernel)
  })
  likelihood <- vapply(runs, function(x) x$loglik, 0)
  if (all(!is.finite(likelihood))) {
    if (symmetric) out$numerical_status <- "optimization_failed"
    status <- if (provisional) out$existence$status else "optimization_failed"
    return(c(out, list(status = status, starts = runs)))
  }
  best <- which.max(likelihood)
  allowance <- 16 * .Machine$double.eps * max(1, abs(likelihood[best]))
  regular <- which(vapply(runs, function(x) x$status == "ok", FALSE) &
                     likelihood >= likelihood[best] - allowance)
  if (length(regular)) best <- regular[which.max(likelihood[regular])]
  fit <- runs[[best]]
  if (!is.null(boundary_check)) {
    bounds <- .parametric_shape_zero_gap(problem, boundary_check, fit$theta)
    out$existence$bounds <- bounds
    if (is.null(bounds) || bounds$interior_lower <= bounds$shape_zero_upper) {
      out$status <- out$existence$status
      return(out)
    }
    out$existence$status <- "finite"
    out$existence$reason <- "verified_likelihood_gap_at_shape_zero"
  }
  recovery_evaluations <- 0L
  if (!symmetric && is.null(log_sigma) && fit$status == "score_not_converged") {
    recovery <- .parametric_recover_gamma(problem, fit, tol, maxit)
    out$recovery <- list(status = recovery$status, original_score = fit$score,
                         original_loglik = fit$loglik, evaluations = recovery$evaluations)
    recovery_evaluations <- recovery$evaluations
    if (recovery$status == "recovered") fit <- recovery$fit
  }
  refinement_evaluations <- 0L
  if (family == "weibull" && is.null(log_sigma) && out$existence$status == "finite" &&
      fit$status == "ok") {
    refined <- .parametric_refine_weibull(problem, fit, tol)
    fit <- refined$fit
    refinement_evaluations <- refined$evaluations
  }
  q <- if (is.null(log_sigma)) fit$theta[p + 1L] else log_sigma
  J <- .parametric_location_jacobian(problem)
  location <- drop(J %*% fit$theta[seq_len(p)])
  if (symmetric) {
    location <- problem$time_scale * location
    location[1L] <- location[1L] + log(problem$time_anchor)
    q <- if (is.null(fixed_sigma)) q + log(problem$time_scale) else log(fixed_sigma)
    out$numerical_status <- .parametric_information_status(fit)
  }
  names(location) <- colnames(problem$x)
  out$loglik <- fit$loglik
  out$status <- if (provisional) out$existence$status else if (symmetric) out$numerical_status else fit$status
  if ((!symmetric || out$status == "ok") &&
      (any(!is.finite(location)) || symmetric && (!is.finite(exp(q)) || exp(q) <= 0))) {
    out$status <- "original_scale_unavailable"
  }
  out$working <- fit
  out$location <- location
  out$log_sigma <- q
  out$sigma <- exp(q)
  if (!symmetric) out$shape <- exp(-q)
  out$log_probability <- fit$value$log_probability
  out$evaluations <- sum(vapply(runs, function(x) x$evaluations, 0L)) +
    recovery_evaluations + refinement_evaluations
  out$starts <- data.frame(loglik = likelihood, status = vapply(runs, function(x) x$status, ""))
  out
}
