# The fixed-beta likelihood is maximised over the whole baseline at every
# new point. A cached result retains its own KKT and evaluation diagnostics.
.ph_profile <- function(state, beta) {
  if (state$status != "ok") return(list(status = "original_unavailable", original = state$status))
  if (!is.numeric(beta) || is.complex(beta) || !is.null(dim(beta)) ||
      length(beta) != length(state$fit$beta) ||
      any(!is.finite(beta))) stop("Supply all finite coefficients in fitted order.")
  key <- paste(sprintf("%a", beta), collapse = ":")
  if (exists(key, state$profiles, inherits = FALSE)) return(get(key, state$profiles))
  run <- .ph_inference_capture(.ph_fit(state$problem, beta = beta, fixed_beta = TRUE,
                                        tol = state$tol, maxit = state$maxit))
  initial <- run$value
  retry <- .ph_inference_retry(state$problem, initial, state$tol, state$maxit, fixed = TRUE)
  fit <- retry$fit
  out <- if (inherits(fit, "error")) {
    list(status = "profile_error", message = conditionMessage(fit))
  } else {
    score <- fit$original_gradient$beta
    usable <- fit$converged && fit$kkt_residual <= state$tol &&
      is.finite(fit$loglik) && length(score) == length(beta) && all(is.finite(score))
    list(status = if (usable) "ok" else "profile_unavailable", loglik = fit$loglik,
         beta = fit$beta, score = score, kkt = fit$kkt_residual, evaluations = fit$evaluations,
         optimizer_status = fit$diagnostics$optimizer_status, baseline = fit$baseline)
  }
  out$recovery <- retry$status
  if (!inherits(initial, "error")) {
    out$initial_kkt <- initial$kkt_residual
    out$initial_optimizer_status <- initial$diagnostics$optimizer_status
  }
  out$recovery_reason <- retry$reason
  out$warnings <- c(run$warnings, retry$warnings)
  assign(key, out, state$profiles)
  out
}

.ph_lr <- function(state, null = rep(0, ncol(state$problem$z)), index = seq_along(null)) {
  result <- list(status = "original_unavailable", original_status = state$status,
                 statistic = NA_real_, p.value = NA_real_)
  if (state$status != "ok") return(result)
  center <- state$fit$beta
  p <- length(center)
  index <- .ph_inference_index(index, state$fit)
  if (!is.numeric(null) || is.complex(null) || !is.null(dim(null)) ||
      length(null) != length(index) || any(!is.finite(null))) {
    stop("Supply one finite null value per tested coefficient.")
  }
  result$df <- length(index)
  free <- setdiff(seq_len(p), index)
  scale <- state$fit$scaling$scale
  beta <- center
  beta[index] <- null
  evaluate <- function(theta) {
    beta[free] <- theta / scale[free]
    .ph_profile(state, beta)
  }
  result$nuisance <- NULL
  if (length(free)) {
    objective <- function(theta) {
      value <- evaluate(theta)
      if (value$status == "ok") -value$loglik else Inf
    }
    gradient <- function(theta) {
      value <- evaluate(theta)
      if (value$status == "ok") -value$score[free] / scale[free] else rep(NA_real_, length(free))
    }
    outer <- .ph_inference_capture(stats::optim(center[free] * scale[free], objective, gradient,
                                     method = "BFGS", control = list(reltol = 1e-12, maxit = 100L)))
    optim <- outer$value
    result$nuisance <- outer
    result$status <- "nuisance_unavailable"
    if (inherits(optim, "error")) return(result)
    restricted <- evaluate(optim$par)
    result$restricted <- restricted
    if (restricted$status != "ok" || optim$convergence != 0L ||
        max(abs(restricted$score[free] / scale[free])) > 1e-4) return(result)
  } else restricted <- evaluate(numeric())
  result$restricted <- restricted
  reference <- .ph_profile(state, center)
  result$reference <- reference
  result$status <- "profile_unavailable"
  if (restricted$status != "ok" || reference$status != "ok") return(result)
  upper <- max(state$fit$loglik, reference$loglik)
  gap <- upper - restricted$loglik
  result$status <- "negative_lr"
  if (gap < -32 * .Machine$double.eps * max(1, abs(upper))) return(result)
  result$statistic <- 2 * max(0, gap)
  if (!is.finite(result$statistic)) {
    result$statistic <- NA_real_
    result$status <- "lr_outside_numeric_range"
    return(result)
  }
  result$p.value <- stats::pchisq(result$statistic, df = result$df, lower.tail = FALSE)
  result$status <- "ok"
  result
}

.ph_profile_ci <- function(state, index = 1L, level = 0.95) {
  level <- .ph_inference_level(level)
  if (state$status != "ok") return(list(status = "original_unavailable", original = state$status))
  index <- .ph_inference_index(index, state$fit)
  if (length(index) != 1L) stop("Profile inversion is pointwise for one coefficient.")
  center <- unname(state$fit$beta[index])
  scale <- state$fit$scaling$scale[index]
  cutoff <- stats::qchisq(level, df = 1L)
  statistic <- function(delta) {
    candidate <- center + delta / scale
    if (!is.finite(candidate)) stop("coefficient_outside_numeric_range")
    test <- .ph_lr(state, candidate, index)
    if (test$status != "ok") stop(test$status)
    test$statistic
  }
  endpoint <- function(side) {
    inner <- 0
    last <- 0
    for (j in 0:11) {
      outer <- side * 0.125 * 2^j
      value <- statistic(outer)
      if (value + 1e-6 < last) stop("nonmonotone_profile")
      if (value >= cutoff) {
        root <- stats::uniroot(function(x) statistic(x) - cutoff, sort(c(inner, outer)), tol = 1e-6)$root
        if (abs(statistic(root) - cutoff) > 1e-3) stop("inversion_residual")
        return(center + root / scale)
      }
      inner <- outer
      last <- value
    }
    stop(if (last <= 1e-6) "flat_profile_unresolved" else "no_bracket")
  }
  ends <- lapply(c(lower = -1, upper = 1), function(side) tryCatch(endpoint(side), error = identity))
  status <- vapply(ends, function(x) if (inherits(x, "error")) conditionMessage(x) else "ok", "")
  limits <- vapply(ends, function(x) if (inherits(x, "error")) NA_real_ else x, 0)
  list(status = if (all(status == "ok")) "ok" else "inversion_unavailable", endpoints = status,
       coefficient = limits, level = level)
}

.ph_confint <- function(state, index = seq_along(state$fit$beta), level = 0.95,
                        method = c("profile", "wald"), bootstrap = NULL) {
  method <- match.arg(method)
  level <- .ph_inference_level(level)
  index <- .ph_inference_index(index, state$fit)
  blank <- matrix(NA_real_, length(index), 2L,
                  dimnames = list(names(state$fit$beta)[index], c("lower", "upper")))
  endpoints <- blank
  endpoints[] <- "original_unavailable"
  limits <- blank
  if (state$status == "ok" && method == "profile") {
    for (j in seq_along(index)) {
      ci <- .ph_profile_ci(state, index[j], level)
      limits[j, ] <- ci$coefficient
      endpoints[j, ] <- ci$endpoints
    }
  }
  if (state$status == "ok" && method == "wald") {
    endpoints[] <- "bootstrap_unavailable"
    if (identical(bootstrap$status, "ok")) {
      beta <- state$fit$beta[index]
      se <- bootstrap$se[names(beta)]
      radius <- stats::qnorm((1 - level) / 2, lower.tail = FALSE) * se
      usable <- which(is.finite(radius) & radius > 0)
      limits[usable, ] <- cbind(beta - radius, beta + radius)[usable, , drop = FALSE]
      endpoints[usable, ] <- "ok"
    }
  }
  endpoints[is.infinite(limits)] <- "coefficient_outside_numeric_range"
  limits[is.infinite(limits)] <- NA_real_
  hr <- exp(limits)
  hr_status <- endpoints
  outside <- which(is.infinite(hr) | hr == 0)
  hr[outside] <- NA_real_
  hr_status[outside] <- "hazard_ratio_outside_numeric_range"
  list(coefficient = limits, hazard_ratio = hr, endpoints = endpoints,
       hazard_ratio_status = hr_status, original_status = state$status, level = level,
       method = if (method == "profile") "profile_lr_chisq" else "normal_bootstrap_wald")
}
