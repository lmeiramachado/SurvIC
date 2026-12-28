# The free scale coordinate is log sigma in AFT and log shape in PH.
# The PH intercept is the log cumulative baseline multiplier.
.parametric_inference <- function(fit, level = .95) {
  if (!is.numeric(level) || is.complex(level) || length(level) != 1L ||
      !is.finite(level) || level <= 0 || level >= 1) stop("Invalid confidence level.")
  if (fit$status != "ok") return(list(status = fit$status))
  beta <- fit$location
  p <- length(beta)
  varying <- is.null(fit$fixed_sigma)
  symmetric <- .parametric_is_symmetric(fit$family)
  information <- fit$working$value$information
  V <- chol2inv(chol(information))
  J <- diag(p + varying)
  J[seq_len(p), seq_len(p)] <- .parametric_location_jacobian(fit$problem)
  if (symmetric) J[seq_len(p), seq_len(p)] <- fit$problem$time_scale * J[seq_len(p), seq_len(p)]
  if (varying) beta <- c(beta, log_sigma = fit$log_sigma)
  results <- function(beta, transform) {
    covariance <- transform %*% V %*% t(transform)
    dimnames(covariance) <- list(names(beta), names(beta))
    if (any(!is.finite(beta)) || any(!is.finite(covariance)) || any(diag(covariance) <= 0)) {
      return(list(status = "covariance_outside_numeric_range"))
    }
    se <- sqrt(diag(covariance))
    z <- beta / se
    critical <- stats::qnorm((1 - level) / 2, lower.tail = FALSE)
    list(status = "ok", covariance = covariance,
         wald = cbind(estimate = beta, se = se, z = z, p = 2 * stats::pnorm(-abs(z)),
                      lower = beta - critical * se, upper = beta + critical * se))
  }
  aft <- results(beta, J)
  if (symmetric) {
    out <- list(status = aft$status, aft = aft, level = level,
                information_working = information, jacobian_aft = J)
    if (varying && aft$status == "ok") {
      scale <- aft$wald["log_sigma", ]
      out$sigma <- c(estimate = fit$sigma, se_delta = fit$sigma * unname(scale["se"]),
                     lower = exp(unname(scale["lower"])), upper = exp(unname(scale["upper"])))
    }
  } else {
    H <- diag(p + varying)
    H[seq_len(p), seq_len(p)] <- -fit$shape * diag(p)
    ph <- -fit$shape * fit$location
    names(ph)[1L] <- "log_baseline_multiplier"
    if (varying) {
      H[seq_len(p), p + 1L] <- fit$shape * fit$location
      H[p + 1L, p + 1L] <- -1
      ph <- c(ph, log_shape = -fit$log_sigma)
    }
    ph <- results(ph, H %*% J)
    out <- list(status = if (aft$status == "ok" && ph$status == "ok") "ok" else "scale_unavailable",
                aft = aft, ph = ph, level = level, information_working = information,
                jacobian_aft = J, jacobian_ph_from_aft = H)
  }
  # Information in physical AFT coordinates can overflow even while the
  # standardized fit and predictions remain usable.
  transform <- tryCatch(solve(J, tol = 0), error = function(e) NULL)
  if (!is.null(transform)) {
    native <- crossprod(transform, information %*% transform)
    if (all(is.finite(native))) {
      dimnames(native) <- list(names(beta), names(beta))
      out$information_aft <- native
    }
  }
  out
}

# Fix named AFT parameters and refit the remaining parameters. The original
# intercept can also be fixed for log-normal and log-logistic fits.
.parametric_lr <- function(fit, null, allow_intercept = .parametric_is_symmetric(fit$family)) {
  out <- list(status = fit$status, statistic = NA_real_, p.value = NA_real_)
  if (fit$status != "ok") return(out)
  p <- length(fit$location)
  symmetric <- .parametric_is_symmetric(fit$family)
  varying <- is.null(fit$fixed_sigma)
  coefficients <- names(fit$location)
  if (varying) coefficients <- c(coefficients, "log_sigma")
  index <- match(names(null), coefficients)
  if (!is.numeric(null) || is.complex(null) || !length(null) ||
      length(index) != length(null) || anyNA(index) || !allow_intercept && any(index == 1L) ||
      anyDuplicated(index) || any(!is.finite(null))) {
    if (symmetric) stop("Supply named finite restrictions on AFT coefficients or a free log_sigma.")
    stop("Supply named finite restrictions on slopes or a free log_sigma.")
  }
  problem <- fit$problem
  if (symmetric && varying && !((p + 1L) %in% index) &&
      !length(intersect(problem$before, problem$events))) {
    out$status <- "restricted_existence_inconclusive"
    return(out)
  }
  start <- fit$working$theta
  slopes <- index > 1L & index <= p
  # Multiplying by the within-column spread before the magnitude avoids
  # an intermediate overflow for a strongly compressed design column.
  j <- index[slopes] - 1L
  start[index[slopes]] <- (null[slopes] * problem$spread[j]) * problem$magnitude[j]
  start[index[!slopes]] <- null[!slopes]
  log_sigma <- if (varying) NULL else log(fit$fixed_sigma)
  kernel <- .parametric_likelihood(fit$family)
  intercept <- 1L %in% index
  if (symmetric) {
    start[index[slopes]] <- start[index[slopes]] / problem$time_scale
    scale <- index > p
    start[index[scale]] <- null[scale] - log(problem$time_scale)
    if (!varying) log_sigma <- log_sigma - log(problem$time_scale)
    if (intercept) start[1L] <- (null[index == 1L] - log(problem$time_anchor))/problem$time_scale
  }
  J <- if (intercept) .parametric_intercept_transform(problem, length(start)) else NULL
  .parametric_restricted_lr(fit, start, index, log_sigma, kernel, J)
}

.parametric_intercept_transform <- function(problem, n) {
  J <- diag(n)
  J[1L, seq_len(ncol(problem$x))[-1L]] <- problem$center / problem$spread
  J
}

.parametric_linear_kernel <- function(kernel, J) {
  force(kernel)
  force(J)
  function(problem, theta, log_sigma, information = FALSE) {
    value <- kernel(problem, drop(J %*% theta), log_sigma, information)
    if (value$status == "ok") {
      value$score <- drop(crossprod(J, value$score))
      if (information) value$information <- crossprod(J, value$information %*% J)
    }
    value
  }
}

.parametric_retry_weibull_intercept <- function(fit, start, free, kernel, J, original,
                                              rounding) {
  problem <- fit$problem
  p <- ncol(problem$x)
  theta <- drop(J %*% start)
  mu <- drop(problem$x %*% theta[seq_len(p)])
  distance <- max(1, abs(c(problem$L - mu[problem$before],
                           problem$R - mu[problem$events])))
  # Bound the standardized endpoint distances by one at the restart.
  # The scale remains free throughout optimization.
  q <- p + 1L
  protected <- log(distance)
  if (!is.finite(protected) || protected <= start[q]) return(original)
  start[q] <- protected
  retry <- .parametric_optimize(problem, start, NULL, free, fit$tol, fit$maxit, kernel)
  if (retry$status != "ok" || !identical(retry$theta[1L], start[1L]) ||
      retry$loglik - original$loglik < -rounding ||
      fit$loglik - retry$loglik < -rounding) return(original)
  retry$evaluations <- original$evaluations + retry$evaluations
  retry
}

.parametric_restricted_lr <- function(fit, start, index, log_sigma, kernel, J = NULL) {
  out <- list(status = fit$status, statistic = NA_real_, p.value = NA_real_)
  out$df <- length(index)
  if (any(!is.finite(start))) {
    out$status <- "restriction_outside_numeric_range"
    return(out)
  }
  likelihood <- if (is.null(J)) kernel else .parametric_linear_kernel(kernel, J)
  free <- setdiff(seq_along(start), index)
  restricted <- .parametric_optimize(fit$problem, start, log_sigma, free,
                                    fit$tol, fit$maxit, likelihood)
  rounding <- 16 * .Machine$double.eps * max(1, abs(fit$loglik))
  if (restricted$status %in% c("score_not_converged", "weak_information") && identical(fit$family, "weibull") &&
      is.null(log_sigma) && identical(index, 1L) && !is.null(J) &&
      identical(kernel, .parametric_weibull_likelihood) &&
      identical(fit$existence$reason, "bounded_interior_likelihood_superlevel") &&
      length(intersect(fit$problem$before, fit$problem$events))) {
    restricted <- .parametric_retry_weibull_intercept(fit, start, free, likelihood,
                                                    J, restricted, rounding)
  }
  if (!is.null(J)) restricted$theta <- drop(J %*% restricted$theta)
  out$restricted <- restricted
  if (restricted$status != "ok") {
    out$status <- restricted$status
    return(out)
  }
  gap <- fit$loglik - restricted$loglik
  if (gap < -rounding) {
    out$status <- "inconsistent_likelihoods"
    return(out)
  }
  out$statistic <- 2 * max(0, gap)
  out$p.value <- stats::pchisq(out$statistic, df = out$df, lower.tail = FALSE)
  out
}

.parametric_profile_interval <- function(fit, term, level = .95, max_expand = 14L) {
  terms <- colnames(fit$problem$x)
  if (!.parametric_is_symmetric(fit$family)) terms <- terms[-1L]
  if (is.null(fit$fixed_sigma)) terms <- c(terms, "log_sigma")
  if (!is.character(term) || length(term) != 1L || is.na(term) || !term %in% terms) {
    stop("Unknown profile term.")
  }
  wald <- .parametric_inference(fit, level)
  unavailable <- c(lower = NA_real_, upper = NA_real_)
  if (wald$status != "ok") return(list(status = wald$status, interval = unavailable))
  center <- unname(wald$aft$wald[term, "estimate"])
  distance <- unname(wald$aft$wald[term, "se"])
  out <- .parametric_profile_limits(center, distance, level, max_expand, function(x) {
    .parametric_lr(fit, stats::setNames(x, term))
  })
  out["sigma"] <- list(if (term == "log_sigma") exp(out$interval) else NULL)
  out
}

.parametric_profile_limits <- function(center, distance, level, max_expand, lr) {
  critical <- stats::qchisq(level, 1)
  discrepancy <- function(x) {
    value <- lr(x)
    if (value$status != "ok") return(NA_real_)
    value$statistic - critical
  }
  endpoint <- function(side) {
    for (i in seq_len(max_expand)) {
      edge <- center + side * distance * 2^(i - 1L)
      v <- discrepancy(edge)
      if (!is.finite(v)) return(list(status = "restricted_fit_unavailable", value = NA_real_))
      if (v >= 0) {
        root <- tryCatch(stats::uniroot(discrepancy, sort(c(center, edge)),
                                       f.lower = if (side < 0) v else -critical,
                                       f.upper = if (side > 0) v else -critical,
                                       tol = max(distance * 1e-8, 4 * .Machine$double.eps * abs(center))),
                         error = function(e) NULL)
        if (is.null(root) || !is.finite(root$f.root) || abs(root$f.root) > 1e-5) {
          return(list(status = "root_unverified", value = NA_real_))
        }
        return(list(status = "ok", value = root$root))
      }
    }
    list(status = "not_bracketed", value = NA_real_)
  }
  ends <- list(lower = endpoint(-1), upper = endpoint(1))
  status <- vapply(ends, function(x) x$status, "")
  result <- vapply(ends, function(x) x$value, 0)
  list(status = if (all(status == "ok")) "ok" else "profile_incomplete",
       endpoint_status = status, interval = result)
}
