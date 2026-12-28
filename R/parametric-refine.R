# Finish an unrestricted Weibull fit in native working coordinates. The
# score and information both correspond to the sum of log probabilities.
.parametric_refine_weibull <- function(problem, fit, tol,
                                       likelihood = .parametric_weibull_likelihood) {
  result <- list(fit = fit, status = "unsafe", evaluations = 0L, accepted = 0L)
  p <- ncol(problem$x)
  if (fit$status != "ok" || length(fit$theta) != p + 1L ||
      any(!is.finite(fit$theta))) return(result)

  # A unit change in log_sigma is a relative change in the Weibull scale.
  scale <- c(pmax(1, abs(fit$theta[seq_len(p)])), 1)
  relative_size <- function(step) max(abs(step) / scale)
  eps <- .Machine$double.eps
  correction <- function(value, eigenvalues = NULL) {
    info <- value$information
    score <- value$score
    if (value$status != "ok" || !is.finite(value$loglik) ||
        length(score) != p + 1L || !identical(dim(info), c(p + 1L, p + 1L)) ||
        any(!is.finite(score)) || any(!is.finite(info)) ||
        max(abs(info - t(info))) > 8 * eps * max(abs(info))) return(NULL)

    tryCatch({
      if (is.null(eigenvalues)) {
        eigenvalues <- eigen(info, symmetric = TRUE, only.values = TRUE)$values
      }
      # Use the same regular-information screen as the existing optimizer.
      if (any(!is.finite(eigenvalues)) || max(eigenvalues) <= 0 ||
          min(eigenvalues) <= sqrt(eps) * max(eigenvalues)) return(NULL)
      U <- chol(info)
      step <- backsolve(U, forwardsolve(t(U), score))
      if (any(!is.finite(step))) return(NULL)
      list(step = step, eigenvalues = eigenvalues)
    }, error = function(e) NULL)
  }

  current <- correction(fit$value, fit$eigenvalues)
  if (is.null(current)) return(result)
  if (relative_size(current$step) <= max(tol, sqrt(eps))) {
    result$status <- "negligible"
    return(result)
  }

  n <- length(union(problem$before, problem$events))
  location <- .parametric_location_jacobian(problem)
  original <- fit$loglik
  allowance <- 16 * eps * max(1, abs(original))
  # At most two corrections and three trial lengths per correction. Once
  # activated, the second step can improve the evaluated information even
  # when the first step has already made the parameter correction small.
  for (iteration in seq_len(2L)) {
    accepted <- FALSE
    for (fraction in c(1, 0.5, 0.25)) {
      theta <- fit$theta + fraction * current$step
      q <- theta[p + 1L]
      if (any(!is.finite(theta)) || !is.finite(exp(abs(q))) ||
          any(!is.finite(location %*% theta[seq_len(p)])) ||
          identical(theta, fit$theta)) next

      result$evaluations <- result$evaluations + 1L
      value <- likelihood(problem, theta, information = TRUE)
      trial <- correction(value)
      if (is.null(trial) || value$loglik < max(original, fit$loglik) - allowance) next
      score <- max(abs(value$score)) / n
      if (score > tol || relative_size(trial$step) >
          (1 - 0.5 * fraction) * relative_size(current$step)) next

      fit$theta <- theta
      fit$value <- value
      fit$loglik <- value$loglik
      fit$score <- score
      fit$eigenvalues <- trial$eigenvalues
      current <- trial
      result$accepted <- result$accepted + 1L
      accepted <- TRUE
      break
    }
    if (!accepted || !any(current$step != 0)) break
  }
  result$status <- if (result$accepted) "refined" else "rejected"
  if (result$accepted) {
    fit$evaluations <- fit$evaluations + result$evaluations
    result$fit <- fit
  }
  result
}
