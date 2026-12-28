# Shared numerical optimizer. For a restricted model keep selected working
# coefficients fixed and optimize the remaining coordinates.
.parametric_optimize <- function(problem, start, log_sigma, free, tol, maxit,
                          likelihood = .parametric_weibull_likelihood) {
  count <- 0L
  current <- NULL
  previous <- NULL
  evaluate <- function(value) {
    if (identical(value, previous)) return(current)
    previous <<- value
    theta <- start
    theta[free] <- value
    count <<- count + 1L
    current <<- likelihood(problem, theta, log_sigma)
    current
  }
  n <- length(union(problem$before, problem$events))
  objective <- function(v) -evaluate(v)$loglik / n
  gradient <- function(v) {
    score <- evaluate(v)$score
    if (is.null(score)) rep(NA_real_, length(free)) else -score[free] / n
  }
  fit <- if (!length(free)) list(par = numeric(), convergence = 0L) else
    tryCatch(stats::optim(start[free], objective, gradient, method = "BFGS",
                          control = list(reltol = 1e-13, maxit = maxit)), error = identity)
  if (inherits(fit, "error")) {
    return(list(theta = start, status = "optimizer_error", loglik = -Inf,
                evaluations = count, message = conditionMessage(fit)))
  }
  theta <- start
  theta[free] <- fit$par
  evaluate_all <- function(theta) {
    count <<- count + 1L
    likelihood(problem, theta, log_sigma, information = TRUE)
  }
  value <- evaluate_all(theta)
  score_norm <- function(value) max(c(0, abs(value$score[free]))) / n
  # A local Newton correction is useful when BFGS stops on likelihood
  # rounding. Keep it only if the score improves and the likelihood holds.
  for (j in seq_len(4L)) {
    if (value$status != "ok" || score_norm(value) <= tol ||
        any(!is.finite(value$information))) break
    U <- tryCatch(chol(value$information[free, free, drop = FALSE]), error = identity)
    if (inherits(U, "error")) break
    step <- backsolve(U, forwardsolve(t(U), value$score[free]))
    trial <- theta
    trial[free] <- trial[free] + step
    corrected <- evaluate_all(trial)
    rounding <- 16 * .Machine$double.eps * max(1, abs(value$loglik))
    if (corrected$status != "ok" || corrected$loglik < value$loglik - rounding ||
        score_norm(corrected) >= score_norm(value)) break
    theta <- trial
    value <- corrected
  }
  score <- if (value$status == "ok") score_norm(value) else Inf
  info <- if (value$status == "ok") value$information[free, free, drop = FALSE] else NULL
  eig <- if (value$status == "ok" && all(is.finite(info))) {
    if (length(free)) eigen(info, symmetric = TRUE, only.values = TRUE)$values else Inf
  } else NA_real_
  status <- if (value$status != "ok") value$status else if (score > tol) {
    "score_not_converged"
  } else if (anyNA(eig) || min(eig) <= sqrt(.Machine$double.eps) * max(eig) && length(free)) {
    "weak_information"
  } else "ok"
  list(theta = theta, status = status, value = value, loglik = value$loglik,
       score = score, eigenvalues = eig, optimizer_code = fit$convergence, evaluations = count)
}

# Evaluate the same likelihood in (gamma, q), gamma = beta / sigma.
# The information needs the second derivatives of beta = exp(q) * gamma.
.parametric_gamma_likelihood <- function(problem, theta, log_sigma, information = FALSE) {
  j <- seq_len(ncol(problem$x))
  scale_index <- length(j) + 1L
  q <- theta[scale_index]
  sigma <- exp(q)
  beta <- sigma * theta[j]
  value <- .parametric_weibull_likelihood(problem, c(beta, q), information = information)
  if (value$status != "ok") return(value)
  jacobian <- diag(c(rep(sigma, length(j)), 1))
  jacobian[j, scale_index] <- beta
  score <- value$score
  value$score <- drop(crossprod(jacobian, score))
  if (information) {
    info <- crossprod(jacobian, value$information %*% jacobian)
    mixed <- sigma * score[j]
    info[j, scale_index] <- info[j, scale_index] - mixed
    info[scale_index, j] <- info[scale_index, j] - mixed
    info[scale_index, scale_index] <- info[scale_index, scale_index] - sum(beta * score[j])
    value$information <- info
  }
  value
}

.parametric_recover_gamma <- function(problem, original, tol, maxit) {
  j <- seq_len(ncol(problem$x))
  start <- original$theta
  scale_index <- length(start)
  start[j] <- exp(-start[scale_index]) * start[j]
  attempt <- .parametric_optimize(problem, start, NULL, seq_along(start), tol, maxit,
                           likelihood = .parametric_gamma_likelihood)
  result <- list(status = attempt$status, evaluations = attempt$evaluations)
  if (attempt$status != "ok") return(result)

  theta <- attempt$theta
  theta[j] <- exp(theta[scale_index]) * theta[j]
  value <- .parametric_weibull_likelihood(problem, theta, information = TRUE)
  result$evaluations <- result$evaluations + 1L
  result$status <- "native_check_failed"
  if (value$status != "ok" || any(!is.finite(value$information))) return(result)
  n <- length(union(problem$before, problem$events))
  score <- max(abs(value$score)) / n
  eigenvalues <- eigen(value$information, symmetric = TRUE, only.values = TRUE)$values
  allowance <- 16 * .Machine$double.eps * max(1, abs(original$loglik))
  if (score > tol || min(eigenvalues) <= sqrt(.Machine$double.eps) * max(eigenvalues) ||
      value$loglik < original$loglik - allowance) return(result)
  result$status <- "recovered"
  result$fit <- list(theta = theta, status = "ok", value = value, loglik = value$loglik,
                     score = score, eigenvalues = eigenvalues,
                     optimizer_code = attempt$optimizer_code, evaluations = result$evaluations)
  result
}

.parametric_information_status <- function(fit) {
  if (fit$status != "weak_information") return(fit$status)
  eig <- fit$eigenvalues
  if (anyNA(eig)) return("information_outside_numeric_range")
  if (min(eig) < -sqrt(.Machine$double.eps) * max(abs(eig))) return("indefinite_information")
  if (min(eig) <= 0) return("singular_information")
  fit$status
}
