# One local Newton proposal in log positive baseline increments and internal
# coefficient coordinates. The full approved engine verifies the proposed start.
.ph_inference_retry <- function(problem, fit, tol, maxit, fixed = FALSE) {
  result <- list(status = "ineligible", fit = fit)
  if (inherits(fit, "error") || !identical(fit$diagnostics$optimizer_status,
      "stalled_no_verified_improvement") || !isTRUE(fit$diagnostics$original_scale_available) ||
      (!fixed && (.ph_inference_status(fit, tol) != "not_converged" ||
         fit$diagnostics$identification$status == "weak_identification"))) return(result)
  # The fitted object omits the design matrix. These fits use the approved
  # default rescaling and the problem retains that same design.
  scaling <- problem$scaling
  if (!identical(scaling[names(fit$scaling)], fit$scaling)) {
    return(list(status = "incompatible_scaling", fit = fit))
  }
  working <- problem
  working$z <- scaling$design
  increments <- fit$internal$baseline$increment[seq_len(problem$finite_count)]
  gamma <- fit$internal$beta
  active <- which(increments > 0)
  p <- if (fixed) 0L else length(gamma)
  coef_ix <- length(active) + seq_len(p)
  dim_free <- length(active) + p
  if (!dim_free || dim_free > 64L) return(list(status = "outside_budget", fit = fit))
  evaluate <- function(v) {
    inc <- increments
    inc[active] <- increments[active] * exp(v[seq_along(active)])
    b <- if (fixed) gamma else gamma + v[coef_ix]
    val <- .ph_likelihood(working, inc, b)
    if (val$status != "ok") stop(val$status)
    list(loglik = val$loglik, inc = inc, b = b,
         score = c(val$gradient_base[active] * inc[active], if (!fixed) val$gradient_beta))
  }
  propose <- function() {
    zero <- numeric(dim_free)
    base <- evaluate(zero)
    info <- stats::optimHess(zero, function(v) -evaluate(v)$loglik,
                      function(v) -evaluate(v)$score, control = list(ndeps = rep(1e-4, dim_free)))
    U <- chol(info)
    delta <- backsolve(U, forwardsolve(t(U), base$score))
    for (k in 0:4) {
      trial <- evaluate(delta / 2^k)
      # Tolerance covers a comparison of rounded totals, never a relaxation of KKT.
      budget <- 32 * .Machine$double.eps * max(1, abs(fit$loglik))
      if (trial$loglik < fit$loglik - budget) next
      b <- if (fixed) fit$beta else .ph_beta_unrotated(trial$b, scaling) / scaling$scale
      inc <- .ph_shift_hazard(trial$inc, -.ph_shift(b, scaling))
      checked <- .ph_fit(problem, beta = b, increments = inc, fixed_beta = fixed,
                                      tol = tol, maxit = maxit)
      eligible <- if (fixed) isTRUE(checked$converged) && identical(checked$beta, fit$beta) else
        identical(.ph_inference_status(checked, tol), "ok") && checked$beta_residual <= tol
      if (eligible && checked$diagnostics$feasible_internal && checked$diagnostics$original_scale_available &&
          is.finite(checked$loglik) && checked$loglik >= fit$loglik - budget &&
          checked$kkt_residual <= tol) return(list(status = "recovered", fit = checked))
      # One verified engine restart per draw.
      return(list(status = "restart_rejected", fit = fit, attempted = checked))
    }
    list(status = "no_acceptable_proposal", fit = fit)
  }
  run <- .ph_inference_capture(propose())
  if (inherits(run$value, "error")) return(list(status = "retry_error", fit = fit,
    reason = conditionMessage(run$value), warnings = run$warnings))
  c(run$value, list(warnings = run$warnings))
}
