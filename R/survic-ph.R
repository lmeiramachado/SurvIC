.ph_fit <- function(problem, beta = rep(0, ncol(problem$z)), increments = NULL,
                   fixed_beta = FALSE, tol = 1e-6, maxit = 500L,
                   block_maxit = 300L, rescale = TRUE, polish = TRUE) {
  flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
  if (!flag(rescale) || !flag(polish) || !flag(fixed_beta)) {
    stop("rescale, polish and fixed_beta must be logical scalars.", call. = FALSE)
  }
  original <- problem$z
  if (!is.numeric(beta) || is.complex(beta) || !is.null(dim(beta)) ||
      length(beta) != ncol(original) || any(!is.finite(beta))) {
    stop("Supply one finite coefficient per design column.", call. = FALSE)
  }
  scaling <- problem$scaling
  if (!rescale) {
    scaling$design <- original
    scaling$center[] <- 0
    scaling$scale[] <- 1
    scaling$rotation <- NULL
  }
  working <- problem
  working$z <- scaling$design
  gamma <- .ph_beta_internal(beta, scaling)
  if (any(!is.finite(gamma) | (beta != 0 & beta * scaling$scale == 0))) {
    stop("Initial coefficients are outside the range of the internal scale.", call. = FALSE)
  }
  start <- increments
  if (!is.null(start)) {
    if (!is.numeric(start) || is.complex(start) || !is.null(dim(start)) ||
        length(start) != problem$finite_count || any(!is.finite(start) | start < 0)) {
      stop("Supply one finite nonnegative increment per free baseline knot.", call. = FALSE)
    }
    start <- .ph_shift_hazard(start, .ph_shift(beta, scaling))
    if (any(!is.finite(start) | (start == 0 & increments > 0))) {
      stop("Initial increments are outside the range of the internal scale.", call. = FALSE)
    }
  }
  result <- .ph_fit_alternating(working, gamma, start, fixed_beta, tol, maxit, block_maxit)
  free <- seq_len(problem$finite_count)
  recovery <- list(reason = "not_needed", evaluations = 0L)
  status <- result$status
  if (polish && identical(status, "stalled_no_verified_improvement") &&
      result$kkt_residual > tol && result$iterations + 1L < maxit) {
    inc <- result$baseline$increment[free]
    value <- .ph_likelihood(working, inc, result$beta)
    recovery <- .ph_polish_base(working, inc, result$beta, value)
    recovery$evaluations <- recovery$evaluations + 1L
    result$evaluations <- result$evaluations + recovery$evaluations
    if (!is.null(recovery$increments)) {
      # Use the same remaining iteration budget and the same stationarity
      # tests. A certified step consumes one iteration of that budget.
      remaining <- maxit - result$iterations - 1L
      follow <- .ph_fit_alternating(working, result$beta, recovery$increments, fixed_beta,
                                    tol, remaining, block_maxit)
      follow$history$iteration <- follow$history$iteration + result$iterations + 1L
      follow$history$block[1L] <- "baseline"
      follow$history$update[1L] <- recovery$reason
      follow$history <- rbind(result$history, follow$history)
      follow$iterations <- follow$iterations + result$iterations + 1L
      follow$evaluations <- follow$evaluations + result$evaluations
      invalid <- c(
        result$diagnostics$invalid_evaluations, follow$diagnostics$invalid_evaluations)
      if (length(invalid)) {
        follow$diagnostics$invalid_evaluations <- tapply(invalid, names(invalid), sum)
      }
      result <- follow
    }
  }

  fitted_gamma <- result$beta
  unrotated <- .ph_beta_unrotated(fitted_gamma, scaling)
  fitted_beta <- unrotated / scaling$scale
  if (fixed_beta) fitted_beta <- beta
  effect_names <- colnames(original)
  if (is.null(effect_names) && ncol(original)) effect_names <- paste0("z", seq_len(ncol(original)))
  names(fitted_beta) <- effect_names
  shift <- -.ph_shift(fitted_beta, scaling)
  internal_baseline <- result$baseline
  original_scale_available <- is.finite(shift) && all(is.finite(fitted_beta)) &&
    (fixed_beta || all(fitted_beta != 0 | unrotated == 0))
  if (original_scale_available) {
    original_inc <- .ph_shift_hazard(internal_baseline$increment, shift)
    free_nonzero <- free[internal_baseline$increment[free] > 0]
    original_scale_available <- all(is.finite(original_inc[free])) &&
      all(original_inc[free_nonzero] > 0) &&
      all(is.finite(cumsum(original_inc[free])))
  }

  structural <- if (!fixed_beta) .ph_structure(problem) else NULL
  optimizer_converged <- identical(result$status, "converged")
  if (is.null(structural) && !fixed_beta && ncol(original) && optimizer_converged &&
      original_scale_available) {
    structural <- .ph_flat_profile(problem, original_inc[free])
  }
  identification <- structural
  if (is.null(identification)) {
    identification <- if (fixed_beta || !ncol(original)) {
      list(status = "baseline_only", evidence = "coefficients_not_estimated")
    } else if (result$diagnostics$coefficient_information_rank < ncol(original) ||
               scaling$condition > 1e3) {
      list(status = "weak_identification", evidence = "local_rank_or_design_conditioning")
    } else {
      list(status = if (optimizer_converged) "finite_stationary" else "undetermined",
           evidence = "local_diagnostics")
    }
  }

  result$internal <- list(beta = fitted_gamma, baseline = internal_baseline,
                          gradient_beta = result$gradient_beta,
                          gradient_base = result$gradient_base,
                          kkt_residual = result$kkt_residual, beta_residual = result$beta_residual)
  result$diagnostics$initial_optimizer_status <- status
  result$diagnostics$optimizer_status <- result$status
  result$diagnostics$optimizer_converged <- optimizer_converged
  result$diagnostics$identification <- identification
  result$diagnostics$recovery <- recovery
  result$diagnostics$design_condition <- scaling$condition
  result$diagnostics$feasible_internal <- all(is.finite(fitted_gamma)) &&
    all(is.finite(internal_baseline$increment[free]) & internal_baseline$increment[free] >= 0)
  result$diagnostics$objective_finite <- is.finite(result$loglik) &&
    all(is.finite(result$log_probability))
  result$diagnostics$original_scale_available <- original_scale_available
  if (!is.null(structural) && structural$status != "finite_identified") {
    result$status <- identification$status
  } else if (optimizer_converged && identification$status == "weak_identification") {
    result$status <- "weak_identification"
  }
  result$beta <- fitted_beta
  result$hazard_ratio <- exp(fitted_beta)
  if (any(!is.finite(result$hazard_ratio) | result$hazard_ratio == 0)) {
    result$diagnostics$issues <- unique(c(result$diagnostics$issues,
                                         "hazard_ratio_outside_numeric_range"))
  }
  result$original_gradient <- NULL
  if (original_scale_available) {
    result$baseline$increment <- original_inc
    result$baseline$cumulative <- cumsum(original_inc)
    result$tail$log_survival <- -result$baseline$cumulative[nrow(result$baseline)]
    if (is.null(scaling$rotation) && all(scaling$center == 0 & scaling$scale == 1)) {
      result$original_gradient <- list(beta = result$gradient_beta, base = result$gradient_base)
    } else {
      evaluated <- .ph_likelihood(problem, original_inc[free], fitted_beta)
      result$diagnostics$original_evaluation_status <- evaluated$status
      if (evaluated$status == "ok") {
        result$original_gradient <- list(beta = evaluated$gradient_beta, base = evaluated$gradient_base)
      }
    }
  } else {
    result$baseline$increment[] <- result$baseline$cumulative[] <- NA_real_
    result$tail$log_survival <- NA_real_
    result$diagnostics$issues <- c(result$diagnostics$issues, "original_scale_unrepresentable")
    if (result$status == "converged") result$status <- "original_scale_unrepresentable"
  }
  if (!is.null(result$original_gradient)) {
    result$original_gradient$beta_residual <- max(0, abs(result$original_gradient$beta))
    result$original_gradient$kkt_residual <- max(0, .ph_kkt(original_inc[free],
                                                           result$original_gradient$base))
  }
  result$converged <- optimizer_converged && original_scale_available &&
    result$diagnostics$feasible_internal && result$diagnostics$objective_finite &&
    identification$status %in% c("finite_stationary", "finite_identified", "baseline_only")
  scaling$design <- NULL
  result$scaling <- scaling
  class(result) <- "survic_ph"
  result
}

# Formula entry point for internal callers. The matrix interface remains
# available for numerical validation, including a fixed-coefficient fit.
.survic_ph <- function(formula, data, time_origin = NULL, tol = 1e-6,
                       maxit = 500L) {
  .ph_formula_fit(formula, data, time_origin, tol, maxit, match.call())
}

.ph_formula_fit <- function(formula, data, time_origin, tol, maxit, call,
                            retain_problem = FALSE, na.action = stats::na.fail) {
  model <- .ph_model_data(formula, data, na.action, time_origin)
  problem <- .ph_problem(model$response, z = model$design, time_origin = time_origin)
  fit <- .ph_fit(problem, tol = tol, maxit = maxit)
  fit$call <- call
  fit$model <- model[c("terms", "contrasts", "levels", "coding", "classes", "input_schema")]
  if (retain_problem) {
    fit$problem <- problem
    fit$control <- list(tol = tol, maxit = maxit)
  }
  .survic_attach_cases(fit, model$cases)
}
