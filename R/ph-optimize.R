.ph_kkt <- function(increments, gradient) {
  ifelse(increments > 0, abs(gradient), pmax(0, gradient))
}

# Diagnostic for locally weak coefficient directions on the fitted face.
# This checks the Jacobian of the individual log probabilities, not uniqueness.
.ph_information <- function(problem, increments, evaluation) {
  z <- problem$z
  if (!ncol(z)) return(NULL)
  scores <- evaluation$score_parts
  beta_scores <- sweep(z, 2L, apply(abs(z), 2L, max), "/") * scores$eta
  beta_scores <- beta_scores / max(1, max(abs(beta_scores)))
  active <- which(increments > 0)
  if (length(active)) {
    base_scores <- vapply(active, function(j) {
      ifelse(problem$lower < j & j <= problem$upper, scores$inside, 0) -
        ifelse(problem$lower >= j, scores$before, 0)
    }, numeric(nrow(z)))
    size <- apply(abs(base_scores), 2L, max)
    if (any(size > 0)) {
      tangent <- sweep(base_scores[, size > 0, drop = FALSE], 2L,
                       size[size > 0], "/")
      beta_scores <- qr.resid(qr(tangent), beta_scores)
    }
  }
  singular <- svd(beta_scores, nu = 0L, nv = 0L)$d / sqrt(nrow(z))
  list(rank = sum(singular > sqrt(.Machine$double.eps)), singular_values = singular)
}

.ph_fit_alternating <- function(problem, beta = rep(0, ncol(problem$z)), increments = NULL,
                   fixed_beta = FALSE, tol = 1e-6, maxit = 500L,
                   block_maxit = 300L) {
  positive_scalar <- function(x) {
    is.numeric(x) && !is.complex(x) && is.null(dim(x)) &&
      length(x) == 1L && is.finite(x) && x > 0
  }
  iterations_scalar <- function(x) {
    positive_scalar(x) && x == floor(x) && x <= .Machine$integer.max
  }
  if (!positive_scalar(tol) || !iterations_scalar(maxit) ||
      !iterations_scalar(block_maxit) || !is.logical(fixed_beta) ||
      length(fixed_beta) != 1L || is.na(fixed_beta)) {
    stop("Invalid optimizer controls.", call. = FALSE)
  }
  m <- problem$finite_count
  if (is.null(increments)) increments <- rep(1 / max(1L, m), m)
  p <- length(beta)
  effect_names <- colnames(problem$z)
  if (is.null(effect_names) && p) effect_names <- paste0("z", seq_len(p))
  names(beta) <- effect_names
  estimate_beta <- !fixed_beta && p > 0L
  evaluations <- 0L
  evaluation_status <- character()
  evaluate <- function(increments, beta) {
    evaluations <<- evaluations + 1L
    result <- .ph_likelihood(problem, increments, beta)
    if (result$status != "ok") evaluation_status <<- c(evaluation_status, result$status)
    result
  }
  current <- evaluate(increments, beta)
  if (current$status != "ok") {
    stop("Initial iterate cannot be evaluated: ", current$status, ".", call. = FALSE)
  }

  residual <- function(x) max(0, abs(x))
  update <- function(parameter, lower, objective, original, score, baseline_block) {
    # One certification session per block update: the reference iterate
    # (increments, beta) is fixed until update() returns.
    certify <- .ph_certified_step_session()
    cached_at <- cached <- NULL
    evaluate_at <- function(candidate) {
      if (!identical(candidate, cached_at)) {
        cached <<- objective(candidate)
        cached_at <<- candidate
      }
      cached
    }
    block_residual <- function(x, evaluation) {
      derivative <- score(evaluation)
      residual(ifelse(x > lower, derivative, pmax(0, derivative)))
    }
    incumbent_residual <- block_residual(parameter, original)
    acceptable <- function(candidate, proposal) {
      if (proposal$status != "ok") return(FALSE)
      if (.ph_gain_requires_certificate(problem, original$loglik, proposal$loglik)) {
        new_inc <- if (baseline_block) candidate else increments
        new_beta <- if (baseline_block) beta else candidate
        bounds <- certify(problem, increments, beta, new_inc, new_beta)
        if (anyNA(bounds)) return(FALSE)
        return(bounds[["lower"]] > 0 ||
          (all(bounds == 0) && block_residual(candidate, proposal) < incumbent_residual))
      }
      proposal$loglik >= original$loglik &&
        (proposal$loglik > original$loglik ||
           block_residual(candidate, proposal) < incumbent_residual)
    }
    fit <- tryCatch(stats::optim(
      parameter, function(x) {
        val <- evaluate_at(x)
        if (val$status == "ok") {
          sum(original$log_probability - val$log_probability)
        } else .Machine$double.xmax
      },
      function(x) {
        val <- evaluate_at(x)
        if (val$status == "ok") -score(val) else rep(0, length(x))
      },
      method = "L-BFGS-B", lower = lower,
      control = list(maxit = block_maxit, factr = 1, pgtol = tol / 8)
    ), error = function(e) e)
    if (!inherits(fit, "error") && all(is.finite(fit$par)) &&
        all(fit$par >= lower)) {
      proposal <- evaluate_at(fit$par)
      if (acceptable(fit$par, proposal)) {
        return(list(parameter = fit$par, evaluation = proposal, accepted = TRUE,
                    reason = if (fit$convergence == 0L) "accepted" else "accepted_incomplete"))
      }
    }

    # A rejected (or unchanged) solver result does not replace the incumbent.
    # Try a projected ascent direction before declaring this block stalled.
    direction <- score(original)
    direction[parameter == lower & direction < 0] <- 0
    size <- max(abs(direction))
    if (size > 0) {
      for (step in 2^-(0:52)) {
        trial <- pmax(lower, parameter + step * (direction / max(1, size)))
        if (all(trial == parameter)) break
        if (any(!is.finite(trial))) next
        proposal <- evaluate_at(trial)
        if (acceptable(trial, proposal)) {
          return(list(parameter = trial, evaluation = proposal, accepted = TRUE,
                      reason = "accepted_backtracking"))
        }
      }
    }
    reason <- if (inherits(fit, "error")) conditionMessage(fit) else
      "no verified improvement"
    list(parameter = parameter, evaluation = original, accepted = FALSE, reason = reason)
  }

  iteration <- 0L
  history <- data.frame(iteration = 0L, block = "initial",
                        loglik = current$loglik, update = "initial")
  status <- "maxit"
  repeat {
    kkt <- .ph_kkt(increments, current$gradient_base)
    beta_residual <- residual(current$gradient_beta)
    if (residual(kkt) <= tol && (!estimate_beta || beta_residual <= tol)) {
      status <- "converged"
      break
    }
    if (iteration == maxit) break
    iteration <- iteration + 1L
    accepted <- FALSE
    if (m && residual(kkt) > tol / 8) {
      step <- update(increments, rep(0, m), function(x) evaluate(x, beta),
                     current, function(x) x$gradient_base, baseline_block = TRUE)
      increments <- step$parameter
      current <- step$evaluation
      accepted <- step$accepted
      history <- rbind(history, data.frame(iteration = iteration, block = "baseline",
                                           loglik = current$loglik, update = step$reason))
    }
    if (estimate_beta && residual(current$gradient_beta) > tol / 8) {
      step <- update(beta, rep(-Inf, p), function(x) evaluate(increments, x),
                     current, function(x) x$gradient_beta, baseline_block = FALSE)
      beta <- step$parameter
      current <- step$evaluation
      accepted <- accepted || step$accepted
      history <- rbind(history, data.frame(iteration = iteration, block = "beta",
                                           loglik = current$loglik, update = step$reason))
    }
    if (!accepted) {
      status <- "stalled_no_verified_improvement"
      break
    }
  }

  information <- if (estimate_beta) .ph_information(problem, increments, current) else NULL
  rank <- if (estimate_beta) information$rank else NA_integer_
  issues <- character()
  if (estimate_beta && rank < p) {
    issues <- c(issues, "weak_or_rank_deficient_coefficient_information")
  }
  # Distinguish finite-censoring tail information from an exact likelihood
  # closure. Later bookkeeping zeros do not identify separate jumps beyond it.
  closed <- length(problem$knots) > m
  baseline <- .ph_baseline(problem, increments)
  if (any(is.infinite(cumsum(increments)))) issues <- c(issues, "baseline_cumsum_overflow")
  names(beta) <- effect_names
  hazard_ratio <- exp(beta)
  if (any(!is.finite(hazard_ratio) | hazard_ratio == 0)) {
    issues <- c(issues, "hazard_ratio_outside_numeric_range")
  }
  list(beta = beta, hazard_ratio = hazard_ratio,
       baseline = baseline,
       time_origin = attr(problem$data, "time_origin"),
       tail = list(status = if (closed) "likelihood_closure" else "location_unidentified",
                   log_survival = if (closed) -Inf else -sum(increments)),
       loglik = current$loglik, log_probability = current$log_probability,
       gradient_beta = current$gradient_beta, gradient_base = current$gradient_base,
       kkt_base = .ph_kkt(increments, current$gradient_base),
       kkt_residual = residual(.ph_kkt(increments, current$gradient_base)),
       beta_residual = residual(current$gradient_beta),
       iterations = iteration, evaluations = evaluations,
       converged = status == "converged", status = status,
       diagnostics = list(coefficient_information_rank = rank, information = information,
                          issues = issues,
                          fixed_beta = fixed_beta,
                          invalid_evaluations = table(evaluation_status),
                          within_knots = "location_unidentified_without_further_assumptions"),
       history = history)
}
