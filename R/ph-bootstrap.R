.ph_bootstrap <- function(state, B = 199L, seed = NULL, indices = NULL) {
  integer_scalar <- function(x) is.numeric(x) && !is.complex(x) && length(x) == 1L &&
    is.finite(x) && abs(x) <= .Machine$integer.max && x == trunc(x)
  if (!integer_scalar(B) || B < 2L) stop("B must be an integer >= 2.", call. = FALSE)
  if (!is.null(seed) && !integer_scalar(seed)) stop("Invalid integer seed.", call. = FALSE)
  problem <- state$problem
  n <- nrow(problem$z)
  if (!is.null(indices) && (!is.null(seed) || !is.matrix(indices) || !is.numeric(indices) ||
      is.complex(indices) || nrow(indices) != n || ncol(indices) != B ||
      any(!is.finite(indices)) || any(indices < 1 | indices > n | indices != trunc(indices)))) {
    stop("Supply an n by B matrix of row indices, without seed.", call. = FALSE)
  }
  rng <- RNGkind()
  terms <- names(state$fit$beta)
  missing_cov <- matrix(NA_real_, length(terms), length(terms), dimnames = list(terms, terms))
  out <- list(status = "original_unavailable", original_status = state$status, method = "individual_bootstrap",
    requested = as.integer(B), attempted = 0L, valid = 0L, recovered = 0L, failed = 0L,
    valid_fraction = NA_real_, failures = table(character()), seed = seed, rng = rng,
    covariance = missing_cov, se = sqrt(diag(missing_cov)), conditional = NULL,
    estimates = matrix(NA_real_, 0L, length(terms), dimnames = list(NULL, terms)),
    diagnostics = data.frame())
  if (state$status != "ok") return(out)

  if (!is.null(seed)) {
    if (any(rng %in% c("Box-Muller", "user-supplied"))) {
      stop("Local seed cannot preserve this RNG's full state.", call. = FALSE)
    }
    previous <- get0(".Random.seed", .GlobalEnv, inherits = FALSE)
    on.exit(if (!is.null(previous)) {
      assign(".Random.seed", previous, .GlobalEnv)
    } else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    })
    set.seed(as.integer(seed))
  }
  estimates <- matrix(NA_real_, B, length(terms), dimnames = list(NULL, terms))
  rows <- vector("list", B)
  d <- problem$data
  for (j in seq_len(B)) {
    ix <- if (is.null(indices)) sample.int(n, n, replace = TRUE) else indices[, j]
    captured <- .ph_inference_capture({
      resample <- .ph_problem(d$left[ix], d$right[ix], problem$z[ix, , drop = FALSE],
                             state$fit$time_origin)
      .ph_fit(resample, tol = state$tol, maxit = state$maxit)
    })
    initial <- captured$value
    status <- .ph_inference_status(initial, state$tol)
    retry <- if (status == "not_converged") {
      .ph_inference_retry(resample, initial, state$tol, state$maxit)
    } else list(status = "not_needed", fit = initial)
    fit <- retry$fit
    recovered <- identical(retry$status, "recovered")
    if (status == "ok" || recovered) estimates[j, ] <- fit$beta
    error <- inherits(fit, "error")
    rows[[j]] <- data.frame(replicate = j, initial_status = status,
      status = if (recovered) "recovered" else status, recovery = retry$status,
      optimizer_status = if (error) NA_character_ else initial$diagnostics$optimizer_status,
      identification_status = if (error) NA_character_ else fit$diagnostics$identification$status,
      initial_kkt = if (error) NA_real_ else initial$kkt_residual,
      kkt = if (error) NA_real_ else fit$kkt_residual,
      coef_residual = if (error) NA_real_ else fit$beta_residual,
      message = if (error) conditionMessage(fit) else paste(fit$diagnostics$issues, collapse = "; "),
      recovery_reason = if (is.null(retry$reason)) NA_character_ else retry$reason,
      warnings = I(list(c(captured$warnings, retry$warnings))))
  }
  diagnostics <- do.call(rbind, rows)
  valid <- diagnostics$status %in% c("ok", "recovered")
  v <- sum(valid)
  out$attempted <- as.integer(B)
  out$valid <- v
  out$recovered <- sum(diagnostics$status == "recovered")
  out$failed <- as.integer(B) - v
  out$valid_fraction <- v / B
  out$failures <- table(diagnostics$status[!valid])
  out$diagnostics <- diagnostics
  out$estimates <- estimates
  out$status <- "insufficient_valid"
  if (v < 2L) return(out)

  values <- estimates[valid, , drop = FALSE]
  covariance <- stats::cov(values)
  if (any(!is.finite(covariance)) || any(diag(covariance) < 0)) {
    out$status <- "covariance_unavailable"
    return(out)
  }
  se <- sqrt(diag(covariance))
  mcse <- stats::setNames(rep(NA_real_, length(se)), names(se))
  if (v > 3L) {
    for (j in which(se > 0)) {
      standardized <- (values[, j] - mean(values[, j])) / se[j]
      precision <- (stats::sd(standardized^2) / (2 * sqrt(v))) * se[j]
      if (is.finite(precision)) mcse[j] <- precision
    }
  }
  initial <- diagnostics$status == "ok"
  initial_se <- if (sum(initial) >= 2L) sqrt(diag(stats::cov(estimates[initial, , drop = FALSE]))) else out$se
  out$se_before_recovery <- initial_se
  if (out$failed) {
    out$status <- "conditional_on_valid"
    out$conditional <- list(covariance = covariance, se = se, mcse_se = mcse)
  } else {
    out$status <- "ok"
    out$covariance <- covariance
    out$se <- se
    out$mcse_se <- mcse
  }
  out
}
