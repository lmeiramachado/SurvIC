.imp_survival_classes <- c(turnbull = "survic_turnbull", conditional = "survic_turnbull_cond",
                           ph = "survic_ph")

.imp_survival_representation <- function(engine, representation, method) {
  choices <- if (engine == "ph") c("linear", "step", "bounds") else c("uniform", "step", "bounds")
  representation <- match.arg(representation, choices)
  if (representation == "bounds" && !method %in% c("mean", "median")) {
    stop("Use mean or median for identification bounds.", call. = FALSE)
  }
  representation
}

.imp_survival_control <- function(engine, control) {
  allowed <- switch(engine, turnbull = c("weights", "init", "tol", "maxit", "representation", "trace"),
                    conditional = c("weights", "tol", "maxit", "representation", "trace"),
                    ph = c("tol", "maxit"))
  if (!is.list(control) || is.object(control) ||
      (length(control) && (is.null(names(control)) || anyDuplicated(names(control)) ||
                           !all(names(control) %in% allowed)))) {
    stop("Supply named controls for the selected survival estimator.", call. = FALSE)
  }
}

.imp_survival_fit <- function(engine, formula, data, intervals, origin, control, covariate,
                              bandwidth, targets, used) {
  if (engine == "ph") {
    input <- .impute_training(formula, data, intervals, used)
    formula <- input$formula
    data <- input$data
    return(survic_ph(formula, data, time_origin = origin, control = control))
  }
  if (!is.null(control$weights)) control$weights <- control$weights[used]
  args <- c(list(left = intervals$left[used], right = intervals$right[used], ids = intervals$id[used],
                 time_origin = origin), control)
  if (engine == "turnbull") return(do.call(turnbull, args))
  do.call(turnbull_cond, c(args, list(x = data[[covariate]][used], at = unique(data[[covariate]][targets]),
                                     bandwidth = bandwidth)))
}

.imp_survival_local_info <- function(n) {
  data.frame(n_local = rep(NA_integer_, n), n_eff = rep(NA_real_, n),
             fit_converged = rep(NA, n), fit_status = rep(NA_character_, n),
             kkt_residual = rep(NA_real_, n))
}

.imp_survival_adapter <- function(engine, formula, data, intervals, lower, targets, origin,
                                  representation, covariate, bandwidth, control, fit, used) {
  conditional <- engine == "conditional"
  if (conditional && (!is.character(covariate) || length(covariate) != 1L ||
      !covariate %in% names(data) ||
      !.turnbull_cond_numeric(data[[covariate]][union(used, targets)]))) {
    stop("Supply one finite numeric covariate column for conditional Turnbull.", call. = FALSE)
  }
  messages <- character()
  failure <- NULL
  if (is.null(fit)) {
    if (is.null(bandwidth)) bandwidth <- "silverman"
    fit <- tryCatch(withCallingHandlers(
      .imp_survival_fit(engine, formula, data, intervals, origin, control, covariate, bandwidth, targets, used),
      warning = function(w) {
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = identity)
    if (inherits(fit, "error")) {
      failure <- conditionMessage(fit)
      fit <- NULL
    }
  }
  info <- .imp_survival_local_info(length(targets))
  if (is.null(fit)) {
    status <- if (conditional && startsWith(failure, "No adjustable target:")) "no_local_weight" else "fit_failed"
    info$fit_status[] <- status
    if (status == "no_local_weight") info$n_local[] <- 0L
    evaluate <- function(j, method, p) .imp_region_result(status)
  } else if (conditional) {
    diag <- fit$diagnostics
    index <- match(data[[covariate]][targets], diag$at)
    info$n_local <- diag$n_active[index]
    info$n_eff <- diag$n_eff[index]
    info$fit_converged <- diag$converged[index]
    info$fit_status <- diag$status[index]
    info$fit_status[is.na(index)] <- "unfitted_profile"
    info$kkt_residual <- diag$kkt_residual[index]
    status <- if (any(info$fit_converged %in% TRUE)) "ok" else "fit_unavailable"
    evaluate <- function(j, method, p) {
      if (is.na(index[j])) return(.imp_region_result("unfitted_profile"))
      local <- fit$fits[[index[j]]]
      if (is.null(local)) return(.imp_region_result("no_local_weight"))
      if (!isTRUE(local$converged)) return(.imp_region_result("unavailable_fit"))
      i <- targets[j]
      .imp_region_turnbull(local$regions, local$mass, lower[i], intervals$right[i], method, representation, p)
    }
  } else {
    info$fit_converged[] <- fit$converged
    info$fit_status[] <- fit$status
    if (engine == "turnbull") info$kkt_residual[] <- fit$kkt_residual
    status <- if (isTRUE(fit$converged)) "ok" else fit$status
    if (engine == "ph" && isTRUE(fit$converged)) {
      eta <- tryCatch({
        z <- .ph_prediction_design(fit$model, data[targets, , drop = FALSE], names(fit$beta))
        .ph_prediction_eta(fit, z)
      }, error = identity)
      if (inherits(eta, "error")) {
        status <- "invalid_ph_profile"
        failure <- conditionMessage(eta)
      }
    }
    evaluate <- function(j, method, p) {
      if (!isTRUE(fit$converged)) return(.imp_region_result("unavailable_fit"))
      if (status == "invalid_ph_profile") return(.imp_region_result(status))
      i <- targets[j]
      if (engine == "ph") {
        .imp_region_ph_window(fit$internal$baseline, eta[j], origin, lower[i], intervals$right[i],
                              method, representation, p)
      } else {
        .imp_region_turnbull(fit$regions, fit$mass, lower[i], intervals$right[i], method, representation, p)
      }
    }
  }
  list(fit = fit, status = status, info = info, warnings = messages, error = failure, evaluate = evaluate)
}
