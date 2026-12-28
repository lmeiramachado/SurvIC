# Internal preparation of right-censored data by single imputation.
.survic_impute <- function(
    formula, data, method = c("midpoint", "median", "mean", "random"),
    dist = c("weibull", "exponential", "lognormal", "loglogistic"),
    time_origin = NULL, fit = NULL, control = list(), seed = NULL, ids = NULL,
    engine = NULL, representation = NULL, covariate = NULL, bandwidth = NULL,
    na.action = stats::na.omit) {
  method <- match.arg(method)
  dist_supplied <- !missing(dist)
  families <- c("weibull", "exponential", "lognormal", "loglogistic")
  dist <- match.arg(dist, families)
  if (is.null(engine)) {
    fitted <- names(.imp_survival_classes)[vapply(.imp_survival_classes, function(x) inherits(fit, x), FALSE)]
    engine <- if (length(fitted)) fitted[1L] else if (inherits(fit, "survic_impute_xgb")) "xgboost" else "parametric"
  }
  engine <- match.arg(engine, c("parametric", "xgboost", names(.imp_survival_classes)))
  xgb <- identical(engine, "xgboost")
  regional <- engine %in% names(.imp_survival_classes)
  if ((!regional && !is.null(representation)) ||
      (engine != "conditional" && (!is.null(covariate) || !is.null(bandwidth)))) {
    stop("Use representation, covariate and bandwidth with their corresponding survival engines.", call. = FALSE)
  }
  if (xgb && (method == "midpoint" || dist_supplied)) {
    stop("Use a conditional method and specify the XGBoost error law in control.", call. = FALSE)
  }
  if (!inherits(formula, "formula") || !is.call(formula) || length(formula) != 3L ||
      !identical(formula[[1L]], as.name("~")) || !is.environment(environment(formula)) ||
      !.parametric_named_data(data)) {
    stop("Supply a two-sided interval2 formula and a nonempty data frame with unique column names.",
         call. = FALSE)
  }
  if (!is.null(seed) && (method != "random" || !is.numeric(seed) || is.complex(seed) ||
      length(seed) != 1L || !is.null(dim(seed)) || !is.finite(seed) ||
      abs(seed) > .Machine$integer.max || seed != trunc(seed))) {
    stop("Supply one integer seed for the random method.", call. = FALSE)
  }
  if (regional) {
    if (method == "midpoint" || dist_supplied) {
      stop("Use a conditional imputation method with the selected survival engine.", call. = FALSE)
    }
    representation <- .imp_survival_representation(engine, representation, method)
    .imp_survival_control(engine, control)
    if (!is.null(fit) && (!inherits(fit, .imp_survival_classes[[engine]]) || length(control) ||
        !is.null(bandwidth) || (!is.null(time_origin) && !isTRUE(time_origin == fit$time_origin)))) {
      stop("Supply a compatible survival fit or request a new fit.", call. = FALSE)
    }
    dist <- engine
  } else if (xgb) {
    if (is.null(fit)) {
      control <- .impute_xgb_control(control)
      dist <- control$error
    } else {
      if (!inherits(fit, "survic_impute_xgb") ||
          (!is.null(time_origin) && !isTRUE(time_origin == fit$origin)) || length(control)) {
        stop("Supply a compatible XGBoost AFT fit or request a new fit.", call. = FALSE)
      }
      if (is.null(time_origin)) time_origin <- fit$origin
      dist <- fit$error
    }
  } else if (!is.null(fit)) {
    if (method == "midpoint" || !inherits(fit, "survic_parametric") ||
        length(fit$family) != 1L || !fit$family %in% families ||
        (dist_supplied && !identical(fit$family, dist)) ||
        (!is.null(time_origin) && !isTRUE(time_origin == fit$origin)) || length(control)) {
      stop("Supply a compatible SurvIC parametric fit or request a new fit.", call. = FALSE)
    }
    dist <- fit$family
    if (is.null(time_origin)) time_origin <- fit$origin
  }
  origin <- if (regional && !is.null(fit)) fit$time_origin else if (is.null(time_origin)) 0 else time_origin
  omit <- .survic_na_omit(na.action)
  intervals <- .impute_intervals(formula, data, origin, ids, omit)
  response_na <- is.na(intervals$type)
  exact <- intervals$type %in% "exact"
  right_censored <- intervals$type %in% "right"
  interval_event <- intervals$type %in% c("left", "interval")
  lower <- if (is.null(origin)) intervals$left else pmax(intervals$left, origin)
  empty <- interval_event & lower >= intervals$right
  targets <- which(interval_event & !empty)
  n_targets <- length(targets)
  training <- if (method != "midpoint" && is.null(fit) && length(targets)) which(!response_na) else integer()
  missing_predictor <- .impute_missing_predictors(formula, data, engine, covariate,
    rows = union(training, targets), check = method != "midpoint" && (!xgb || !omit),
    fit = fit)
  weight_na <- rep(FALSE, nrow(data))
  if (length(training) && !is.null(control$weights)) {
    w <- control$weights
    if (!is.numeric(w) || is.complex(w) || !is.null(dim(w)) || length(w) != nrow(data) ||
        any(is.nan(w) | is.infinite(w) | w < 0, na.rm = TRUE)) {
      stop("Training weights must be aligned, finite nonnegative numbers or NA.", call. = FALSE)
    }
    weight_na <- is.na(w)
  }
  if (!omit && any(missing_predictor | weight_na)) {
    stop("Missing predictors or weights in imputation rows: ",
         paste(which(missing_predictor | weight_na), collapse = ", "), ".", call. = FALSE)
  }
  used <- training[!missing_predictor[training] & !weight_na[training]]
  targets <- targets[!missing_predictor[targets]]
  output <- data.frame(id = intervals$id, left = intervals$left, right = intervals$right,
                       time = ifelse(interval_event | response_na, NA_real_, intervals$left),
                       status = ifelse(response_na, NA_integer_, as.integer(!right_censored)), imputed = FALSE,
                       method = ifelse(interval_event, method, "none"),
                       censoring = if (is.null(origin)) intervals$type else
                         ifelse(interval_event & lower == origin, "left", intervals$type),
                       distribution = NA_character_, log_interval_probability = NA_real_,
                       diagnosis = ifelse(exact, "exact", ifelse(right_censored, "right_censored",
                                                                 "empty_interval_at_origin")),
                       row.names = row.names(data))
  output$diagnosis[response_na] <- "missing_response"
  output$diagnosis[interval_event & missing_predictor & !empty] <- "missing_predictor"
  fit_status <- if (n_targets > 0L && !length(targets)) "no_eligible_targets" else "not_needed"
  training_attempted <- FALSE
  evaluate <- NULL
  if (regional) {
    output$representation <- ifelse(interval_event, representation, NA_character_)
    output$conditional_lower <- output$conditional_upper <- rep(NA_real_, nrow(output))
    output$lower_attained <- output$upper_attained <- output$probability_may_be_zero <- rep(NA, nrow(output))
    output[names(.imp_survival_local_info(0L))] <- .imp_survival_local_info(nrow(output))
    fit_warnings <- character()
    fit_error <- NULL
  }
  if (method != "midpoint") output$distribution[interval_event] <- dist
  if (method == "midpoint") {
    L <- lower[targets]
    R <- intervals$right[targets]
    width <- R - L
    midpoint <- ifelse(is.finite(width), L + width / 2, L / 2 + R / 2)
    at_lower <- midpoint == L
    midpoint[at_lower] <- R[at_lower]
    output$time[targets] <- midpoint
    output$diagnosis[targets] <- ifelse(at_lower, "midpoint_rounded_to_upper", "ok")
  } else if (length(targets)) {
    exact_unsupported <- !engine %in% c("xgboost", "turnbull", "conditional")
    empty_unsupported <- !engine %in% c("turnbull", "conditional")
    if (is.null(fit) && (!length(used) ||
        !is.null(control$weights) && !any(control$weights[used] > 0))) {
      fit_status <- "no_eligible_training_rows"
      output$diagnosis[targets] <- fit_status
      if (regional) output$fit_status[targets] <- fit_status
    } else if (is.null(fit) && ((empty_unsupported && any(empty[used])) ||
                                (exact_unsupported && any(exact[used])))) {
      # Preserve exact records without fitting a selected subset silently.
      fit_status <- if (any(empty[used])) "fit_incompatible_empty_interval_at_origin" else
        "fit_required_for_exact"
      output$diagnosis[targets] <- fit_status
      if (regional) output$fit_status[targets] <- fit_status
    } else if (regional) {
      training_attempted <- is.null(fit)
      prepared <- .imp_survival_adapter(engine, formula, data, intervals, lower, targets, origin,
                                        representation, covariate, bandwidth, control, fit, used)
      fit <- prepared$fit
      fit_status <- prepared$status
      output[targets, names(prepared$info)] <- prepared$info
      fit_warnings <- prepared$warnings
      fit_error <- prepared$error
      evaluate <- prepared$evaluate
    } else {
      if (is.null(fit)) {
        training_attempted <- TRUE
        input <- .impute_training(formula, data, intervals, used)
        fit <- if (xgb) .impute_xgb_fit(input$formula, input$data, intervals[used, , drop = FALSE],
                                         origin, control) else
          .impute_parametric_fit(input$formula, input$data, dist, time_origin, control)
      }
      fit_status <- if (xgb) fit$status else .impute_aft_fit_status(fit)
      if (xgb) output$distribution[interval_event] <- fit$error
      if (fit_status != "ok") {
        output$diagnosis[targets] <- "fit_unavailable"
      } else {
        adapter <- if (xgb) .impute_xgb_adapter else .impute_aft_adapter
        evaluate <- adapter(fit, data[targets, , drop = FALSE],
                            lower[targets], intervals$right[targets], origin)
      }
    }
  }
  if (!is.null(evaluate)) {
    probs <- if (method == "random") .imp_uniform(length(targets), seed) else rep(.5, length(targets))
    for (j in seq_along(targets)) {
      i <- targets[j]
      row <- evaluate(j, method, probs[j])
      output$time[i] <- row$time
      output$log_interval_probability[i] <- row$log_probability
      output$diagnosis[i] <- row$status
      if (row$status == "conditional_bounds") {
        output[i, c("conditional_lower", "conditional_upper", "lower_attained", "upper_attained",
                    "probability_may_be_zero")] <- row[c("lower", "upper", "lower_attained", "upper_attained",
                                                         "probability_may_be_zero")]
      }
    }
  }
  # Apply the original time-domain constraint independently of the adapter.
  completed <- targets[!is.na(output$time[targets])]
  time <- output$time[completed]
  invalid <- completed[!is.finite(time) | time <= lower[completed] |
                       time > intervals$right[completed]]
  output$time[invalid] <- NA_real_
  output$diagnosis[invalid] <- "numerical_failure"
  output$imputed <- interval_event & !is.na(output$time)
  output$probability_underflow <- exp(output$log_interval_probability) == 0
  result <- list(outcomes = output, data = data, fit = fit, fit_status = fit_status,
                 time_origin = origin, seed = seed, rng_kind = if (method == "random") RNGkind(),
                 diagnostics = table(output$diagnosis))
  if (regional) {
    result["fit_warnings"] <- list(fit_warnings)
    result["fit_error"] <- list(fit_error)
  }
  if (any(response_na | missing_predictor | weight_na)) {
    attr(result, "imputation_sample") <- list(n_original = nrow(data),
      training_rows = if (training_attempted) used else integer(),
      training_exclusions = setdiff(training, used),
      missing_response = which(response_na), missing_predictor = which(missing_predictor),
      missing_weight = which(weight_na))
  }
  result
}

.impute_intervals <- function(formula, data, origin, ids, omit = FALSE) {
  # Read only the response here. In particular, midpoint needs no design.
  response_formula <- stats::as.formula(call("~", formula[[2L]]), env = environment(formula))
  frame <- stats::model.frame(response_formula, data = data, na.action = stats::na.pass)
  response <- frame[[1L]]
  if (!inherits(response, "Surv") || !identical(row.names(frame), row.names(data))) {
    stop("Supply an interval2 Surv response aligned with data.", call. = FALSE)
  }
  miss <- .survic_response_missing(response)
  if (!any(miss) || !omit) return(.ic_validate(response, time_origin = origin, ids = ids))
  if (is.null(ids)) ids <- seq_len(nrow(data))
  if (length(ids) != nrow(data) || !is.null(dim(ids)) ||
      !(is.character(ids) || is.numeric(ids) && !is.complex(ids)) || anyNA(ids) || anyDuplicated(ids)) {
    stop("IDs must be unique and nonmissing, one per original row.", call. = FALSE)
  }
  ans <- data.frame(id = ids, left = NA_real_, right = NA_real_, type = NA_character_, weight = 1)
  if (any(!miss)) ans[!miss, ] <- .ic_validate(response[!miss, , drop = FALSE],
                                              time_origin = origin, ids = ids[!miss])
  structure(ans, class = c("survic_intervals", "data.frame"), time_origin = origin)
}

.impute_missing_predictors <- function(formula, data, engine, covariate, rows, check, fit = NULL) {
  missing <- rep(FALSE, nrow(data))
  if (!check || !length(rows) || engine == "turnbull") return(missing)
  if (engine == "conditional" && is.null(covariate)) covariate <- as.character(formula[[3L]])
  fitted_terms <- if (engine %in% c("ph", "parametric")) fit$model$terms
  predictors <- if (!is.null(fitted_terms)) {
    all.vars(stats::delete.response(fitted_terms))
  } else if (engine == "conditional") covariate else all.vars(formula[[3L]])
  if (!all(predictors %in% names(data))) return(missing)
  input <- data[rows, , drop = FALSE]
  missing[rows] <- .survic_predictor_missing(input[predictors])
  if (engine %in% c("ph", "parametric", "xgboost") && length(predictors)) {
    terms <- stats::delete.response(if (is.null(fitted_terms)) {
      stats::terms(formula, data = data)
    } else fitted_terms)
    available <- rows[!missing[rows]]
    if (length(available)) {
      frame <- stats::model.frame(terms, data = data[available, , drop = FALSE],
                                  na.action = stats::na.pass)
      missing[available] <- .survic_predictor_missing(frame)
    }
  }
  missing
}

.impute_training <- function(formula, data, intervals, used) {
  if (length(used) == nrow(data)) return(list(formula = formula, data = data))
  data <- data[used, , drop = FALSE]
  response <- make.unique(c(names(data), ".survic_response"))[ncol(data) + 1L]
  data[[response]] <- survival::Surv(intervals$left[used], intervals$right[used], type = "interval2")
  formula[[2L]] <- as.name(response)
  list(formula = formula, data = data)
}

.impute_parametric_fit <- function(formula, data, dist, time_origin, control) {
  survic_parametric(formula, data, dist, time_origin, control)
}

.imp_uniform <- function(n, seed) {
  if (is.null(seed)) return(stats::runif(n))
  kind <- RNGkind()
  if (kind[1L] == "user-supplied" || kind[2L] %in% c("Box-Muller", "user-supplied")) {
    stop("The current RNG has hidden state and cannot be restored. Use seed = NULL.", call. = FALSE)
  }
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  saved <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) assign(".Random.seed", saved, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(as.integer(seed))
  stats::runif(n)
}
