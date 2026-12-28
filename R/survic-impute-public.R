survic_impute <- function(
    formula, data, method = c("midpoint", "turnbull", "turnbull_cond", "ph", "parametric", "xgboost"),
    rule = NULL, dist = NULL, representation = NULL, bandwidth = NULL,
    time_origin = NULL, seed = NULL, control = list(), fit = NULL, ids = NULL,
    na.action = stats::na.omit) {
  call <- match.call()
  method <- match.arg(method)
  engine <- if (method == "turnbull_cond") "conditional" else method
  regional <- engine %in% names(.imp_survival_classes)
  if (!is.list(control) || is.object(control) ||
      (length(control) && (is.null(names(control)) || anyNA(names(control)) ||
                           any(!nzchar(names(control))) || anyDuplicated(names(control))))) {
    stop("Supply control as a named list.", call. = FALSE)
  }
  if (!is.null(time_origin) && (!is.numeric(time_origin) || is.complex(time_origin) ||
      !is.null(dim(time_origin)) || length(time_origin) != 1L || !is.finite(time_origin))) {
    stop("time_origin must be a single finite number or NULL.", call. = FALSE)
  }
  if (method == "midpoint") {
    if (!is.null(rule) || !is.null(fit) || length(control)) {
      stop("Midpoint does not use a rule, fit, or fitting controls.", call. = FALSE)
    }
  } else {
    if (is.null(rule)) rule <- "median"
    rule <- match.arg(rule, c("median", "mean", "random"))
  }
  if (!is.null(seed) && !identical(rule, "random")) {
    stop("Supply seed only with rule = 'random'.", call. = FALSE)
  }
  if (!is.null(dist) && method != "parametric") {
    stop("Supply dist only for the parametric method.", call. = FALSE)
  }
  if (!is.null(representation) && !regional) {
    stop("Supply representation only for Turnbull or PH.", call. = FALSE)
  }
  if (regional) representation <- .imp_survival_representation(engine, representation, rule)
  if (!is.null(bandwidth) && (method != "turnbull_cond" || !is.null(fit))) {
    stop("Supply bandwidth only when fitting a new conditional Turnbull model.", call. = FALSE)
  }
  if (!is.null(bandwidth) &&
      !((.turnbull_cond_numeric(bandwidth) && length(bandwidth) == 1L && bandwidth > 0) ||
        (is.character(bandwidth) && is.null(dim(bandwidth)) && length(bandwidth) == 1L &&
         bandwidth %in% c("silverman", "dpik")))) {
    stop("Supply a positive bandwidth or 'silverman' or 'dpik'.", call. = FALSE)
  }
  covariate <- .survic_imputation_formula(formula, data, method, fit)
  args <- list(formula = formula, data = data,
               method = if (method == "midpoint") "midpoint" else rule,
               time_origin = time_origin, fit = fit, control = control, seed = seed, ids = ids,
               engine = if (method == "midpoint") NULL else engine, representation = representation,
               covariate = covariate, bandwidth = bandwidth, na.action = na.action)
  if (method == "parametric") {
    families <- c("weibull", "exponential", "lognormal", "loglogistic")
    if (!is.null(dist)) {
      dist <- match.arg(dist, families)
      args$dist <- dist
    } else dist <- if (is.null(fit)) families[1L] else fit$family
  }
  warnings <- character()
  result <- withCallingHandlers(do.call(.survic_impute, args), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
  })
  model <- result$fit
  settings <- model$control
  if (method == "parametric" && !is.null(model)) {
    settings <- model[c("tol", "maxit", "fixed_sigma")]
  }
  result$call <- call
  result$formula <- formula
  result$method <- method
  result["rule"] <- list(rule)
  result["representation"] <- list(representation)
  result$configuration <- list(dist = dist, covariate = covariate,
                               bandwidth = model$bandwidth,
                               bandwidth_requested = if (method == "turnbull_cond") {
                                 if (!is.null(fit)) fit$bandwidth_requested else
                                   if (is.null(bandwidth)) "silverman" else bandwidth
                               },
                               error = model$error, scale = model$scale,
                               control_requested = control, control = settings,
                               reused_fit = !is.null(fit))
  result$fitting <- list(status = result$fit_status, warnings = unique(c(result$fit_warnings, warnings)),
                         error = if (!is.null(result$fit_error)) result$fit_error else model$message)
  result["identification"] <- list(if (identical(representation, "bounds")) {
    if (method == "ph") "conditional_on_fitted_ph_parameters" else "conditional_on_fitted_masses"
  })
  structure(result, class = "survic_impute")
}

.survic_imputation_formula <- function(formula, data, method, fit) {
  if (!inherits(formula, "formula") || !is.call(formula) || length(formula) != 3L ||
      !identical(formula[[1L]], as.name("~")) || !is.environment(environment(formula)) ||
      !.parametric_named_data(data)) {
    stop("Supply a two-sided interval2 formula and a nonempty data frame with unique column names.",
         call. = FALSE)
  }
  rhs <- formula[[3L]]
  if (method %in% c("midpoint", "turnbull")) {
    if (!identical(rhs, 1) && !identical(rhs, 1L)) {
      stop("Use ~ 1 with a marginal imputation method.", call. = FALSE)
    }
    return(NULL)
  }
  if (method == "turnbull_cond") {
    value <- if (is.symbol(rhs)) data[[as.character(rhs)]]
    if (is.null(value) || !is.numeric(value) || is.complex(value) || is.object(value) ||
        as.character(rhs) %in% all.vars(formula[[2L]]) ||
        !is.null(dim(value))) {
      stop("Use a single finite numeric covariate column on the formula RHS.", call. = FALSE)
    }
    return(as.character(rhs))
  }
  predictors <- all.vars(rhs)
  if ("." %in% predictors || !all(predictors %in% names(data)) ||
      length(intersect(predictors, all.vars(formula[[2L]])))) {
    stop("List predictors explicitly as data columns and exclude the response variables.", call. = FALSE)
  }
  terms <- stats::terms(formula, data = data, keep.order = TRUE)
  if (method == "ph" && length(attr(terms, "offset"))) {
    stop("Offsets are unsupported for PH.", call. = FALSE)
  }
  if (method == "parametric" &&
      (attr(terms, "intercept") != 1L || length(attr(terms, "offset")))) {
    stop("The AFT model requires an intercept and does not support offsets.", call. = FALSE)
  }
  if (method == "xgboost" && length(attr(terms, "offset"))) {
    stop("Offsets are not supported for XGBoost.", call. = FALSE)
  }
  if (!is.null(fit)) {
    fit_class <- switch(method, ph = "survic_ph", parametric = "survic_parametric", xgboost = "survic_impute_xgb")
    if (!inherits(fit, fit_class)) stop("Supply a compatible fit for the selected method.", call. = FALSE)
    saved <- if (method == "xgboost") fit$design$terms else fit$model$terms
    signature <- function(x) {
      x <- stats::delete.response(x)
      list(attr(x, "term.labels"), attr(x, "intercept"), attr(x, "offset"))
    }
    if (!inherits(saved, "terms") || !identical(signature(terms), signature(saved))) {
      stop("The formula RHS must match the predictors in the supplied fit.", call. = FALSE)
    }
  }
  NULL
}
