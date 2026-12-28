# Normalize the observation sets without introducing a model-frame NA action.
.ph_problem <- function(left, right = NULL, z, time_origin = NULL) {
  data <- .ic_validate(left, right, time_origin = time_origin)
  if (any(data$type == "exact")) {
    stop("Exact events are outside the interval-censored PH likelihood.", call. = FALSE)
  }
  if (!is.matrix(z) || !is.numeric(z) || is.complex(z) ||
      nrow(z) != nrow(data) || any(!is.finite(z))) {
    stop("z must be a finite numeric design matrix aligned with the observations.",
         call. = FALSE)
  }
  if (!is.null(colnames(z)) &&
      (anyNA(colnames(z)) || any(!nzchar(colnames(z))) || anyDuplicated(colnames(z)))) {
    stop("Design column names must be nonempty and unique.", call. = FALSE)
  }
  problem <- c(list(data = data, z = z), .ph_baseline_grid(data))
  problem$gradient_plan <- .ph_gradient_plan(problem)
  problem$scaling <- .ph_design(z)
  problem
}

.ph_model_data <- function(formula, data, na.action = stats::na.fail, time_origin = NULL) {
  if (!inherits(formula, "formula") || !is.call(formula) || length(formula) != 3L ||
      !identical(formula[[1L]], as.name("~")) || !is.environment(environment(formula))) {
    stop("formula must be a two-sided formula with an interval-censored Surv response.",
         call. = FALSE)
  }
  if (!is.data.frame(data) || !nrow(data) || anyNA(names(data)) ||
      any(!nzchar(names(data))) || anyDuplicated(names(data))) {
    stop("data must be a nonempty data frame with unique nonempty column names.", call. = FALSE)
  }
  if ("." %in% all.vars(formula[[3L]])) {
    stop("Specify the fixed covariates explicitly in the formula.", call. = FALSE)
  }
  terms <- stats::terms(formula, data = data, keep.order = TRUE)
  if (length(attr(terms, "offset"))) stop("Offsets are unsupported.", call. = FALSE)
  if (!all(all.vars(stats::delete.response(terms)) %in% names(data))) {
    stop("Use fixed covariates supplied in data.", call. = FALSE)
  }
  .survic_check_basis_terms(terms)
  frame <- stats::model.frame(terms, data = data, na.action = stats::na.pass,
                              drop.unused.levels = TRUE)
  y <- stats::model.response(frame)
  if (!inherits(y, "Surv") || !is.matrix(y) || nrow(y) != nrow(data) ||
      !identical(row.names(frame), row.names(data))) {
    stop("The response must be an interval-censored Surv matrix aligned with data.", call. = FALSE)
  }
  terms <- .survic_prediction_terms(frame)
  cases <- .survic_model_cases(frame, data, na.action, time_origin)
  if (!is.null(cases)) {
    frame <- .survic_subset_frame(frame, cases$rows)
    y <- stats::model.response(frame)
    data <- data[cases$rows, , drop = FALSE]
  }
  z <- stats::model.matrix(terms, frame)
  # Use conventional reference coding first, then absorb the intercept
  # into the baseline. A constant hidden in other columns is rejected later.
  design <- z[, attr(z, "assign") != 0L, drop = FALSE]
  predictors <- frame[-1L]
  levels <- lapply(predictors, function(x) {
    if (is.factor(x)) levels(x) else if (is.character(x)) levels(factor(x)) else NULL
  })
  coding <- attr(z, "contrasts")
  for (name in names(coding)) {
    value <- predictors[[name]]
    if (is.logical(value)) value <- factor(value, levels = c(FALSE, TRUE))
    if (is.character(value)) value <- factor(value)
    # Freeze the fitted matrix for named contrasts as well as custom matrices.
    attr(value, "contrasts") <- coding[[name]]
    coding[[name]] <- stats::contrasts(value)
  }
  list(response = y, design = design, terms = terms,
       contrasts = attr(z, "contrasts"), levels = Filter(Negate(is.null), levels),
       coding = coding, classes = attr(terms, "dataClasses")[-1L],
       input_schema = .survic_input_schema(terms, data), cases = cases)
}

.ph_prediction_design <- function(model, newdata, columns) {
  if (!is.data.frame(newdata) || anyNA(names(newdata)) ||
      any(!nzchar(names(newdata))) || anyDuplicated(names(newdata))) {
    stop("newdata must be a data frame with unique nonempty column names.", call. = FALSE)
  }
  classes <- model$classes
  if (!is.null(model$input_schema)) {
    newdata <- .survic_predictor_input(model$input_schema, newdata)
  } else {
    if (!all(names(classes) %in% names(newdata))) {
      stop("newdata is missing a fitted predictor.", call. = FALSE)
    }
    .survic_require_profiles(newdata[names(classes)])
    for (name in names(model$levels)) {
      value <- newdata[[name]]
      if ((!is.factor(value) && !is.character(value)) || !is.null(dim(value))) {
        stop(sprintf("Predictor '%s' must supply category labels.", name), call. = FALSE)
      }
      levels <- model$levels[[name]]
      if (any(!is.na(value) & !(as.character(value) %in% levels))) {
        stop(sprintf("Predictor '%s' contains an unknown factor level.", name), call. = FALSE)
      }
      ordered <- classes[[name]] == "ordered"
      newdata[[name]] <- factor(as.character(value), levels = levels, ordered = ordered)
      classes[[name]] <- if (ordered) "ordered" else "factor"
    }
  }
  terms <- stats::delete.response(model$terms)
  frame <- stats::model.frame(terms, data = newdata, na.action = stats::na.pass,
                              xlev = model$levels)
  .survic_require_profiles(frame)
  stats::.checkMFClasses(classes, frame)
  z <- stats::model.matrix(terms, frame, contrasts.arg = model$coding)
  z <- z[, attr(z, "assign") != 0L, drop = FALSE]
  if (nrow(z) != nrow(newdata) ||
      !identical(as.character(colnames(z)), as.character(columns)) || any(!is.finite(z))) {
    stop("newdata has an incompatible or nonfinite fitted design.", call. = FALSE)
  }
  z
}
