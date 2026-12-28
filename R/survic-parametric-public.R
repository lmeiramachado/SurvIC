survic_parametric <- function(formula, data,
                              dist = c("weibull", "exponential", "lognormal", "loglogistic"),
                              time_origin = NULL, control = list(), na.action = stats::na.omit) {
  dist <- match.arg(dist)
  supplied <- names(control)
  settings <- list(tol = 1e-8, maxit = 500L, fixed_sigma = NULL)
  if (!is.list(control) || is.object(control) ||
      (length(control) && (is.null(supplied) || anyDuplicated(supplied) ||
                           !all(supplied %in% names(settings))))) {
    stop("control must be a named list with optional tol, maxit and fixed_sigma entries.",
         call. = FALSE)
  }
  settings[supplied] <- control
  origin <- if (is.null(time_origin)) 0 else time_origin
  model <- .parametric_model_data(formula, data, na.action, origin)
  intervals <- .ic_validate(model$response, time_origin = origin)
  if (any(intervals$type == "exact")) {
    stop("Exact events are not supported by the parametric interval model.", call. = FALSE)
  }
  if (any(intervals$right == origin)) {
    stop("Finite upper endpoints must be strictly after the time origin.", call. = FALSE)
  }
  left <- intervals$left - origin
  right <- intervals$right - origin
  if (any(is.finite(intervals$left) & !is.finite(left)) ||
      any(is.finite(intervals$right) & !is.finite(right))) {
    stop("Elapsed endpoints are outside the numeric range.", call. = FALSE)
  }
  fit <- .survic_parametric(left, right, model$design, family = dist,
                            tol = settings$tol, maxit = settings$maxit,
                            fixed_sigma = settings$fixed_sigma)
  fit$call <- match.call()
  fit$model <- model$prediction
  fit["time_origin"] <- list(time_origin)
  fit$origin <- origin
  ends <- c(intervals$left, intervals$right)
  fit$times <- sort(unique(ends[is.finite(ends)]))
  class(fit) <- "survic_parametric"
  .survic_attach_cases(fit, model$cases)
}

.parametric_named_data <- function(data) {
  is.data.frame(data) && nrow(data) > 0L && !anyNA(names(data)) &&
    all(nzchar(names(data))) && !anyDuplicated(names(data))
}

.parametric_model_data <- function(formula, data, na.action = stats::na.fail, time_origin = NULL) {
  if (!inherits(formula, "formula") || !is.call(formula) || length(formula) != 3L ||
      !identical(formula[[1L]], as.name("~")) || !is.environment(environment(formula))) {
    stop("formula must be a two-sided formula with an interval-censored Surv response.", call. = FALSE)
  }
  if (!.parametric_named_data(data)) {
    stop("data must be a nonempty data frame with unique nonempty column names.", call. = FALSE)
  }
  terms <- stats::terms(formula, data = data, keep.order = TRUE)
  if (attr(terms, "intercept") != 1L || length(attr(terms, "offset"))) {
    stop("The AFT model requires an intercept and does not support offsets.", call. = FALSE)
  }
  .survic_check_basis_terms(terms)
  frame <- stats::model.frame(terms, data = data, na.action = stats::na.pass,
                              drop.unused.levels = TRUE)
  response <- stats::model.response(frame)
  if (!inherits(response, "Surv") || !is.matrix(response) ||
      !identical(row.names(frame), row.names(data)) || nrow(response) != nrow(data)) {
    stop("The response must be an interval-censored Surv matrix aligned with data.", call. = FALSE)
  }
  terms <- .survic_prediction_terms(frame)
  cases <- .survic_model_cases(frame, data, na.action, time_origin)
  if (!is.null(cases)) {
    frame <- .survic_subset_frame(frame, cases$rows)
    data <- data[cases$rows, , drop = FALSE]
    response <- stats::model.response(frame)
  }
  # model.frame records prediction calls for transformations such as poly().
  matrix <- stats::model.matrix(terms, frame)
  coding <- attr(matrix, "contrasts")
  for (name in names(coding)) {
    value <- frame[[name]]
    if (is.logical(value)) value <- factor(value, levels = c(FALSE, TRUE))
    if (is.character(value)) value <- factor(value)
    attr(value, "contrasts") <- coding[[name]]
    coding[[name]] <- stats::contrasts(value)
  }
  prediction <- c(list(terms = stats::delete.response(terms), coding = coding,
                       levels = stats::.getXlevels(terms, frame),
                       classes = attr(terms, "dataClasses")[-1L]),
                  .survic_input_schema(terms, data))
  design <- matrix[, attr(matrix, "assign") != 0L, drop = FALSE]
  if (any(colnames(design) %in% c("log_baseline_multiplier", "log_shape"))) {
    stop("The predictor names log_baseline_multiplier and log_shape are reserved.", call. = FALSE)
  }
  list(response = response, design = design,
       prediction = prediction, cases = cases)
}

.parametric_prediction_design <- function(object, newdata) {
  if (is.null(newdata)) return(object$problem$z)
  if (!.parametric_named_data(newdata)) {
    stop("newdata must be a nonempty data frame with unique nonempty column names.", call. = FALSE)
  }
  model <- object$model
  newdata <- .survic_predictor_input(model, newdata)
  frame <- stats::model.frame(model$terms, data = newdata, na.action = stats::na.pass,
                              xlev = model$levels)
  .survic_require_profiles(frame)
  stats::.checkMFClasses(model$classes, frame)
  matrix <- stats::model.matrix(model$terms, frame, contrasts.arg = model$coding)
  z <- matrix[, attr(matrix, "assign") != 0L, drop = FALSE]
  if (nrow(z) != nrow(newdata) ||
      !identical(as.character(colnames(z)), as.character(colnames(object$problem$z))) ||
      any(!is.finite(z))) stop("newdata has an incompatible or nonfinite fitted design.", call. = FALSE)
  z
}

predict.survic_parametric <- function(object, newdata = NULL, times = object$times,
                                      type = c("survival", "distribution", "density", "hazard", "quantile"),
                                      probs = c(.25, .5, .75), ...) {
  .turnbull_summary_dots(...)
  type <- match.arg(type)
  if (object$status != "ok") {
    stop("Predictions require a regular fit (", object$status, ").", call. = FALSE)
  }
  z <- .parametric_prediction_design(object, newdata)
  numeric_vector <- function(x) is.numeric(x) && !is.complex(x) && is.null(dim(x)) && !anyNA(x)
  if (type == "quantile") {
    if (!missing(times)) stop("Supply probs for quantile predictions.", call. = FALSE)
    if (!numeric_vector(probs) || any(probs < 0 | probs > 1)) stop("Invalid probs.", call. = FALSE)
    query <- as.numeric(probs)
    values <- .parametric_predict(object, z = z, probs = query)$quantile + object$origin
    axis <- "probability"
  } else {
    if (!missing(probs)) stop("Supply times for time-based predictions.", call. = FALSE)
    if (!numeric_vector(times)) stop("Invalid times.", call. = FALSE)
    query <- as.numeric(times)
    elapsed <- query - object$origin
    if (any(is.finite(query) & elapsed == Inf)) {
      stop("Elapsed prediction times are outside the numeric range.", call. = FALSE)
    }
    before <- elapsed < 0
    values <- .parametric_predict(object, z = z, times = pmax(0, elapsed))[[type]]
    # Some distribution functions drop matrix dimensions for empty input.
    if (length(query)) values[, before] <- if (type == "survival") 1 else 0
    axis <- "time"
  }
  out <- data.frame(profile_index = rep(seq_len(nrow(z)), each = length(query)))
  out[[axis]] <- rep(query, times = nrow(z))
  out[[type]] <- as.vector(t(values))
  .survic_prediction(out)
}
