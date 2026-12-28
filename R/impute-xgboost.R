.impute_xgb_scalar <- function(x) {
  is.numeric(x) && !is.complex(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x)
}

.impute_xgb_check_nthread <- function(nthread) {
  if (!.impute_xgb_scalar(nthread) || !nthread %in% c(1L, 2L)) {
    stop("XGBoost AFT `nthread` must be 1 or 2.", call. = FALSE)
  }
}

.impute_xgb_control <- function(control) {
  defaults <- list(error = "normal", scale = .65, nrounds = 60L, max_depth = 2L,
                   eta = .07, min_child_weight = 5, lambda = 3, alpha = 0,
                   nthread = 1L, seed = 1L, precision_tolerance = .01,
                   precision_action = "error", tuning = NULL)
  if (!is.list(control) || (length(control) &&
      (is.null(names(control)) || anyDuplicated(names(control)) || !all(names(control) %in% names(defaults))))) {
    stop("Supply named XGBoost AFT controls.", call. = FALSE)
  }
  settings <- utils::modifyList(defaults, control, keep.null = TRUE)
  .impute_xgb_check_nthread(settings$nthread)
  laws <- c("normal", "logistic", "extreme")
  if (!is.character(settings$error) || length(settings$error) != 1L || !settings$error %in% laws ||
      !is.character(settings$precision_action) || length(settings$precision_action) != 1L ||
      !settings$precision_action %in% c("error", "warn")) {
    stop("Specify a valid XGBoost AFT error law and precision action.", call. = FALSE)
  }
  integers <- c("nrounds", "max_depth", "seed")
  numbers <- c("scale", "eta", "min_child_weight", "lambda", "alpha", "precision_tolerance")
  values <- settings[c(integers, numbers)]
  if (!all(vapply(values, .impute_xgb_scalar, FALSE)) ||
      any(vapply(settings[integers], function(x) x != trunc(x) || x > .Machine$integer.max, FALSE)) ||
      any(unlist(values, use.names = FALSE) < 0) || settings$nrounds < 1 ||
      settings$scale <= 0 || settings$eta <= 0 || settings$eta > 1) {
    stop("Invalid numeric XGBoost AFT controls.", call. = FALSE)
  }
  settings
}

.impute_xgb_require <- function() {
  if (!requireNamespace("xgboost", quietly = TRUE)) {
    stop("XGBoost AFT imputation requires the optional package xgboost (>= 3.2.1.1).", call. = FALSE)
  }
  version <- utils::packageVersion("xgboost")
  if (version < "3.2.1.1" ||
      !all(c("label_lower_bound", "label_upper_bound") %in% names(formals(xgboost::xgb.DMatrix)))) {
    stop("XGBoost AFT imputation requires xgboost >= 3.2.1.1 with the ranged-label API.", call. = FALSE)
  }
  as.character(version)
}

.impute_xgb_terms <- function(formula) {
  variables <- all.vars(formula[[3L]])
  if ("." %in% variables || length(intersect(variables, all.vars(formula[[2L]])))) {
    stop("List predictors explicitly and exclude the response variables from the design.", call. = FALSE)
  }
  terms <- stats::delete.response(stats::terms(formula, keep.order = TRUE))
  if (length(attr(terms, "offset"))) stop("Offsets are not supported.", call. = FALSE)
  terms
}

.impute_xgb_design <- function(data, terms, schema = NULL) {
  if (!.parametric_named_data(data) || !all(all.vars(terms) %in% names(data))) {
    stop("Supply a nonempty data frame containing the predictors.", call. = FALSE)
  }
  frame <- stats::model.frame(terms, data = data, xlev = schema$levels, na.action = stats::na.pass,
                              drop.unused.levels = is.null(schema))
  if (is.null(schema)) {
    terms <- stats::terms(frame)
    chars <- vapply(frame, is.character, FALSE)
    frame[chars] <- lapply(frame[chars], function(x) factor(x, levels = sort(unique(x), method = "radix")))
    factors <- vapply(frame, is.factor, FALSE)
    levels <- lapply(frame[factors], levels)
    if (any(lengths(levels) < 2L)) {
      stop("Factor predictors require at least two observed training levels.", call. = FALSE)
    }
    contrasts <- lapply(levels, stats::contr.treatment)
  } else {
    stats::.checkMFClasses(schema$classes, frame)
    contrasts <- schema$contrasts
  }
  matrix <- stats::model.matrix(terms, frame, contrasts.arg = contrasts)
  matrix <- matrix[, attr(matrix, "assign") != 0L, drop = FALSE]
  columns <- colnames(matrix)
  if (!identical(row.names(matrix), row.names(data)) || !ncol(matrix) ||
      any(is.nan(matrix) | is.infinite(matrix)) || anyDuplicated(columns)) {
    stop("The predictor design must have aligned rows, unique columns and finite or missing values.", call. = FALSE)
  }
  if (is.null(schema)) {
    schema <- list(terms = terms, levels = levels, contrasts = contrasts,
                   classes = attr(terms, "dataClasses"), columns = columns,
                   features = make.names(columns, unique = TRUE))
  } else if (!identical(columns, schema$columns)) {
    stop("The prediction design differs from the training design.", call. = FALSE)
  }
  colnames(matrix) <- schema$features
  list(matrix = matrix, schema = schema)
}

.impute_xgb_precision_condition <- function(audit, use, sample, type, message) {
  text <- paste0(message, " at ", sample, " observation(s) ",
                 paste(utils::head(as.character(audit$id[use]), 10L), collapse = ", "), ".")
  structure(list(message = text, call = NULL, audit = audit),
            class = c(paste0("survic_xgb_precision_", type), type, "condition"))
}

.impute_xgb_labels <- function(matrix, intervals, origin, control, sample, require_event = TRUE) {
  original <- pmax(intervals$left, origin)
  lower <- original - origin
  upper <- intervals$right - origin
  finite <- is.finite(intervals$right)
  exact <- intervals$type == "exact"
  window <- finite & !exact
  width <- rep(NA_real_, nrow(intervals))
  width[window] <- intervals$right[window] - original[window]
  elapsed_loss <- !is.finite(lower) | (finite & (!is.finite(upper) | upper <= 0))
  elapsed_loss[window] <- elapsed_loss[window] | !is.finite(width[window]) | lower[window] >= upper[window]
  audit <- data.frame(id = intervals$id, type = intervals$type, left = intervals$left,
                      right = intervals$right, lower_double = lower, upper_double = upper,
                      lower_single = NA_real_, upper_single = NA_real_, original_width = width,
                      relative_width_error = NA_real_, relative_displacement = NA_real_, status = "ok")
  if (any(elapsed_loss)) {
    audit$status[elapsed_loss] <- "elapsed_limits_unrepresentable"
    stop(.impute_xgb_precision_condition(audit, elapsed_loss, sample, "error", "Invalid elapsed XGBoost labels"))
  }
  if (require_event && !any(finite)) {
    stop("XGBoost AFT training requires at least one observed event.", call. = FALSE)
  }
  d <- xgboost::xgb.DMatrix(matrix, missing = NA, nthread = control$nthread,
                           label_lower_bound = lower, label_upper_bound = upper)
  lo <- audit$lower_single <- xgboost::getinfo(d, "label_lower_bound")
  hi <- audit$upper_single <- xgboost::getinfo(d, "label_upper_bound")
  change <- !is.finite(lo) | (lower > 0 & lo <= 0) | (is.finite(hi) != finite)
  collapse <- window & is.finite(lo) & is.finite(hi) & lo >= hi
  kept <- window & !(collapse | change)
  audit$relative_width_error[kept] <- ((hi[kept] - lo[kept]) - width[kept]) / width[kept]
  audit$relative_displacement[kept] <- pmax(abs(lo[kept] - lower[kept]),
                                           abs(hi[kept] - upper[kept])) / width[kept]
  endpoint <- !window & !change & lower > 0
  audit$relative_displacement[endpoint] <- abs(lo[endpoint] - lower[endpoint]) / lower[endpoint]
  large <- pmax(abs(audit$relative_width_error), audit$relative_displacement, na.rm = TRUE) >
    control$precision_tolerance
  large[is.na(large)] <- FALSE
  audit$status[large] <- "material_rounding"
  audit$status[change] <- "censoring_type_changed"
  audit$status[collapse] <- "interval_collapsed"
  if (any(change | collapse)) {
    stop(.impute_xgb_precision_condition(audit, change | collapse, sample, "error",
                                         "Incompatible XGBoost labels after conversion"))
  }
  if (any(large)) {
    type <- if (control$precision_action == "warn") "warning" else "error"
    condition <- .impute_xgb_precision_condition(audit, large, sample, type,
                                                 "Material XGBoost label rounding")
    if (control$precision_action == "error") stop(condition)
    warning(condition)
  }
  list(matrix = d, audit = audit)
}

.impute_xgb_train <- function(d, control, validation = NULL) {
  params <- c(control[c("max_depth", "eta", "min_child_weight", "lambda", "alpha", "seed", "nthread")],
              list(tree_method = "hist", objective = "survival:aft", eval_metric = "aft-nloglik",
                   aft_loss_distribution = control$error, aft_loss_distribution_scale = control$scale))
  evals <- if (is.null(validation)) list() else list(validation = validation)
  # R's XGBoost binding can use R's RNG as well as the booster seed.
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  saved <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  kind <- RNGkind()
  if ("user-supplied" %in% kind || kind[2L] == "Box-Muller") {
    stop("The current RNG has hidden state and cannot be restored for XGBoost AFT.", call. = FALSE)
  }
  on.exit({
    suppressWarnings(do.call(RNGkind, as.list(kind)))
    if (had_seed) assign(".Random.seed", saved, envir = .GlobalEnv)
    else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  })
  set.seed(as.integer(control$seed), kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  xgboost::xgb.train(params, d, nrounds = as.integer(control$nrounds), evals = evals, verbose = 0)
}

.impute_xgb_tune <- function(tuning, terms, data, intervals, origin, control) {
  fields <- c("error", "scale", "max_depth", "nrounds")
  if (!is.list(tuning) || !setequal(names(tuning), c("validation_rows", "grid")) ||
      anyDuplicated(names(tuning)) || !is.data.frame(tuning$grid) || !nrow(tuning$grid) ||
      !setequal(names(tuning$grid), fields) || anyDuplicated(names(tuning$grid))) {
    stop("Supply tuning with validation_rows and a grid of error, scale, max_depth and nrounds.", call. = FALSE)
  }
  rows <- tuning$validation_rows
  if (!is.numeric(rows) || is.complex(rows) || !is.null(dim(rows)) || !length(rows) ||
      length(rows) >= nrow(data) || any(!is.finite(rows) | rows != trunc(rows) | rows < 1 | rows > nrow(data)) ||
      anyDuplicated(rows)) {
    stop("Supply unique, nonempty validation_rows from the training data, leaving rows to fit.", call. = FALSE)
  }
  grid <- tuning$grid
  candidates <- lapply(seq_len(nrow(grid)), function(i) {
    .impute_xgb_control(utils::modifyList(control, as.list(grid[i, fields, drop = FALSE])))
  })
  train <- .impute_xgb_design(data[-rows, , drop = FALSE], terms)
  val <- .impute_xgb_design(data[rows, , drop = FALSE], terms, train$schema)
  training <- .impute_xgb_labels(train$matrix, intervals[-rows, ], origin, control, "tuning training")
  validation <- .impute_xgb_labels(val$matrix, intervals[rows, ], origin, control, "validation",
                                   require_event = FALSE)
  grid$best_round <- NA_integer_
  grid$validation_loss <- NA_real_
  grid$diagnosis <- NA_character_
  for (i in seq_along(candidates)) {
    trial <- tryCatch(.impute_xgb_train(training$matrix, candidates[[i]], validation$matrix), error = identity)
    if (inherits(trial, "error")) {
      grid$diagnosis[i] <- conditionMessage(trial)
    } else {
      log <- attr(trial, "evaluation_log", exact = TRUE)
      loss <- log$validation_aft_nloglik
      if (length(loss) == candidates[[i]]$nrounds && all(is.finite(loss))) {
        row <- which.min(loss)
        grid$best_round[i] <- as.integer(log$iter[row])
        grid$validation_loss[i] <- loss[row]
        grid$diagnosis[i] <- "ok"
      } else grid$diagnosis[i] <- "validation_loss_unavailable"
    }
  }
  winner <- which.min(grid$validation_loss)
  grid$selected <- seq_len(nrow(grid)) %in% winner
  if (length(winner)) {
    control <- candidates[[winner]]
    control$nrounds <- grid$best_round[winner]
  }
  list(control = control, grid = grid, validation_rows = rows,
       status = if (length(winner)) "ok" else "tuning_unavailable",
       precision = list(training = training$audit, validation = validation$audit))
}

.impute_xgb_fit <- function(formula, data, intervals, origin, control) {
  version <- .impute_xgb_require()
  terms <- .impute_xgb_terms(formula)
  tuning <- if (!is.null(control$tuning)) .impute_xgb_tune(control$tuning, terms, data, intervals, origin, control)
  if (!is.null(tuning)) control <- tuning$control
  design <- .impute_xgb_design(data, terms)
  training <- .impute_xgb_labels(design$matrix, intervals, origin, control, "training")
  fit <- structure(list(booster = NULL, origin = origin, design = design$schema, error = control$error,
                        scale = NA_real_, control = control, version = version, status = "ok",
                        precision = training$audit, tuning = tuning, message = NULL),
                   class = "survic_impute_xgb")
  if (!is.null(tuning) && tuning$status != "ok") {
    fit$status <- tuning$status
    return(fit)
  }
  booster <- tryCatch(.impute_xgb_train(training$matrix, control), error = identity)
  if (inherits(booster, "error")) {
    fit$status <- "training_failed"
    fit$message <- conditionMessage(booster)
    return(fit)
  }
  config <- xgboost::xgb.config(booster)$learner$objective
  error <- config$aft_loss_param$aft_loss_distribution
  scale <- as.numeric(config$aft_loss_param$aft_loss_distribution_scale)
  if (!identical(config$name, "survival:aft") || !identical(error, control$error) ||
      !.impute_xgb_scalar(scale) || scale <= 0) {
    fit$status <- "configuration_unavailable"
    return(fit)
  }
  fit$booster <- booster
  fit$scale <- scale
  fit
}

.impute_xgb_margin <- function(fit, newdata) {
  nthread <- fit$control$nthread
  .impute_xgb_check_nthread(nthread)
  .impute_xgb_require()
  # Prediction uses the booster's thread setting as well as the new DMatrix.
  configured <- xgboost::xgb.config(fit$booster)$learner$generic_param$nthread
  if (!identical(as.character(configured), as.character(nthread))) {
    stop("The XGBoost AFT booster must match the fit's nthread setting. Refit with nthread = 1 or 2.",
         call. = FALSE)
  }
  matrix <- .impute_xgb_design(newdata, fit$design$terms, fit$design)$matrix
  d <- xgboost::xgb.DMatrix(matrix, missing = NA, nthread = nthread)
  margin <- as.numeric(stats::predict(fit$booster, d, outputmargin = TRUE, validate_features = TRUE))
  if (length(margin) != nrow(newdata)) stop("XGBoost AFT margins are misaligned.", call. = FALSE)
  margin
}

.impute_xgb_adapter <- function(fit, newdata, left, right, origin) {
  mu <- .impute_xgb_margin(fit, newdata)
  family <- switch(fit$error, normal = "lognormal", logistic = "loglogistic", extreme = "weibull")
  a <- (log(left - origin) - mu) / fit$scale
  b <- (log(right - origin) - mu) / fit$scale
  function(j, method, p) {
    if (!is.finite(mu[j])) {
      return(list(time = NA_real_, log_probability = NA_real_, status = "margin_unavailable"))
    }
    .imp_aft_conditional(left[j], right[j], origin, a[j], b[j], fit$scale, family, method, p)
  }
}
