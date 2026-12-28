# Grouping remains categorical. A factor call explicitly converts one
# data column; it does not add terms to a comparison model.
.survic_formula_function <- function(expr) {
  head <- expr[[1L]]
  if (is.symbol(head)) return(as.character(head))
  if (is.call(head) && identical(head[[1L]], as.name("::"))) return(as.character(head[[3L]]))
  ""
}

.survic_group_name <- function(expr) {
  if (is.symbol(expr)) as.character(expr) else paste(deparse(expr, width.cutoff = 500L), collapse = " ")
}

.survic_group_column <- function(expr, data, envir) {
  column <- expr
  if (is.call(expr) && .survic_formula_function(expr) %in% c("factor", "as.factor")) {
    args <- as.list(expr)[-1L]
    if (length(args)) column <- if ("x" %in% names(args)) args$x else args[[1L]]
  }
  if (!is.symbol(column) || !as.character(column) %in% names(data) ||
      as.character(column) %in% c(".", "...")) {
    stop("Each grouping term must name one categorical column or use factor() or as.factor() on a column in data.",
         call. = FALSE)
  }
  eval(expr, data, envir)
}

.survic_input_schema <- function(terms, data) {
  predictors <- intersect(all.vars(stats::delete.response(terms)), names(data))
  categorical <- Filter(function(x) is.factor(x) || is.character(x), data[predictors])
  list(predictors = predictors,
       input_levels = lapply(categorical, function(x) levels(droplevels(as.factor(x)))),
       input_factor = vapply(categorical, is.factor, FALSE),
       input_ordered = vapply(categorical, is.ordered, FALSE))
}

.survic_predictor_input <- function(model, newdata) {
  if (!all(model$predictors %in% names(newdata))) {
    stop("newdata is missing a fitted predictor.", call. = FALSE)
  }
  .survic_require_profiles(newdata[model$predictors])
  for (name in names(model$input_levels)) {
    value <- newdata[[name]]
    if ((!is.factor(value) && !is.character(value)) || !is.null(dim(value))) {
      stop("Predictor '", name, "' must supply category labels.", call. = FALSE)
    }
    value <- as.character(value)
    levels <- model$input_levels[[name]]
    if (any(!value %in% levels)) stop("Predictor '", name, "' has an unknown factor level.", call. = FALSE)
    newdata[[name]] <- if (model$input_factor[[name]]) {
      factor(value, levels = levels, ordered = model$input_ordered[[name]])
    } else value
  }
  newdata
}

.survic_check_basis_terms <- function(terms) {
  adaptive <- c("scale", "poly", "ns", "bs")
  nested <- function(x) {
    is.call(x) && (.survic_formula_function(x) %in% adaptive ||
      any(vapply(as.list(x)[-1L], nested, FALSE)))
  }
  variables <- as.list(attr(stats::delete.response(terms), "variables"))[-1L]
  if (any(vapply(variables, function(x) is.call(x) &&
                 .survic_formula_function(x) == "offset", FALSE))) {
    stop("Offsets are unsupported.", call. = FALSE)
  }
  invalid <- vapply(variables, function(x) {
    is.call(x) && any(vapply(as.list(x)[-1L], nested, FALSE))
  }, FALSE)
  if (any(invalid)) {
    stop("Use scale(), poly(), ns() and bs() as direct formula terms so their fitted parameters can be reused.",
         call. = FALSE)
  }
}

.survic_prediction_terms <- function(frame) {
  terms <- stats::terms(frame)
  vars <- attr(terms, "variables")
  pred <- attr(terms, "predvars")
  if (length(pred)) {
    for (i in seq_len(ncol(frame))) {
      if (is.call(vars[[i + 1L]]) && .survic_formula_function(vars[[i + 1L]]) == "scale") {
        # Also freeze base::scale(), whose qualified call can evade the
        # default makepredictcall method on supported R releases.
        term <- pred[[i + 1L]]
        center <- attr(frame[[i]], "scaled:center")
        spread <- attr(frame[[i]], "scaled:scale")
        arg <- match.call(base::scale, term)$x
        pred[[i + 1L]] <- as.call(list(term[[1L]], arg,
          center = if (is.null(center)) FALSE else center,
          scale = if (is.null(spread)) FALSE else spread))
      }
    }
    attr(terms, "predvars") <- pred
  }
  terms
}
