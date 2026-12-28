# Keep missing-case selection at the public data boundary. The interval
# validator and the estimation kernels still receive complete observations.
.survic_na_omit <- function(action) {
  if (is.character(action) && length(action) == 1L) {
    action <- switch(action, na.omit = stats::na.omit, na.fail = stats::na.fail, NULL)
  }
  if (identical(action, stats::na.omit)) return(TRUE)
  if (identical(action, stats::na.fail)) return(FALSE)
  stop("`na.action` must be na.omit or na.fail.", call. = FALSE)
}

.survic_response_missing <- function(left, right = NULL) {
  if (inherits(left, "Surv")) {
    z <- unclass(left)
    if (!is.null(right) || !identical(attr(left, "type"), "interval") ||
        !is.matrix(z) || ncol(z) != 3L || !is.numeric(z) || is.complex(z)) {
      .ic_validate(left, right)
    }
    status <- z[, 3L]
    return((is.na(status) & is.na(z[, 1L])) |
      (status %in% 0:3 & is.na(z[, 1L])) |
      (status %in% 3L & is.na(z[, 2L])))
  }
  endpoint <- function(x) is.null(dim(x)) &&
    ((is.numeric(x) && !is.complex(x)) || (is.logical(x) && all(is.na(x))))
  if (!endpoint(left) || !endpoint(right) || length(left) != length(right) ||
      any(is.nan(left) | is.nan(right))) .ic_validate(left, right)
  is.na(left) & is.na(right)
}

.survic_predictor_missing <- function(frame, context = "covariates") {
  missing <- rep(FALSE, nrow(frame))
  for (name in names(frame)) {
    value <- frame[[name]]
    if (is.numeric(value) && any(is.nan(value) | is.infinite(value))) {
      stop("Invalid NaN or infinite values in ", context, " column `", name, "`.",
           call. = FALSE)
    }
    bad <- is.na(value)
    if (is.matrix(bad)) bad <- rowSums(bad) > 0
    missing <- missing | bad
  }
  missing
}

.survic_require_profiles <- function(frame) {
  missing <- .survic_predictor_missing(frame, "newdata")
  if (any(missing)) {
    stop("Missing predictors in newdata. Profile rows: ",
         paste(which(missing), collapse = ", "), ".", call. = FALSE)
  }
}

.survic_cases <- function(left, right = NULL, predictors = NULL, weights = NULL,
                          ids = NULL, na.action, row_names = NULL, groups = FALSE,
                          time_origin = NULL) {
  allow <- .survic_na_omit(na.action)
  response_na <- .survic_response_missing(left, right)
  n <- length(response_na)
  if (!is.null(weights)) {
    if (!is.numeric(weights) || is.complex(weights) || !is.null(dim(weights)) ||
        length(weights) != n) {
      stop("`weights` must be a numeric vector without dimensions, of length n.", call. = FALSE)
    }
    invalid <- which(is.nan(weights) | is.infinite(weights) | weights < 0)
    if (length(invalid)) {
      stop("`weights` must be finite nonnegative numeric values. Observations: ",
           paste(utils::head(invalid, 10L), collapse = ", "),
           if (length(invalid) > 10L) ", ...", ".", call. = FALSE)
    }
  }
  if (!is.null(ids) && (!is.null(dim(ids)) || length(ids) != n ||
      !((is.numeric(ids) && !is.complex(ids)) || is.character(ids)) ||
      anyNA(ids) || anyDuplicated(ids))) {
    stop("`ids` must be unique, nonmissing numeric or character values of length n.", call. = FALSE)
  }
  covariate_na <- if (is.null(predictors)) rep(FALSE, n) else .survic_predictor_missing(predictors)
  weight_na <- if (is.null(weights)) rep(FALSE, n) else is.na(weights)
  omitted <- which(response_na | covariate_na | weight_na)
  if (!length(omitted)) return(NULL)
  if (!allow || length(omitted) == n) {
    cause <- c(if (groups && any(covariate_na)) " Missing categories in the grouping variables.",
               if (any(weight_na)) " Missing observation weights.")
    stop(if (!allow) "Missing values in analysis variables." else
           "No observations remain after excluding missing values.",
         cause, " Original rows: ", paste(omitted, collapse = ", "), ".", call. = FALSE)
  }
  # A missing predictor or weight must not hide an invalid observed interval.
  observed <- which(!response_na)
  if (inherits(left, "Surv")) {
    .ic_validate(left[observed, , drop = FALSE], time_origin = time_origin)
  } else {
    .ic_validate(left[observed], right[observed], time_origin = time_origin)
  }
  .survic_cases_record(n, omitted, ids, row_names)
}

.survic_cases_record <- function(n, omitted, ids = NULL, row_names = NULL) {
  removed <- structure(omitted, class = "omit")
  if (!is.null(row_names)) names(removed) <- row_names[omitted]
  list(n_original = n, rows = setdiff(seq_len(n), omitted), omitted = removed,
       ids_omitted = if (is.null(ids)) omitted else ids[omitted])
}

.survic_attach_cases <- function(object, cases) {
  if (!is.null(cases)) {
    attr(object, "analysis_sample") <- cases
    attr(object, "na.action") <- cases$omitted
  }
  object
}

.survic_model_cases <- function(frame, data, na.action, time_origin) {
  .survic_cases(stats::model.response(frame), predictors = frame[-1L],
                na.action = na.action, row_names = row.names(data), time_origin = time_origin)
}

.survic_subset_frame <- function(frame, keep) {
  terms <- stats::terms(frame)
  frame <- droplevels(frame[keep, , drop = FALSE])
  attr(frame, "terms") <- terms
  frame
}

.survic_print_cases <- function(object) {
  cases <- attr(object, "analysis_sample", exact = TRUE)
  if (length(cases$omitted)) {
    cat("(", length(cases$omitted), " observations deleted due to missing values)\n", sep = "")
  }
  if (length(cases$empty_groups)) {
    cat("Groups with no eligible observations: ", paste(cases$empty_groups, collapse = ", "), ".\n", sep = "")
  }
}
