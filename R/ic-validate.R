# Internal input validation for interval-censored observations.
# Copyright (c) 2026 SurvIC contributors.
# Original implementation: no code copied from survival or other packages.
#
# Validate and standardize interval-censored observations
#
# Internal function. Supports numeric bounds or a `survival::Surv` object
# of type `"interval"` (the internal representation of `"interval2"`).
# left: Numeric lower endpoints, or a `Surv` interval object.
# right: Numeric upper endpoints if `left` is numeric.
#   Dimensionless logical vectors containing only NA are also accepted as
#   missing endpoints. Matrices, arrays, Date and difftime are not supported.
# weights: Optional nonnegative observation weights (at least one positive).
# ids: Optional unique, nonmissing observation identifiers.
# time_origin: Optional finite lower bound of event-time domain.
# Returns: A `survic_intervals` data frame containing `id`, `left`,
#   `right`, `type`, and `weight`. Missing one-sided numeric bounds
#   are standardized to `-Inf` (left censoring) or `Inf` (right censoring).
.ic_validate <- function(left, right = NULL, weights = NULL, ids = NULL,
                         time_origin = NULL) {
  # Report row positions, independent of whether user-supplied ids are valid.
  reject_rows <- function(bad, message) {
    rows <- which(bad)
    if (length(rows)) {
      shown <- paste(rows[seq_len(min(length(rows), 10L))], collapse = ", ")
      if (length(rows) > 10L) shown <- paste0(shown, ", ...")
      stop(message, " Observations: ", shown, ".", call. = FALSE)
    }
  }

  if (!is.null(time_origin)) {
    if (!is.numeric(time_origin) || is.complex(time_origin) ||
        !is.null(dim(time_origin)) ||
        length(time_origin) != 1L ||
        is.na(time_origin) || !is.finite(time_origin)) {
      stop("`time_origin` must be a single finite numeric value or NULL.",
           call. = FALSE)
    }
  }

  if (inherits(left, "Surv")) {
    if (!is.null(right)) {
      stop("Do not supply `right` when `left` is a Surv object.", call. = FALSE)
    }
    if (!identical(attr(left, "type"), "interval")) {
      stop("Only Surv objects with interval-censoring type are supported.",
           call. = FALSE)
    }
    s <- unclass(left)
    if (!is.matrix(s) || ncol(s) != 3L || !is.numeric(s) || is.complex(s)) {
      stop("Malformed Surv interval object.", call. = FALSE)
    }
    status <- s[, 3L]
    reject_rows(is.na(status) | !status %in% 0:3,
                "Surv object has missing or invalid censoring statuses.")
    # survival::Surv(interval2) stores time1 as the sole finite bound
    # for both left and right censoring; time2 is only meaningful for status 3.
    n <- nrow(s)
    L <- rep(-Inf, n)
    R <- rep(Inf, n)
    exact <- status == 1
    interval <- status == 3
    right_cens <- status == 0
    left_cens <- status == 2
    L[right_cens | exact | interval] <- s[right_cens | exact | interval, 1L]
    R[left_cens | exact] <- s[left_cens | exact, 1L]
    R[interval] <- s[interval, 2L]
    kind <- c("right", "exact", "left", "interval")[status + 1L]
    # A Surv constructor (or a modified object) can retain status 3 even for
    # equal/infinite bounds. Reject it rather than reinterpret the event set.
    reject_rows(!is.finite(s[, 1L]) |
                  (interval & (!is.finite(s[, 2L]) | L >= R)),
                paste0("Incoherent Surv censoring type and endpoints: ",
                       "codes 0, 1 and 2 require finite time1; ",
                       "code 3 requires finite time1 < time2."))
  } else {
    numeric_endpoint <- function(x) {
      is.null(dim(x)) &&
        ((is.numeric(x) && !is.complex(x)) ||
           (is.logical(x) && all(is.na(x))))
    }
    if (!numeric_endpoint(left) || !numeric_endpoint(right)) {
      stop(paste0("`left` and `right` must be numeric vectors without ",
                  "dimensions (or logical vectors containing only NA)."),
           call. = FALSE)
    }
    if (length(left) != length(right)) {
      stop("`left` and `right` must have equal length.", call. = FALSE)
    }
    n <- length(left)
    if (n == 0L) stop("At least one observation is required.", call. = FALSE)
    reject_rows(is.nan(left) | is.nan(right), "NaN endpoints are not allowed.")
    reject_rows(is.na(left) & is.na(right),
                "An observation cannot have both endpoints missing.")
    # Single NA has exactly the directional meaning used by Surv(interval2).
    L <- as.numeric(left)
    R <- as.numeric(right)
    L[is.na(L)] <- -Inf
    R[is.na(R)] <- Inf
    reject_rows(L == Inf | R == -Inf,
                "A lower bound cannot be +Inf; an upper bound cannot be -Inf.")
    kind <- ifelse(is.infinite(L), "left",
                   ifelse(is.infinite(R), "right",
                          ifelse(L == R, "exact", "interval")))
  }

  if (length(L) == 0L) stop("At least one observation is required.", call. = FALSE)
  reject_rows(is.na(L) | is.na(R) | (!is.finite(L) & L != -Inf) |
                (!is.finite(R) & R != Inf), "Invalid or missing interval endpoint.")
  reject_rows(L > R, "All intervals must satisfy left <= right.")
  reject_rows(L == -Inf & R == Inf,
              "Completely uninformative (-Inf, Inf) observations are not supported.")
  if (!is.null(time_origin)) {
    reject_rows((is.finite(L) & L < time_origin) |
                  (is.finite(R) & R < time_origin),
                "Finite endpoints must be >= `time_origin`.")
  }
  if (is.null(weights)) weights <- rep(1, length(L))
  if (!is.numeric(weights) || is.complex(weights) || !is.null(dim(weights)) ||
      length(weights) != length(L)) {
    stop("`weights` must be a numeric vector without dimensions, of length n.",
         call. = FALSE)
  }
  reject_rows(!is.finite(weights) | weights < 0,
              "`weights` must be finite nonnegative numeric values.")
  # Testing positivity avoids overflow of sum(weights); retain original scale.
  if (!any(weights > 0)) {
    stop("`weights` must contain at least one positive value.", call. = FALSE)
  }
  if (is.null(ids)) ids <- seq_along(L)
  if (!is.null(dim(ids)) || length(ids) != length(L) ||
      !((is.numeric(ids) && !is.complex(ids)) || is.character(ids))) {
    stop(paste0("`ids` must be a numeric or character vector without ",
                "dimensions, of length n."),
         call. = FALSE)
  }
  reject_rows(is.na(ids), "`ids` must be nonmissing.")
  reject_rows(duplicated(ids), "`ids` must be unique; repeated identifiers.")

  ans <- data.frame(id = ids, left = as.numeric(L), right = as.numeric(R),
                    type = kind, weight = as.numeric(weights),
                    stringsAsFactors = FALSE)
  class(ans) <- c("survic_intervals", "data.frame")
  attr(ans, "time_origin") <- time_origin
  ans
}
