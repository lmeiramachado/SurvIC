#' Evaluate survival from a fitted Turnbull mass distribution
#'
#' @description
#' Evaluate either a conventional step/linear representative or pointwise
#' identification bounds, conditional on the fitted Turnbull support and masses.
#' Neither `step` nor `linear` is the uniquely identified NPMLE survival curve.
#'
#' @param object A `survic_turnbull` object returned by [turnbull()].
#' @param times Finite numeric time points, in the requested output order.
#' @param type One of `"step"`, `"linear"`, or `"bounds"`.
#' @return A data frame containing `time` and `survival` for `step`/`linear`,
#'   or `time`, `lower`, and `upper` for `bounds`. A missing value for a
#'   conventional representation means that the stated convention does not
#'   identify a value at that time, not that the estimated mass is missing.
#' @details
#' `step` places mass at the finite right endpoint of a support region if
#' that endpoint belongs to the region. For a finite right-open region, its
#' contribution is undefined at times inside that region; no out-of-support
#' event time is invented. A region extending to positive infinity has no
#' step representative beyond its left endpoint. `linear` assumes a uniform
#' distribution on every bounded nondegenerate region, preserving point masses
#' for singleton regions. An unbounded region contributes `NA` only where its
#' within-region survival is not fixed by the data. `bounds` reports the
#' sharp pointwise lower/upper survivals over all distributions compatible
#' with the *supplied* regions and masses. Bounds are not confidence limits,
#' and do not capture possible non-uniqueness of the NPMLE mass vector.
#'
#' Survival means `P(T > t)`, including at exact event times. Input times may
#' be empty; their order and duplicates are preserved. Regions and masses are
#' read from `object$regions` and `object$mass` in their original order.
#' A non-converged fit is evaluated with an explicit warning, without refitting.
#'
#' Masses must be finite and nonnegative, with absolute error in their sum no
#' greater than `64 * .Machine$double.eps` (about `1.42e-14`). No normalization
#' or clipping is performed. Compensated sums reduce accumulation error; values
#' can differ from the exact probability range by floating-point roundoff.
#' Object validation checks geometry and relevant stored metadata, but does not
#' reconstruct the likelihood or certify that an object was never edited.
#' @examples
#' fit <- turnbull(c(1, 4), c(3, 7))
#' surv_at(fit, c(1, 2, 3, 5, 7), "bounds")
#' surv_at(fit, c(1, 2, 3, 5, 7), "linear")
#' @export
surv_at <- function(object, times, type = c("step", "linear", "bounds")) {
  type <- match.arg(type)
  if (!inherits(object, "survic_turnbull") || !is.list(object) ||
      !is.null(dim(object))) {
    stop("`object` must be a fitted `survic_turnbull` object.", call. = FALSE)
  }
  real_vector <- function(x) {
    (is.double(x) || is.integer(x)) && !is.object(x) && is.null(dim(x))
  }
  if (!real_vector(times) ||
      anyNA(times) || any(!is.finite(times))) {
    stop("`times` must be a finite numeric vector without missing values.", call. = FALSE)
  }
  fail <- function(message) stop(message, call. = FALSE)
  record <- function(x, required, label) {
    if (!is.list(x) || !is.null(dim(x)) || is.null(names(x)) ||
        anyNA(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x)) ||
        !all(required %in% names(x))) {
      fail(paste0("Invalid `", label, "`: missing or duplicated fields."))
    }
  }
  rows <- function(bad, message) {
    at <- which(bad)
    if (length(at)) fail(paste0(message, " Region positions: ",
      paste(at[seq_len(min(10L, length(at)))], collapse = ", "),
      if (length(at) > 10L) ", ..." else "", "."))
  }
  record(object, c("regions", "mass", "dimensions", "time_origin", "converged",
                   "status", "kkt_residual", "control", "diagnostics"), "object")
  tab <- object[["regions"]]
  mass <- object[["mass"]]
  needed <- c("region", "left", "right", "left_closed", "right_closed", "point", "unbounded")
  if (!is.data.frame(tab) || !identical(names(tab), needed) || nrow(tab) == 0L) {
    fail("`object$regions` must be a nonempty data frame with the seven Turnbull region columns in order.")
  }
  m <- nrow(tab)
  for (name in needed) {
    x <- tab[[name]]
    numeric_column <- name %in% c("region", "left", "right")
    valid_type <- if (numeric_column) real_vector(x) else
      is.logical(x) && !is.object(x) && is.null(dim(x))
    if (!valid_type || length(x) != m || anyNA(x)) {
      fail(paste0("Invalid region column `", name,
                  "`: expected a nonmissing vector of length ", m, " without dimensions."))
    }
  }
  rows(duplicated(tab$region), "Duplicated region identifiers.")
  if (!identical(tab$region, seq_len(m))) {
    fail("Region identifiers must be the integer sequence 1, ..., n_regions in mass order.")
  }
  if (!real_vector(mass) || length(mass) != m) {
    fail("`object$mass` must be a numeric vector without dimensions, one value per region.")
  }
  rows(!is.finite(mass) | mass < 0, "Invalid mass: expected finite nonnegative values.")
  mass_tolerance <- 64 * .Machine$double.eps
  total_mass <- sum(mass)
  if (!is.finite(total_mass) || abs(total_mass - 1) > mass_tolerance) {
    fail(sprintf("Masses must sum to 1 within absolute tolerance %.17g; sum is %.17g. No normalization is performed.",
                 mass_tolerance, total_mass))
  }
  L <- tab$left; R <- tab$right
  lc <- tab$left_closed; rc <- tab$right_closed; pt <- tab$point
  rows(L > R | L == Inf | R == -Inf, "Invalid support endpoints.")
  rows((is.infinite(L) & lc) | (is.infinite(R) & rc), "Infinite endpoints must be open.")
  rows(L == R & !(lc & rc), "Empty region: equal endpoints must both be closed.")
  rows(pt != (L == R & lc & rc), "Inconsistent `point` indicator.")
  rows(tab$unbounded != (!is.finite(L) | !is.finite(R)), "Inconsistent `unbounded` indicator.")
  rows(duplicated(tab[c("left", "right", "left_closed", "right_closed")]), "Duplicated support regions.")
  if (m > 1L) {
    at <- seq.int(2L, m)
    rows(c(FALSE, L[at] < R[at - 1L] |
      (L[at] == R[at - 1L] & lc[at] & rc[at - 1L])),
      "Support regions must be ordered and disjoint, including shared endpoints.")
  }
  origin <- object[["time_origin"]]
  if (!is.null(origin)) {
    if (!real_vector(origin) || length(origin) != 1L || !is.finite(origin)) {
      fail("`object$time_origin` must be NULL or a finite numeric scalar.")
    }
    rows(L < origin, "Support region lies below `time_origin`.")
  }
  dims <- object[["dimensions"]]
  if (!real_vector(dims) ||
      !identical(names(dims), c("n_observations", "n_active", "n_regions")) ||
      any(!is.finite(dims)) || any(dims < 1 | dims != floor(dims)) ||
      dims[["n_active"]] > dims[["n_observations"]] || dims[["n_regions"]] != m) {
    fail("Invalid `object$dimensions`: counts must be positive integers and match the regions.")
  }
  d <- object[["diagnostics"]]
  record(d, c("support", "em"), "object$diagnostics")
  record(d[["support"]], c("n_observations", "n_active", "n_regions"), "diagnostics$support")
  record(d[["em"]], c("n_observations", "n_regions", "tolerance"), "diagnostics$em")
  count_equal <- function(value, expected, label) {
    if (!real_vector(value) || length(value) != 1L || !is.finite(value) || value != expected) {
      fail(paste0("Inconsistent region/count metadata in `", label, "`."))
    }
  }
  for (name in names(dims)) count_equal(d[["support"]][[name]], dims[[name]],
                                       paste0("diagnostics$support$", name))
  count_equal(d[["em"]][["n_regions"]], m, "diagnostics$em$n_regions")
  count_equal(d[["em"]][["n_observations"]], dims[["n_active"]], "diagnostics$em$n_observations")
  record(object[["control"]], "tol", "object$control")
  tol <- object[["control"]][["tol"]]
  if (!real_vector(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0 || tol >= 1) {
    fail("`object$control$tol` must be a finite scalar strictly between 0 and 1.")
  }
  count_equal(d[["em"]][["tolerance"]], tol, "diagnostics$em$tolerance")
  converged <- object[["converged"]]
  gap <- object[["kkt_residual"]]
  status <- object[["status"]]
  if (!is.logical(converged) || is.object(converged) || !is.null(dim(converged)) ||
      length(converged) != 1L || is.na(converged)) {
    fail("`object$converged` must be a nonmissing logical scalar.")
  }
  if (!real_vector(gap) || length(gap) != 1L || is.na(gap) || gap < 0 ||
      converged != (is.finite(gap) && gap <= tol) ||
      !identical(status, if (converged) "kkt_satisfied" else "maxit_reached")) {
    fail("Inconsistent convergence metadata: check `status`, `kkt_residual`, `converged` and `control$tol`.")
  }
  if (!converged) {
    warning("Survival is evaluated from a fit whose convergence has not been confirmed (`converged = FALSE`); supplied masses are used without refitting.",
            call. = FALSE)
  }
  out <- data.frame(time = as.numeric(times))
  if (type == "bounds") {
    lo <- hi <- lo_carry <- hi_carry <- numeric(length(times))
    for (j in seq_len(m)) {
      if (mass[j] == 0) next
      # Entire J_j lies strictly above t iff its infimum is above t, or
      # its infimum equals t but is not included in J_j.
      sure <- (times < L[j]) | (times == L[j] & !lc[j])
      # Some value of J_j is above t iff sup(J_j) > t.
      possible <- times < R[j]
      # Kahan accumulation; no normalization or range clipping.
      add <- mass[j] * as.numeric(sure) - lo_carry
      next_lo <- lo + add
      lo_carry <- (next_lo - lo) - add
      lo <- next_lo
      add <- mass[j] * as.numeric(possible) - hi_carry
      next_hi <- hi + add
      hi_carry <- (next_hi - hi) - add
      hi <- next_hi
    }
    out$lower <- lo
    out$upper <- hi
    return(out)
  }
  value <- carry <- numeric(length(times))
  unknown <- rep(FALSE, length(times))
  for (j in seq_len(m)) {
    if (mass[j] == 0) next
    if (pt[j]) {
      contribution <- as.numeric(times < R[j])
    } else if (type == "step") {
      if (is.finite(R[j]) && rc[j]) {
        contribution <- as.numeric(times < R[j])
      } else {
        # If t is at/below the excluded left endpoint, all possible
        # failures are later. If t is at/above the right endpoint,
        # all failures (if bounded) are earlier. Otherwise undefined.
        contribution <- rep(NA_real_, length(times))
        certain_one <- (times < L[j]) | (times == L[j] & !lc[j])
        certain_zero <- is.finite(R[j]) & times >= R[j]
        contribution[certain_one] <- 1
        contribution[certain_zero] <- 0
      }
    } else if (is.finite(L[j]) && is.finite(R[j])) {
      # Uniform mass on the interval interior; endpoint inclusion has
      # no effect on a continuous distribution.
      contribution <- numeric(length(times))
      contribution[times <= L[j]] <- 1
      interior <- times > L[j] & times < R[j]
      # Numerically safer than (R-t)/(R-L) if subtraction overflows.
      if (any(interior)) {
        width <- R[j] - L[j]
        if (is.finite(width) && width > 0) {
          contribution[interior] <- (R[j] - times[interior]) / width
        } else {
          # Very wide intervals can overflow a naive width. Ratios
          # of half-scaled values avoid this for finite endpoints.
          contribution[interior] <- ((R[j] / 2) - (times[interior] / 2)) /
            ((R[j] / 2) - (L[j] / 2))
        }
      }
    } else {
      # No uniform distribution on an unbounded support interval.
      contribution <- rep(NA_real_, length(times))
      certain_one <- (times < L[j]) | (times == L[j] & !lc[j])
      certain_zero <- is.finite(R[j]) & times >= R[j]
      contribution[certain_one] <- 1
      contribution[certain_zero] <- 0
    }
    unknown <- unknown | is.na(contribution)
    contribution[is.na(contribution)] <- 0
    add <- mass[j] * contribution - carry
    next_value <- value + add
    carry <- (next_value - value) - add
    value <- next_value
  }
  value[unknown] <- NA_real_
  out$survival <- value
  out
}
