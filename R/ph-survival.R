# Convex interpolation on finite time windows, including windows whose
# width would overflow binary64 before division.
.ph_time_fraction <- function(time, left, right) {
  width <- right - left
  wide <- is.infinite(width)
  if (any(wide)) {
    time[wide] <- time[wide] / 2
    left[wide] <- left[wide] / 2
    width[wide] <- right[wide] / 2 - left[wide]
  }
  (time - left) / width
}

# The model scale retains the centered baseline, including when reversal
# to physical units would round very small baseline increments.
.ph_prediction_eta <- function(fit, z) {
  if (!ncol(z)) return(rep(0, nrow(z)))
  scaling <- fit$scaling
  centered <- sweep(z, 2L, scaling$center, "-")
  design <- sweep(centered, 2L, scaling$scale, "/")
  if (any(!is.finite(centered))) {
    # Subtract after scaling if the unscaled difference overflows.
    scaled <- sweep(sweep(z, 2L, scaling$scale, "/"), 2L,
                    scaling$center / scaling$scale, "-")
    design[!is.finite(centered)] <- scaled[!is.finite(centered)]
  }
  gamma <- .ph_beta_unrotated(fit$internal$beta, scaling)
  active <- gamma != 0
  eta <- drop(design[, active, drop = FALSE] %*% gamma[active])
  failed <- !is.finite(eta)
  if (any(failed)) {
    eta[failed] <- drop(z[failed, , drop = FALSE] %*% fit$beta) -
      .ph_shift(fit$beta, scaling)
  }
  eta[!is.finite(eta)] <- NA_real_
  eta
}

.ph_prediction_rows <- function(times, n) {
  if (!is.numeric(times) || is.complex(times) || !is.null(dim(times)) ||
      any(!is.finite(times))) {
    stop("times must be a finite numeric vector.", call. = FALSE)
  }
  time <- rep(seq_along(times), times = n)
  data.frame(profile_index = rep(seq_len(n), each = length(times)), time_index = time,
             time = times[time])
}

# The bounds condition on this fit's coefficients and baseline anchors.
.ph_survival <- function(fit, times, z, type = c("bounds", "step", "linear")) {
  type <- match.arg(type)
  if (!inherits(fit, "survic_ph") || !isTRUE(fit$diagnostics$original_scale_available)) {
    stop("Supply an internal PH fit with representable original-scale parameters.",
         call. = FALSE)
  }
  if (!is.matrix(z) || !is.numeric(z) || is.complex(z) ||
      ncol(z) != length(fit$beta) || any(!is.finite(z)) ||
      (!is.null(colnames(z)) && !identical(colnames(z), names(fit$beta)))) {
    stop("z must be a finite numeric matrix in fitted design column order.", call. = FALSE)
  }
  out <- .ph_prediction_rows(times, nrow(z))
  eta <- .ph_prediction_eta(fit, z)[out$profile_index]
  baseline <- fit$internal$baseline
  left <- findInterval(times, baseline$time)
  on_knot <- c(-Inf, baseline$time)[left + 1L] == times
  right <- left + !on_knot
  hazards <- c(0, baseline$cumulative, Inf)
  low_hazard <- hazards[left + 1L]
  high_hazard <- hazards[right + 1L]
  before_domain <- rep(FALSE, length(times))
  if (!is.null(fit$time_origin)) before_domain <- times < fit$time_origin
  low_hazard[before_domain] <- high_hazard[before_domain] <- 0
  # Test zero jumps directly. Rounded cumulative hazards (or rounded
  # survivals) can coincide even when a positive increment is present.
  zero_jump <- c(FALSE, baseline$increment == 0, FALSE)
  absorbed <- c(FALSE, cumsum(baseline$absorbing) > 0)
  identified <- on_knot | before_domain | zero_jump[right + 1L] | absorbed[left + 1L]

  value <- high_hazard
  value[!identified] <- NA_real_
  if (type == "step") {
    step <- !identified & right <= nrow(baseline)
    value[step] <- low_hazard[step]
  } else if (type == "linear") {
    start <- c(if (is.null(fit$time_origin)) -Inf else fit$time_origin,
               baseline$time)[left + 1L]
    between <- !identified & is.finite(start) & is.finite(high_hazard)
    if (any(between)) {
      stop_at <- baseline$time[right[between]]
      fraction <- .ph_time_fraction(times[between], start[between], stop_at)
      lo <- low_hazard[between]
      hi <- high_hazard[between]
      jump <- hi - lo
      value[between] <- ifelse(fraction <= 0.5, lo + fraction * jump,
                               hi - (1 - fraction) * jump)
    }
  }

  time <- out$time_index
  out$survival <- exp(-exp(eta + log(value[time])))
  out$lower <- exp(-exp(eta + log(high_hazard[time])))
  out$upper <- exp(-exp(eta + log(low_hazard[time])))
  out$identified <- identified[time]
  out$identified[is.na(eta)] <- NA
  attr(out, "fit_status") <- fit$status
  out
}

.ph_predict <- function(object, newdata, times, type = c("step", "linear", "bounds")) {
  type <- match.arg(type)
  if (!inherits(object, "survic_ph") || is.null(object$model)) {
    stop("Supply a formula-based internal PH fit.", call. = FALSE)
  }
  z <- .ph_prediction_design(object$model, newdata, names(object$beta))
  diagnostics <- object$diagnostics
  identification <- diagnostics$identification$status
  available <- isTRUE(diagnostics$optimizer_converged) &&
    isTRUE(diagnostics$original_scale_available) && isTRUE(diagnostics$feasible_internal) &&
    isTRUE(diagnostics$objective_finite) && identification %in%
    c("finite_identified", "finite_stationary", "baseline_only", "weak_identification")
  if (available) {
    out <- .ph_survival(object, times, z, type)
    status <- rep("evaluated", nrow(out))
    status[is.na(out$survival)] <- if (type == "bounds") "conditional_bounds" else
      "undefined_representation"
    status[is.na(out$lower)] <- "numerical_unresolved"
  } else {
    out <- .ph_prediction_rows(times, nrow(z))
    out$survival <- out$lower <- out$upper <- rep(NA_real_, nrow(out))
    out$identified <- rep(NA, nrow(out))
    status <- rep("unavailable_fit", nrow(out))
  }
  out$status <- rep(object$status, nrow(out))
  out$identification_status <- rep(identification, nrow(out))
  out$value_status <- status
  attr(out, "fit_status") <- object$status
  attr(out, "type") <- type
  attr(out, "diagnostics") <- diagnostics
  out
}
