.imp_region_result <- function(status, time = NA_real_, log_probability = NA_real_, ...) {
  c(list(status = status, time = time, log_probability = log_probability), list(...))
}

.imp_region_log_width <- function(l, r) {
  w <- r - l
  wide <- is.infinite(w) & is.finite(l) & is.finite(r)
  w[wide] <- r[wide] / 2 - l[wide] / 2
  log(w) + ifelse(wide, log(2), 0)
}

.imp_region_mix <- function(logmass) {
  shift <- max(logmass)
  relative <- exp(logmass - shift)
  if (any(relative == 0)) return(NULL)
  total <- sum(relative)
  if (any(relative / total == 0)) return(NULL)
  list(relative = relative, log_total = shift + log(total))
}

.imp_region_quantile <- function(weight, p) {
  cumulative <- cumsum(weight)
  index <- which(cumulative >= p * sum(weight))[1L]
  before <- if (index == 1L) 0 else cumulative[index - 1L]
  fraction <- (p * sum(weight) - before) / weight[index]
  c(index = unname(index), fraction = unname(max(0, min(1, fraction))))
}

.imp_region_balance <- function(inside, outside) {
  balance <- numeric()
  for (mass in inside) balance <- .turnbull_quantile_add(balance, mass)
  for (mass in outside) balance <- .turnbull_quantile_add(balance, -mass)
  balance
}

.imp_region_median <- function(weight) {
  balance <- .imp_region_balance(numeric(), weight)
  for (i in seq_along(weight)) {
    before <- balance
    mass <- weight[i]
    balance <- .turnbull_quantile_add(.turnbull_quantile_add(balance, mass), mass)
    if (.turnbull_quantile_sign(balance) >= 0L) {
      fraction <- if (!length(balance)) 1 else -sum(before) / (2 * mass)
      return(c(index = i, fraction = max(0, min(1, fraction))))
    }
  }
}

.imp_region_overlap <- function(regions, L, R) {
  a <- pmax(regions$left, L)
  b <- pmin(regions$right, R)
  closed_a <- a > L & (a > regions$left | regions$left_closed) &
    (a < regions$right | regions$right_closed)
  closed_b <- b > L & (b < regions$right | regions$right_closed) &
    (b > regions$left | regions$left_closed)
  whole <- (regions$left > L | (regions$left == L & !regions$left_closed)) &
    regions$right <= R
  keep <- a < b | (a == b & closed_a & closed_b)
  data.frame(a, b, closed_a, closed_b, whole, keep)
}

# For an extremal conditional mean, include optional components in endpoint
# order. The extrema occur at a prefix with every included component full.
.imp_region_extreme_mean <- function(values, masses, whole, decreasing) {
  optional <- which(!whole)
  optional <- optional[order(values[optional], decreasing = decreasing)]
  fixed <- which(whole)
  use <- c(fixed, optional)
  prefix <- seq_along(use)
  valid <- prefix >= max(1L, length(fixed))
  if (any(!is.finite(values))) {
    if (any(values == (if (decreasing) Inf else -Inf))) return(if (decreasing) Inf else -Inf)
  }
  scale <- max(abs(values))
  if (scale == 0) return(0)
  means <- scale * (cumsum(masses[use] * (values[use] / scale)) / cumsum(masses[use]))[valid]
  if (decreasing) max(means) else min(means)
}

.imp_region_max_cdf_half <- function(eligible, relative, whole) {
  inside <- relative[eligible]
  outside_fixed <- relative[whole & !eligible]
  length(inside) > 0L && .turnbull_quantile_sign(.imp_region_balance(inside, outside_fixed)) >= 0L
}

.imp_region_bounds <- function(intersection, relative, method) {
  a <- intersection$a
  b <- intersection$b
  whole <- intersection$whole
  if (method == "mean") {
    lo <- .imp_region_extreme_mean(a, relative, whole, FALSE)
    hi <- .imp_region_extreme_mean(b, relative, whole, TRUE)
    attained <- function(closed, value) {
      if (!is.finite(value)) return(FALSE)
      if (all(whole)) return(all(closed))
      # For optional components, this only asserts attainment when the
      # endpoint construction itself supplies a witness.
      NA
    }
    return(list(lower = lo, upper = hi,
                lower_attained = attained(intersection$closed_a, lo),
                upper_attained = attained(intersection$closed_b, hi)))
  }
  # Infimum of the lower median. At a candidate cutoff, optional mass
  # below it can be retained and optional mass above it discarded.
  lower <- sort(unique(a))
  lo <- lower[which(vapply(lower, function(t) .imp_region_max_cdf_half(a <= t, relative, whole), FALSE))[1L]]
  upper <- sort(unique(b))
  guaranteed <- function(t) {
    inside_fixed <- relative[whole & b <= t]
    outside <- relative[b > t]
    !length(outside) || (length(inside_fixed) > 0L &&
      .turnbull_quantile_sign(.imp_region_balance(inside_fixed, outside)) >= 0L)
  }
  hi <- upper[which(vapply(upper, guaranteed, FALSE))[1L]]
  eligible <- a < lo | (a == lo & intersection$closed_a)
  list(lower = lo, upper = hi,
       lower_attained = is.finite(lo) && .imp_region_max_cdf_half(eligible, relative, whole),
       upper_attained = if (is.finite(hi) && all(intersection$closed_b)) TRUE else NA)
}

.imp_region_weighted_mean <- function(x, w) {
  scale <- max(abs(x))
  if (scale == 0) return(0)
  v <- x / scale
  scale * max(min(v), min(max(v), sum(w * v) / sum(w)))
}

# Shared law: disjoint ordered pieces carrying model probabilities.
.imp_region_evaluate <- function(intersection, logmass, method, representation, p = .5,
                                 hazard = NULL, log_survival = 0, median_mass = NULL) {
  if (!length(logmass)) return(.imp_region_result("zero_interval_probability"))
  if (any(!is.finite(logmass))) return(.imp_region_result("numerical_unresolved"))
  probability <- .imp_region_mix(logmass)
  if (is.null(probability)) return(.imp_region_result("numerical_unresolved"))
  w <- probability$relative
  if (is.null(median_mass)) median_mass <- w
  if (representation == "bounds") {
    bounds <- .imp_region_bounds(intersection, if (method == "median") median_mass else w, method)
    partial <- any(!intersection$whole)
    return(do.call(.imp_region_result, c(list(status = "conditional_bounds",
       log_probability = if (partial) NA_real_ else log_survival + probability$log_total),
       bounds, list(probability_may_be_zero = !any(intersection$whole)))))
  }
  a <- intersection$a
  b <- intersection$b
  if (method == "mean") {
    fractions <- if (is.null(hazard)) .5 else .imp_region_exp_mean_fraction(hazard)
    centers <- (1 - fractions) * a + fractions * b
    point <- a == b
    centers[point] <- a[point]
    value <- .imp_region_weighted_mean(centers, w)
  } else {
    item <- if (method == "median") .imp_region_median(median_mass) else .imp_region_quantile(w, p)
    i <- item[["index"]]
    fraction <- item[["fraction"]]
    if (!is.null(hazard)) fraction <- .imp_region_exp_quantile_fraction(hazard[i], fraction)
    # A degenerate component has a single exact time, independent of the
    # within-component quantile. Interpolating it can leave the window.
    value <- if (a[i] == b[i]) a[i] else (1 - fraction) * a[i] + fraction * b[i]
  }
  .imp_region_result("ok", value, log_survival + probability$log_total)
}

.imp_region_turnbull <- function(regions, masses, L, R, method = "mean",
                                 representation = "uniform", p = .5) {
  overlap <- .imp_region_overlap(regions, L, R)
  relevant <- masses > 0 & overlap$keep
  if (representation == "step") {
    valid <- is.finite(regions$right) & regions$right_closed
    if (any(relevant & !valid)) return(.imp_region_result("undefined_step_region"))
    use <- relevant & regions$right > L & regions$right <= R
    overlap$a <- overlap$b <- regions$right
    overlap$whole <- TRUE
    logmass <- log(masses[use])
  } else {
    use <- relevant
    if (representation == "uniform") {
      if (any(use & (!is.finite(regions$left) | !is.finite(regions$right)))) {
        return(.imp_region_result("undefined_uniform_region"))
      }
      use <- use & (overlap$a < overlap$b | regions$left == regions$right)
    }
    logmass <- log(masses[use])
    if (representation == "uniform") {
      continuous <- regions$left[use] < regions$right[use]
      q <- which(use)[continuous]
      logmass[continuous] <- logmass[continuous] +
        pmin(0, .imp_region_log_width(overlap$a[q], overlap$b[q]) -
               .imp_region_log_width(regions$left[q], regions$right[q]))
    }
  }
  # Avoid a log round-trip for median comparisons. For clipped continuous
  # pieces use direct products when the widths and positive masses survive
  # rounding. The log-scale weights still cover extreme width ratios.
  median_mass <- if (method == "median") masses[use]
  if (method == "median" && representation == "uniform") {
    clipped <- which(!overlap$whole[use] & regions$left[use] < regions$right[use])
    idx <- which(use)[clipped]
    width <- regions$right[idx] - regions$left[idx]
    retained <- overlap$b[idx] - overlap$a[idx]
    if (all(is.finite(width) & is.finite(retained))) {
      median_mass[clipped] <- median_mass[clipped] * (retained / width)
      if (any(median_mass == 0)) median_mass <- NULL
    } else median_mass <- NULL
  }
  .imp_region_evaluate(overlap[use, , drop = FALSE], logmass, method, representation, p,
                       median_mass = median_mass)
}
