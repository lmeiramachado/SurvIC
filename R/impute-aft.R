.impute_aft_fit_status <- function(fit) {
  if (is.character(fit$status) && length(fit$status) == 1L &&
      !is.na(fit$status) && fit$status != "ok") return(fit$status)
  if (!identical(fit$status, "ok") || !identical(fit$existence$status, "finite") ||
      !length(fit$location) || any(!is.finite(fit$location)) ||
      length(fit$sigma) != 1L || !is.finite(fit$sigma) || fit$sigma <= 0 ||
      length(fit$working$theta) != length(fit$location) + is.null(fit$fixed_sigma) ||
      any(!is.finite(fit$working$theta))) return("fit_parameters_unavailable")
  "ok"
}

# Each adapter prepares all eligible rows in order and returns a row
# evaluator with the common time, log_probability and status contract.
.impute_aft_adapter <- function(fit, newdata, left, right, origin) {
  z <- .parametric_prediction_design(fit, newdata)
  problem <- fit$problem
  p <- ncol(problem$x)
  # Use the working coordinates of the fitted AFT predictor to retain
  # precision after centring and scaling its covariates and log times.
  unit <- sweep(z, 2L, problem$magnitude, "/")
  x <- cbind(rep(1, nrow(z)), sweep(sweep(unit, 2L, problem$center, "-"), 2L, problem$spread, "/"))
  mu <- drop(x %*% fit$working$theta[seq_len(p)])
  anchor <- if (is.null(problem$time_anchor)) 1 else problem$time_anchor
  scale <- if (is.null(problem$time_scale)) 1 else problem$time_scale
  k <- if (is.null(fit$fixed_sigma)) exp(-fit$working$theta[p + 1L]) else
    exp(log(scale) - log(fit$fixed_sigma))
  standardize <- function(t) k * (.parametric_log_relative(t - origin, anchor) / scale - mu)
  a <- standardize(left)
  b <- standardize(right)
  function(j, method, p) {
    .imp_aft_conditional(left[j], right[j], origin, a[j], b[j], fit$sigma, fit$family, method, p)
  }
}

# The density of the standardized log-time error, optionally tilted by
# exp(tilt * u), is log-concave in each of the three error families.
.imp_aft_mode <- function(family, tilt) {
  switch(family, lognormal = tilt,
         loglogistic = if (tilt < 1) log1p(tilt) - log1p(-tilt) else Inf,
         log1p(tilt))
}

.imp_aft_log_density <- function(u, family) {
  switch(family, lognormal = stats::dnorm(u, log = TRUE),
         loglogistic = -abs(u) - 2 * log1p(exp(-abs(u))),
         u - exp(u))
}

# Change in tilted log density relative to c, computed from the offset.
# For a side extending away from its mode this change is nonpositive.
.imp_aft_change <- function(c, d, direction, family, tilt) {
  v <- direction * d
  if (family == "lognormal") return(v * (tilt - c - v / 2))
  if (family == "loglogistic") {
    u <- c + v
    linear <- if (c < 0) (tilt + 1) * v else (tilt - 1) * v
    if (c >= 0) {
      crosses <- u < 0
      linear[crosses] <- linear[crosses] + 2 * u[crosses]
    } else {
      crosses <- u > 0
      linear[crosses] <- linear[crosses] - 2 * u[crosses]
    }
    return(linear - 2 * (log1p(exp(-abs(u))) - log1p(exp(-abs(c)))))
  }
  h <- exp(c)
  rate <- 1 + tilt
  close <- abs(v) < 1e-4
  ans <- v * rate - h * expm1(v)
  w <- v[close]
  # Carry h into the product before squaring a potentially tiny offset.
  ans[close] <- w * (rate - h) -
    (h * w) * w * (1/2 + w * (1/6 + w * (1/24 + w * (1/120 + w/720))))
  ans
}

.imp_integral <- function(fun, upper) {
  if (upper == 0) return(0)
  value <- tryCatch(stats::integrate(fun, 0, upper, abs.tol = 0, rel.tol = 2e-9,
                                     subdivisions = 120L, stop.on.error = FALSE),
                    error = function(e) NULL)
  if (is.null(value) || value$message != "OK" || !is.finite(value$value)) return(NA_real_)
  value$value
}

# Integrate at the scale of the density near the clipped mode. The full
# half-interval is mapped to a finite interval, with no tail cutoff.
.imp_aft_piece <- function(len, center, direction, family, tilt) {
  change <- function(d) {
    answer <- rep(-Inf, length(d))
    finite <- is.finite(d)
    answer[finite] <- .imp_aft_change(center, d[finite], direction, family, tilt)
    answer
  }
  scale <- min(1, len)
  at_scale <- change(scale)
  if (is.na(at_scale)) return(NULL)
  if (at_scale <= -1 || len > scale) {
    # Find a distance where the density has decreased by one log unit.
    # At a finite endpoint a smaller decrease calls for the full width.
    limits <- if (at_scale <= -1) {
      c(.Machine$double.xmin * .Machine$double.eps, scale)
    } else {
      upper <- if (is.finite(len)) len else min(.Machine$double.xmax, max(4, 2 * abs(center)))
      c(scale, upper)
    }
    at_limits <- change(limits)
    if (anyNA(at_limits) || at_limits[1L] < -1) return(NULL)
    if (at_limits[2L] >= -1) {
      scale <- limits[2L]
    } else {
      root <- tryCatch(stats::uniroot(function(x) pmax(-.Machine$double.xmax, change(exp(x))) + 1,
                                      log(limits),
                                      tol = 1e-10), error = function(e) NULL)
      if (is.null(root)) return(NULL)
      scale <- exp(root$root)
    }
  }
  x_max <- 1 / (1 + scale / len)
  distance <- function(x) scale * (x / (1 - x))
  density <- function(x) exp(change(distance(x)) - 2 * log1p(-x))
  total <- .imp_integral(density, x_max)
  if (!is.finite(total) || total <= 0) return(NULL)
  list(total = total, log_mass = log(scale) + log(total), upper = x_max,
       density = density, distance = distance)
}

.imp_log_add <- function(a, b) {
  hi <- max(a, b)
  if (hi == -Inf) return(hi)
  hi + log1p(exp(min(a, b) - hi))
}

.imp_aft_window <- function(a, b, d, family, tilt = 0) {
  mode <- .imp_aft_mode(family, tilt)
  if (a >= mode) {
    center <- a
    dl <- 0
    dr <- d
  } else if (b <= mode) {
    center <- b
    dl <- d
    dr <- 0
  } else {
    center <- mode
    dl <- if (a == -Inf) Inf else max(0, min(d, center - a))
    dr <- if (a == -Inf) b - center else d - dl
  }
  peak <- .imp_aft_log_density(center, family)
  if (!is.finite(peak) || !is.finite(dr)) return(NULL)
  left <- if (dl > 0) .imp_aft_piece(dl, center, -1, family, tilt) else NULL
  right <- if (dr > 0) .imp_aft_piece(dr, center, 1, family, tilt) else NULL
  if (dl > 0 && is.null(left) || dr > 0 && is.null(right)) return(NULL)
  ml <- if (is.null(left)) -Inf else left$log_mass
  mr <- if (is.null(right)) -Inf else right$log_mass
  list(center = center, peak = peak, dl = dl, dr = dr, left = left, right = right,
       log_mass = .imp_log_add(ml, mr), left_mass = ml, right_mass = mr)
}

.imp_aft_quantile_offset <- function(window, p) {
  left_prob <- exp(window$left_mass - window$log_mass)
  right_prob <- exp(window$right_mass - window$log_mass)
  use_left <- left_prob > 0 && p <= left_prob
  part <- if (use_left) window$left else window$right
  fraction <- if (use_left) (left_prob - p) / left_prob else
    if (p < .5) (p - left_prob) / right_prob else 1 - (1 - p) / right_prob
  if (!is.finite(fraction) || fraction < 0 || fraction >= 1) return(NA_real_)
  if (fraction == 0) return(0)
  target <- fraction * part$total
  root <- tryCatch(stats::uniroot(function(x) .imp_integral(part$density, x) - target,
                                  c(0, part$upper), f.lower = -target,
                                  f.upper = part$total - target, tol = 1e-12),
                   error = function(e) NULL)
  if (is.null(root) || !is.finite(root$f.root) ||
      abs(root$f.root) > 2e-8 * part$total) return(NA_real_)
  part$distance(root$root) * if (use_left) -1 else 1
}

# Fractions of the original time interval to either side of the query.
# The two fractions are computed directly to retain small endpoint gaps.
.imp_aft_time_fractions <- function(window, offset, sigma, log_width) {
  to_right <- sigma * (window$dr - offset)
  if (log_width == Inf) return(list(log_left = -to_right, right = -expm1(-to_right)))
  to_left <- sigma * (window$dl + offset)
  denom <- -expm1(-log_width)
  list(log_left = -to_right + log(-expm1(-to_left)) - log(denom),
       right = -expm1(-to_right) / denom)
}

.imp_aft_conditional <- function(left, right, origin, a, b, sigma, family, method, p) {
  ans <- list(time = NA_real_, log_probability = NA_real_, status = "interval_probability_unresolved")
  elapsed_left <- left - origin
  elapsed_right <- right - origin
  width <- right - left
  ratio <- width / elapsed_left
  log_width <- if (is.finite(ratio)) log1p(ratio) else log(elapsed_right) - log(elapsed_left)
  d <- log_width / sigma
  if (!is.finite(elapsed_right) || !is.finite(width) || !is.finite(b) ||
      (left > origin && (!is.finite(a) || !is.finite(d))) || is.na(d) || d <= 0) return(ans)
  if (!is.finite(.imp_aft_log_density(min(b, max(a, 0)), family))) return(ans)
  ans$status <- "numerical_failure"
  window <- .imp_aft_window(a, b, d, family)
  if (is.null(window)) return(ans)
  log_probability <- window$peak + window$log_mass
  if (!is.finite(log_probability)) {
    ans$status <- "interval_probability_unresolved"
    return(ans)
  }
  if (log_probability > 1e-8) return(ans)
  ans$log_probability <- min(0, log_probability)
  if (method != "mean") {
    offset <- .imp_aft_quantile_offset(window, p)
    if (!is.finite(offset)) return(ans)
    f <- .imp_aft_time_fractions(window, offset, sigma, log_width)
    if (is.na(f$log_left) || !is.finite(f$right) || f$right < 0 || f$right > 1) return(ans)
    # A very small fraction of a long window may round to zero even
    # though the corresponding elapsed time is representable.
    time <- if (f$log_left <= -log(2)) {
      step <- width * exp(f$log_left)
      if (step == 0) step <- exp(log(width) + f$log_left)
      left + step
    } else right - width * f$right
  } else if (log_width <= 1) {
    # Integrate the relative increase over L for a narrow window to
    # avoid subtracting logs of nearly equal absolute event times.
    side_mean <- function(part, sign) {
      if (is.null(part)) return(0)
      value <- .imp_integral(function(x) {
        f <- .imp_aft_time_fractions(window, sign * part$distance(x), sigma, log_width)
        part$density(x) * exp(f$log_left)
      }, part$upper)
      exp(part$log_mass - window$log_mass) * value / part$total
    }
    fraction <- side_mean(window$left, -1) + side_mean(window$right, 1)
    time <- left + width * fraction
  } else {
    # Integrate the first moment as a second density tilted by exp(sigma*u).
    # It has its own mode and scale, even when rare values dominate the mean.
    moment <- .imp_aft_window(a, b, d, family, tilt = sigma)
    if (is.null(moment)) return(ans)
    offset <- moment$center - window$center
    peak_change <- .imp_aft_change(window$center, abs(offset),
                                   if (offset >= 0) 1 else -1, family, 0)
    log_elapsed <- log(elapsed_right) - sigma * moment$dr
    time <- origin + exp(log_elapsed + peak_change + (moment$log_mass - window$log_mass))
  }
  if (!is.finite(time)) return(ans)
  if (time <= left) {
    ans$status <- "open_lower_endpoint_unresolved"
  } else if (time <= right) {
    ans$time <- time
    ans$status <- "ok"
  }
  ans
}
