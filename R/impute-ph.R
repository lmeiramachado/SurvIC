.imp_region_exp_mean_fraction <- function(h) {
  small <- h < .01
  out <- numeric(length(h))
  x <- h[small]
  out[small] <- .5 - x * (1/12 - x^2 * (1/720 - x^2 / 30240))
  x <- h[!small]
  out[!small] <- 1 / x - exp(-x) / -expm1(-x)
  out
}

.imp_region_exp_quantile_fraction <- function(h, p) {
  if (p == 0 || p == 1 || h == 0) return(p)
  -log1p(-p * -expm1(-h)) / h
}

.imp_region_log_hazard_jump <- function(log_h) {
  # When exp(log_h) underflows, log(1 - exp(-h)) rounds to log_h.
  ans <- log_h
  use <- log_h > log(.Machine$double.xmin)
  ans[use] <- log(-expm1(-exp(log_h[use])))
  ans
}

.imp_region_ph_window <- function(base, eta, origin, L, R, method = "mean",
                           representation = "linear", p = .5) {
  if (!is.finite(eta)) return(.imp_region_result("numerical_unresolved"))
  eta <- unname(eta)
  residual <- !any(base$absorbing)
  if (representation != "bounds" && residual && R > utils::tail(base$time, 1L)) {
    return(.imp_region_result("undefined_ph_tail"))
  }
  first <- if (is.null(origin)) -Inf else origin
  regions <- data.frame(left = c(first, utils::head(base$time, -1L)), right = base$time,
                        left_closed = c(is.finite(first), rep(FALSE, nrow(base) - 1L)),
                        right_closed = TRUE)
  previous <- c(0, utils::head(base$cumulative, -1L))
  increment <- base$increment
  if (representation == "bounds" && residual) {
    regions[nrow(regions) + 1L, ] <- list(utils::tail(base$time, 1L), Inf, FALSE, FALSE)
    previous <- c(previous, utils::tail(base$cumulative, 1L))
    increment <- c(increment, Inf)
  }
  overlap <- .imp_region_overlap(regions, L, R)
  positive <- increment > 0 & is.finite(previous)
  if (representation == "step") {
    use <- positive & regions$right > L & regions$right <= R
    overlap$a <- overlap$b <- regions$right
    overlap$whole <- TRUE
  } else use <- positive & overlap$keep
  if (representation == "linear") {
    continuous <- regions$left < regions$right
    use <- use & (overlap$a < overlap$b | !continuous)
    if (any(use & continuous & (!is.finite(regions$left) | !is.finite(increment)))) {
      return(.imp_region_result("undefined_linear_hazard"))
    }
  }
  j <- which(use)
  if (!length(j)) return(.imp_region_result("zero_interval_probability"))
  log_h <- eta + log(increment[j])
  before <- exp(eta + log(previous[j[1L]]))
  if (representation == "linear") {
    span <- regions$left[j] < regions$right[j]
    k <- j[span]
    from <- k[1L]
    if (length(k) && from == j[1L] && overlap$a[from] > regions$left[from]) {
      before <- before + exp(log_h[1L] + .imp_region_log_width(regions$left[from], overlap$a[from]) -
                              .imp_region_log_width(regions$left[from], regions$right[from]))
    }
    log_h[span] <- log_h[span] + pmin(0, .imp_region_log_width(overlap$a[k], overlap$b[k]) -
                                           .imp_region_log_width(regions$left[k], regions$right[k]))
  }
  # The selected pieces are consecutive in time, apart from zero increments.
  # Use hazard accrued in the window, not differences of rounded survivals.
  h <- exp(log_h)
  if (any(is.infinite(h) & is.finite(increment[j]))) return(.imp_region_result("numerical_unresolved"))
  accrued <- c(0, utils::head(cumsum(h), -1L))
  logmass <- .imp_region_log_hazard_jump(log_h) - accrued
  if (!is.finite(before)) return(.imp_region_result("numerical_unresolved"))
  .imp_region_evaluate(overlap[j, , drop = FALSE], logmass, method, representation, p,
                if (representation == "linear") h else NULL, log_survival = -before)
}
