# Analytic likelihood derivatives for standard normal and logistic AFT errors.
.parametric_endpoint <- function(u, k, logp, first, second) {
  cbind(logp = logp, mu = -k * first, q = -u * first,
        mm = k^2 * second, mq = k * (first + u * second),
        qq = u * first + u^2 * second)
}

.parametric_normal_tail <- function(u) {
  logp <- stats::pnorm(u, lower.tail = FALSE, log.p = TRUE)
  mills <- exp(stats::dnorm(u, log = TRUE) - logp)
  excess <- mills - u
  # In the upper tail f/S is close to u. Evaluate the excess directly,
  # since the curvature is -mills * excess.
  far <- u > 32
  v <- 1/u[far]
  w <- v^2
  excess[far] <- v * (1 + w * (-2 + w * (10 + w * (-74 + w * (706 - 8162 * w)))))
  mills[far] <- u[far] + excess[far]
  list(logp = logp, mills = mills, excess = excess, second = -mills * excess)
}

.parametric_normal_close <- function(a, d, logd, k) {
  # Eight-point Gauss-Legendre on [0,1]. Used only when the log density
  # changes by at most about 0.5. Integrate analytic score/Hessian moments.
  nodes <- (1 + c(-.9602898564975363, -.7966664774136267, -.5255324099163290,
                  -.1834346424956498, .1834346424956498, .5255324099163290,
                  .7966664774136267, .9602898564975363))/2
  weights <- c(.1012285362903763, .2223810344533745, .3137066458778873,
               .3626837833783620)
  weights <- c(weights, rev(weights))/2
  v <- outer(d, nodes)
  square_change <- v * (2 * a + v)
  mass <- sweep(exp(-square_change/2), 2L, weights, "*")
  integral <- rowSums(mass)
  w <- mass / integral
  ev <- rowSums(w * v)
  es <- rowSums(w * square_change)
  cv <- v - ev
  cs <- square_change - es
  mean_residual <- a + ev
  mean_square <- a^2 + es
  cbind(logp = stats::dnorm(a, log = TRUE) + logd + log(integral),
        mu = k * mean_residual, q = mean_square - 1,
        mm = k^2 * (rowSums(w * cv^2) - 1),
        mq = k * (rowSums(w * cv * cs) - 2 * mean_residual),
        qq = rowSums(w * cs^2) - 2 * mean_square)
}

.parametric_normal_interval <- function(a, b, d, logd, k) {
  # Reflect left-tail intervals to the right tail.
  flip <- b < 0
  reflected <- -b[flip]
  b[flip] <- -a[flip]
  a[flip] <- reflected
  close <- d * pmax(1, abs(a), abs(b)) <= .5
  ans <- matrix(NA_real_, length(a), 6L)
  ans[close, ] <- .parametric_normal_close(a[close], d[close], logd[close], k)
  if (any(!close)) {
    x <- a[!close]
    y <- b[!close]
    distance <- d[!close]
    A <- .parametric_normal_tail(x)
    B <- .parametric_normal_tail(y)
    diff_log <- B$logp - A$logp
    change_first <- A$mills - B$mills
    tail <- x >= 8
    change_first[tail] <- -distance[tail] + A$excess[tail] - B$excess[tail]
    diff_log[tail] <- -distance[tail] * (x[tail] + distance[tail]/2) -
      log1p(-change_first[tail]/A$mills[tail])
    remainder <- -expm1(diff_log)
    ratio <- exp(diff_log)/remainder
    # Derivatives of log S(a) + log(1 - exp(log S(b) - log S(a))).
    base <- .parametric_endpoint(x, k, A$logp, -A$mills, A$second)
    change_second <- B$second - A$second
    change_uf <- -distance * B$mills + x * change_first
    change_uc <- distance * B$second + x * change_second
    dm <- -k * change_first
    dq <- -change_uf
    ans[!close, ] <- cbind(
      A$logp + log(remainder), base[, "mu"] - ratio * dm, base[, "q"] - ratio * dq,
      base[, "mm"] - ratio * k^2 * change_second - ratio/remainder * dm^2,
      base[, "mq"] - ratio * k * (change_first + change_uc) - ratio/remainder * dm * dq,
      base[, "qq"] - ratio * (change_uf + distance * (x + y) * B$second +
                               x^2 * change_second) - ratio/remainder * dq^2)
  }
  ans[flip, c(2L, 5L)] <- -ans[flip, c(2L, 5L)]
  ans
}

.parametric_logistic_endpoint <- function(u, k, upper) {
  logp <- stats::plogis(u, lower.tail = !upper, log.p = TRUE)
  first <- if (upper) -stats::plogis(u) else stats::plogis(-u)
  .parametric_endpoint(u, k, logp, first, -exp(stats::dlogis(u, log = TRUE)))
}

.parametric_rows <- function(problem, mu, q, family) {
  n <- length(mu)
  k <- exp(-q)
  if (!is.finite(k) || k <= 0 || !is.finite(exp(q))) return(NULL)
  lower <- rep(-Inf, n)
  upper <- rep(Inf, n)
  lower[problem$before] <- k * (problem$L - mu[problem$before])
  upper[problem$events] <- k * (problem$R - mu[problem$events])
  if (!all(is.finite(c(lower[problem$before], upper[problem$events])))) return(NULL)
  right <- setdiff(problem$before, problem$events)
  left <- setdiff(problem$events, problem$before)
  both <- intersect(problem$before, problem$events)
  rows <- matrix(0, n, 6L, dimnames = list(NULL, c("logp", "mu", "q", "mm", "mq", "qq")))
  a <- lower[both]
  b <- upper[both]
  logd <- log(problem$width[match(both, problem$events)]) - q
  d <- exp(logd)
  if (family == "lognormal") {
    R <- .parametric_normal_tail(lower[right])
    L <- .parametric_normal_tail(-upper[left])
    rows[right, ] <- .parametric_endpoint(lower[right], k, R$logp, -R$mills, R$second)
    rows[left, ] <- .parametric_endpoint(upper[left], k, L$logp, L$mills, L$second)
    if (length(both)) rows[both, ] <- .parametric_normal_interval(a, b, d, logd, k)
  } else {
    rows[right, ] <- .parametric_logistic_endpoint(lower[right], k, TRUE)
    rows[left, ] <- .parametric_logistic_endpoint(upper[left], k, FALSE)
    # F(b) - F(a) = F(b) S(a) (1 - exp(-(b-a))).
    if (length(both)) {
      corr <- .parametric_ratio(d)
      logfactor <- log(-expm1(-d))
      logfactor[d == 0] <- logd[d == 0]
      rows[both, ] <- .parametric_logistic_endpoint(a, k, TRUE) + .parametric_logistic_endpoint(b, k, FALSE)
      rows[both, "logp"] <- rows[both, "logp"] + logfactor
      rows[both, "q"] <- rows[both, "q"] - corr$value
      rows[both, "qq"] <- rows[both, "qq"] + corr$derivative
    }
  }
  rows
}

.parametric_symmetric_likelihood <- function(problem, theta, log_sigma = NULL, information = FALSE,
                           family) {
  x <- problem$x
  p <- ncol(x)
  free_scale <- is.null(log_sigma)
  stopifnot(length(theta) == p + free_scale)
  q <- if (free_scale) theta[p + 1L] else log_sigma
  rows <- .parametric_rows(problem, drop(x %*% theta[seq_len(p)]), q, family)
  fail <- list(loglik = -Inf, status = "outside_numeric_range")
  if (is.null(rows) || !all(is.finite(rows[, 1:3L]))) return(fail)
  ll <- sum(rows[, "logp"])
  score <- c(drop(crossprod(x, rows[, "mu"])), if (free_scale) sum(rows[, "q"]))
  if (!is.finite(ll) || !all(is.finite(score))) return(fail)
  terms <- c(colnames(x), if (free_scale) "log_sigma")
  out <- list(loglik = ll, log_probability = rows[, "logp"],
              score = stats::setNames(score, terms), status = "ok")
  if (information) {
    h <- crossprod(x, x * rows[, "mm"])
    if (free_scale) {
      cross <- drop(crossprod(x, rows[, "mq"]))
      h <- rbind(cbind(h, cross), c(cross, sum(rows[, "qq"])))
    }
    dimnames(h) <- list(terms, terms)
    out$information <- -h
  }
  out
}

.parametric_symmetric_distribution <- function(fit, mu, times, probs) {
  problem <- fit$problem
  k <- 1 / fit$sigma
  log_relative <- .parametric_log_relative(times, problem$time_anchor)/problem$time_scale
  working_k <- if (is.null(fit$fixed_sigma)) {
    exp(-fit$working$theta[ncol(problem$x) + 1L])
  } else exp(log(problem$time_scale) - log(fit$fixed_sigma))
  u <- outer(mu, log_relative, function(m, t) (t - m) * working_k)
  tlog <- matrix(rep(log(times), each = length(mu)), nrow(u), ncol(u))
  normal <- fit$family == "lognormal"
  dist <- if (normal) stats::pnorm else stats::plogis
  dens <- if (normal) stats::dnorm else stats::dlogis
  quant <- if (normal) stats::qnorm else stats::qlogis
  finite <- is.finite(tlog)
  ld <- lh <- matrix(-Inf, nrow(u), ncol(u))
  ld[finite] <- dens(u[finite], log = TRUE) + log(k) - tlog[finite]
  if (normal) {
    lh[finite] <- log(.parametric_normal_tail(u[finite])$mills) + log(k) - tlog[finite]
  } else {
    lh[finite] <- stats::plogis(u[finite], log.p = TRUE) + log(k) - tlog[finite]
    zero <- which(times == 0)
    if (length(zero) && k < 1) ld[, zero] <- lh[, zero] <- Inf
    if (length(zero) && k == 1) {
      ld[, zero] <- lh[, zero] <- -(log(problem$time_anchor) + problem$time_scale * mu)
    }
  }
  list(survival = dist(u, lower.tail = FALSE), distribution = dist(u),
       density = exp(ld), hazard = exp(lh),
       quantile = exp(outer(log(problem$time_anchor) + problem$time_scale * mu,
                            fit$sigma * quant(probs), "+")))
}
