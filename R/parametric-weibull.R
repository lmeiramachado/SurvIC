# D(u) = u/expm1(u) and its derivative with respect to log(u). Series at
# zero retain the first-order term when D itself rounds to one.
.parametric_ratio <- function(u) {
  value <- derivative <- numeric(length(u))
  tiny <- u < 1e-4
  v <- u[tiny]
  value[tiny] <- 1 - v / 2 + v^2 / 12 - v^4 / 720
  derivative[tiny] <- -v / 2 + v^2 / 6 - v^4 / 180
  middle <- !tiny & u <= 50
  value[middle] <- u[middle] / expm1(u[middle])
  large <- is.finite(u) & u > 50
  value[large] <- exp(log(u[large]) - u[large] - log1p(-exp(-u[large])))
  other <- is.finite(u) & !tiny
  derivative[other] <- value[other] * (1 - u[other] - value[other])
  list(value = value, derivative = derivative)
}

# A Weibull interval kernel, shared with the exponential submodel.
# Parameter coordinates are standardized location coefficients and log sigma.
.parametric_weibull_likelihood <- function(problem, theta, log_sigma = NULL, information = FALSE) {
  x <- problem$x
  p <- ncol(x)
  varying <- is.null(log_sigma)
  stopifnot(length(theta) == p + varying)
  q <- if (varying) theta[p + 1L] else log_sigma
  k <- exp(-q)
  mu <- drop(x %*% theta[seq_len(p)])
  fail <- list(loglik = -Inf, status = "outside_numeric_range")
  if (!is.finite(k) || k == 0 || !is.finite(exp(q)) || any(!is.finite(mu))) return(fail)

  a <- k * (problem$L - mu[problem$before])
  A <- exp(a)
  b <- k * (problem$R - mu[problem$events])
  width <- k * problem$width
  # Even when k*width underflows, its logarithm is representable.
  log_factor <- log(-expm1(-width))
  small_width <- width < .Machine$double.eps
  log_factor[small_width] <- log(problem$width[small_width]) - q
  b_window <- b + log_factor
  B <- exp(b_window)
  log_event <- b_window
  mid <- B > .Machine$double.eps & B <= log(2)
  large <- B > log(2)
  log_event[mid] <- log(-expm1(-B[mid]))
  log_event[large] <- log1p(-exp(-B[large]))
  log_probability <- numeric(nrow(x))
  log_probability[problem$before] <- -A
  log_probability[problem$events] <- log_probability[problem$events] + log_event
  ll <- sum(log_probability)
  if (!is.finite(ll)) return(fail)

  positive <- .parametric_ratio(B)
  shrink <- .parametric_ratio(width)
  score_before <- A * k
  score_event <- -positive$value * k
  score <- drop(crossprod(x[problem$before, , drop = FALSE], score_before) +
                  crossprod(x[problem$events, , drop = FALSE], score_event))
  if (varying) {
    g <- b + shrink$value
    score <- c(score, sum(A * a) - sum(positive$value * g))
  }
  parameters <- c(colnames(x), if (varying) "log_sigma")
  names(score) <- parameters
  if (any(!is.finite(score))) return(fail)
  out <- list(loglik = ll, log_probability = log_probability, score = score, status = "ok")
  if (!information) return(out)

  pre <- x[problem$before, , drop = FALSE]
  ev <- x[problem$events, , drop = FALSE]
  first <- -A
  second <- positive$derivative
  h <- k * k * (crossprod(pre, pre * first) + crossprod(ev, ev * second))
  if (varying) {
    mixed <- k * drop(crossprod(pre, first * (a + 1)) +
                       crossprod(ev, second * g + positive$value))
    curvature <- sum(first * a * (a + 1)) + sum(second * g^2 +
                        positive$value * (b + shrink$derivative))
    h <- rbind(cbind(h, mixed), c(mixed, curvature))
  }
  dimnames(h) <- list(parameters, parameters)
  out$information <- -h
  out
}

# Distribution functions at standardized log-location mu.
.parametric_weibull_distribution <- function(mu, k, sigma, times, probs) {
  eta <- k * outer(mu, log(times), function(m, t) t - m)
  H <- exp(eta)
  hazard_log <- if (k == 1) matrix(rep(-mu, length(times)), length(mu), length(times)) else
    log(k) + outer(mu, log(times), function(m, t) (k - 1) * (t - m) - m)
  # In the far right tail the density tends to zero even with infinite hazard.
  density_log <- hazard_log - H
  density_log[is.infinite(H)] <- -Inf
  survival <- exp(-H)
  list(survival = survival, distribution = -expm1(-H), density = exp(density_log),
       hazard = exp(hazard_log),
       quantile = exp(outer(mu, sigma * log(-log1p(-probs)), "+")))
}
