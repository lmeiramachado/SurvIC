# Outward bounds for binary64 round-to-nearest arithmetic. Four epsilons
# relative and four minimum subnormals cover the rounding of one elementary
# operation, the padding computation, and the final outward addition.
.ph_outward <- function(x, direction) {
  tiny <- .Machine$double.xmin * .Machine$double.eps
  x + direction * (4 * .Machine$double.eps * abs(x) + 4 * tiny)
}

.ph_iv <- function(x) list(lo = x, hi = x)
.ph_iv_subset <- function(x, i) list(lo = x$lo[i], hi = x$hi[i])
.ph_iv_hull <- function(lo, hi) {
  list(lo = .ph_outward(lo, -1), hi = .ph_outward(hi, 1))
}
.ph_iv_add <- function(x, y) .ph_iv_hull(x$lo + y$lo, x$hi + y$hi)
.ph_iv_minus <- function(x) list(lo = -x$hi, hi = -x$lo)
.ph_iv_mul <- function(x, y) {
  a <- x$lo * y$lo
  b <- x$lo * y$hi
  c <- x$hi * y$lo
  d <- x$hi * y$hi
  .ph_iv_hull(pmin(a, b, c, d), pmax(a, b, c, d))
}
.ph_iv_inverse <- function(x) {
  if (any(!is.finite(x$lo) | !is.finite(x$hi) | x$lo <= 0)) {
    stop("a positive denominator could not be bounded")
  }
  .ph_iv_hull(1 / x$hi, 1 / x$lo)
}
.ph_iv_sum <- function(x) {
  out <- .ph_iv(0)
  for (j in seq_along(x$lo)) out <- .ph_iv_add(out, .ph_iv_subset(x, j))
  out
}

# Enclose exp(x)-1 for 0 <= x <= 128. For y = x/1024, y <= 1/8.
# Terms after degree 12 are bounded by twice the degree-13 term since
# successive positive terms have ratio <= 1/8. Then double ten times
# using expm1(2y) = expm1(y) * (2 + expm1(y)).
.ph_expm1_bound <- function(x) {
  if (any(!is.finite(x) | x < 0 | x > 128)) stop("exponential outside certificate domain")
  y <- .ph_iv_mul(.ph_iv(x), .ph_iv(1 / 1024))
  y$lo <- pmax(0, y$lo)
  term <- total <- y
  for (j in 2:13) {
    term <- .ph_iv_mul(.ph_iv_mul(term, y), .ph_iv_inverse(.ph_iv(j)))
    if (j < 13L) total <- .ph_iv_add(total, term)
  }
  total$hi <- .ph_iv_add(total, .ph_iv_mul(.ph_iv(2), term))$hi
  for (j in seq_len(10L)) {
    total <- .ph_iv_mul(total, .ph_iv_add(.ph_iv(2), total))
    total$lo <- pmax(0, total$lo)
  }
  total
}

.ph_iv_exp <- function(x) {
  endpoint <- function(t) {
    enclosure <- .ph_iv_add(.ph_iv(1), .ph_expm1_bound(abs(t)))
    neg <- which(t < 0)
    inverse <- .ph_iv_inverse(.ph_iv_subset(enclosure, neg))
    enclosure$lo[neg] <- inverse$lo
    enclosure$hi[neg] <- inverse$hi
    enclosure
  }
  list(lo = endpoint(x$lo)$lo, hi = endpoint(x$hi)$hi)
}

# For fixed beta the likelihood is concave in the nonnegative increments.
# A lower bound on gradient(new) dot (new - old) is a lower bound on the
# likelihood gain. In particular a certified positive endpoint derivative
# justifies the move without comparing two rounded likelihood totals.
.ph_base_gain_bound <- function(p, old, new, beta) {
  if (.Machine$double.base != 2L || .Machine$double.digits != 53L ||
      .Machine$double.rounding != 5L ||
      .Machine$double.xmin * .Machine$double.eps == 0) return(NA_real_)
  tryCatch({
    eta <- .ph_iv(rep(0, nrow(p$z)))
    for (j in seq_along(beta)) {
      eta <- .ph_iv_add(eta, .ph_iv_mul(.ph_iv(p$z[, j]), .ph_iv(beta[j])))
    }
    u <- .ph_iv_exp(eta)
    delta <- .ph_iv_hull(new - old, new - old)
    unchanged <- new == old
    delta$lo[unchanged] <- delta$hi[unchanged] <- 0
    before <- which(p$lower > 0L)
    total <- .ph_iv(0)
    for (i in before) {
      affected <- seq_len(p$lower[i])
      total <- .ph_iv_add(total, .ph_iv_minus(.ph_iv_mul(
        .ph_iv_subset(u, i), .ph_iv_sum(.ph_iv_subset(delta, affected)))))
    }
    for (i in p$interval_rows) {
      window <- seq.int(p$lower[i] + 1L, p$upper[i])
      risk <- .ph_iv_subset(u, i)
      b <- .ph_iv_mul(risk, .ph_iv_sum(.ph_iv(new[window])))
      denominator <- list(lo = .ph_expm1_bound(b$lo)$lo,
                          hi = .ph_expm1_bound(b$hi)$hi)
      slope <- .ph_iv_mul(risk, .ph_iv_inverse(denominator))
      total <- .ph_iv_add(total, .ph_iv_mul(slope, .ph_iv_sum(.ph_iv_subset(delta, window))))
    }
    if (all(is.finite(c(total$lo, total$hi)))) total$lo else NA_real_
  }, error = function(e) NA_real_)
}

.ph_polish_base <- function(p, inc, beta, value) {
  # This is a local recovery on the fitted face, not a new fit strategy.
  # Small active faces bound the cost of the temporary curvature matrix.
  active <- which(inc > 0)
  if (!length(active) || length(active) > 64L || !length(p$interval_rows)) {
    return(list(reason = "face_outside_recovery_budget", evaluations = 0L))
  }
  rows <- p$interval_rows
  before <- p$lower[rows]
  after <- p$upper[rows]
  membership <- outer(before, active, "<") & outer(after, active, ">=")
  risk <- exp(drop(p$z[rows, , drop = FALSE] %*% beta))
  window <- vapply(seq_along(rows), function(j) sum(inc[seq.int(before[j] + 1L, after[j])]), 0)
  event <- -expm1(-risk * window)
  weights <- value$score_parts$inside[rows] * (risk / event)
  if (any(!is.finite(weights))) {
    return(list(reason = "nonfinite_face_curvature", evaluations = 0L))
  }
  hessian <- crossprod(membership, weights * membership)
  step <- tryCatch(solve(hessian, value$gradient_base[active]), error = function(e) NULL)
  if (is.null(step) || any(!is.finite(step))) {
    return(list(reason = "singular_face_curvature", evaluations = 0L))
  }
  incumbent <- max(.ph_kkt(inc, value$gradient_base))
  evaluations <- 0L
  for (fraction in 2^-(0:8)) {
    candidate <- inc
    candidate[active] <- inc[active] + fraction * step
    if (any(!is.finite(candidate) | candidate < 0) || all(candidate == inc)) next
    result <- .ph_likelihood(p, candidate, beta)
    evaluations <- evaluations + 1L
    if (result$status != "ok" ||
        max(.ph_kkt(candidate, result$gradient_base)) >= incumbent) next
    if (result$loglik < value$loglik &&
        !.ph_gain_requires_certificate(p, value$loglik, result$loglik)) next
    bound <- .ph_base_gain_bound(p, inc, candidate, beta)
    if (is.finite(bound) && bound > 0) {
      return(list(reason = "accepted_certified_base_gain", increments = candidate,
                  lower_gain = bound, fraction = fraction, evaluations = evaluations))
    }
  }
  list(reason = "no_certified_base_improvement", evaluations = evaluations)
}
