# Sufficient nonexistence certificates. They do not exhaust all recession
# directions, which is why the numerical information check is also needed.
.parametric_boundary <- function(problem, free_scale, coordinates = TRUE) {
  L <- problem$left
  R <- problem$right
  event <- is.finite(R)
  before <- L > 0
  if (!any(event) && !any(before)) return("no_information")
  if (!any(event) || !any(before)) return("no_finite_location")
  if (free_scale && max(L) < min(R)) return("scale_collapse")
  if (!coordinates) return(NULL)
  left <- event & !before
  right <- !event & before
  interval <- event & before
  for (j in seq_len(ncol(problem$z))) for (sign in c(1, -1)) {
    z <- sign * problem$z[, j]
    lower <- if (any(left)) max(z[left]) else -Inf
    upper <- if (any(right)) min(z[right]) else Inf
    if (any(interval)) {
      common <- unique(z[interval])
      if (length(common) != 1L || common < lower || common > upper) next
      cutoff <- common
    } else {
      cutoff <- if (is.finite(lower)) lower else upper
      if (lower > upper || !is.finite(cutoff)) next
    }
    if (any(z[left] < cutoff) || any(z[right] > cutoff)) return("separation")
  }
  NULL
}

# Binary64 interval operations for the existence witnesses. Search and
# linear algebra guesses can be approximate. Only the checks below decide.
.parametric_iv <- function(x) list(lo = x, hi = x)
.parametric_hull <- function(lo, hi = lo) {
  bump <- function(x) (2 * .Machine$double.eps) * abs(x) +
    .Machine$double.xmin * .Machine$double.eps
  list(lo = lo - bump(lo), hi = hi + bump(hi))
}
.parametric_add <- function(a, b) .parametric_hull(a$lo + b$lo, a$hi + b$hi)
.parametric_sub <- function(a, b) .parametric_hull(a$lo - b$hi, a$hi - b$lo)
.parametric_mul <- function(a, b) {
  x <- a$lo * b$lo
  y <- a$lo * b$hi
  z <- a$hi * b$lo
  w <- a$hi * b$hi
  .parametric_hull(pmin(x, y, z, w), pmax(x, y, z, w))
}
.parametric_div <- function(a, b) {
  if (any(b$lo <= 0 & b$hi >= 0)) stop("Interval division by zero")
  .parametric_mul(a, .parametric_hull(1 / b$hi, 1 / b$lo))
}
.parametric_take <- function(x, i) list(lo = x$lo[i], hi = x$hi[i])
.parametric_sum <- function(x) {
  out <- .parametric_iv(0)
  for (i in seq_along(x$lo)) out <- .parametric_add(out, .parametric_take(x, i))
  out
}

.parametric_log_interval <- function(t) {
  # Range reduction by a power of two is exact after the round-trip check.
  e <- pmax(-1074, pmin(1023, floor(log2(t))))
  v <- t / 2^e
  if (any(v < 1 | v > 2 | v * 2^e != t)) return(NULL)
  series <- function(x) {
    u <- .parametric_div(.parametric_iv(x - 1), .parametric_hull(x + 1))
    u2 <- .parametric_mul(u, u)
    power <- u
    result <- u
    for (j in seq_len(22L)) {
      power <- .parametric_mul(power, u2)
      result <- .parametric_add(result, .parametric_div(power, .parametric_iv(2 * j + 1)))
    }
    # The positive remainder including the factor two is less than 2^-70
    # for 0 <= u <= 1/3. Subtraction x - 1 is exact on this interval.
    result <- .parametric_mul(.parametric_iv(2), result)
    .parametric_hull(result$lo, result$hi + 2^-70)
  }
  out <- .parametric_add(series(v), .parametric_mul(.parametric_iv(e), series(2)))
  out$lo[t == 1] <- out$hi[t == 1] <- 0
  out
}

.parametric_log_box <- function(x) {
  if (!isTRUE(all(x$lo > 0 & is.finite(x$hi)))) return(NULL)
  lower <- .parametric_log_interval(x$lo)
  upper <- .parametric_log_interval(x$hi)
  if (is.null(lower) || is.null(upper)) return(NULL)
  list(lo = lower$lo, hi = upper$hi)
}

# Verify the rank of a square basis or positivity of its barycentric
# coordinates by outward Gaussian elimination. A failed pivot is unknown.
.parametric_verified_basis <- function(a, b = NULL) {
  n <- nrow(a)
  if (!is.null(b)) a <- cbind(a, b)
  rows <- lapply(seq_len(n), function(i) .parametric_iv(a[i, ]))
  for (j in seq_len(n)) {
    sub <- seq.int(j, n)
    strength <- vapply(rows[sub], function(r) max(r$lo[j], -r$hi[j]), 0)
    m <- which.max(strength)
    if (!length(m) || !is.finite(strength[m]) || strength[m] <= 0) return(FALSE)
    pivot <- sub[m]
    rows[c(j, pivot)] <- rows[c(pivot, j)]
    if (j < n) for (i in seq.int(j + 1L, n)) {
      factor <- .parametric_div(.parametric_take(rows[[i]], j), .parametric_take(rows[[j]], j))
      rows[[i]] <- .parametric_sub(rows[[i]], .parametric_mul(factor, rows[[j]]))
      if (any(!is.finite(c(rows[[i]]$lo, rows[[i]]$hi)))) return(FALSE)
    }
  }
  if (is.null(b)) return(TRUE)
  solved <- vector("list", n)
  for (j in rev(seq_len(n))) {
    rhs <- .parametric_take(rows[[j]], n + 1L)
    if (j < n) for (i in seq.int(j + 1L, n)) {
      rhs <- .parametric_sub(rhs, .parametric_mul(.parametric_take(rows[[j]], i), solved[[i]]))
    }
    solved[[j]] <- .parametric_div(rhs, .parametric_take(rows[[j]], j))
  }
  all(vapply(solved, function(w) isTRUE(w$lo > 0), FALSE))
}

.parametric_cert_rank <- function(x) {
  p <- ncol(x)
  if (nrow(x) < p) return(FALSE)
  basis <- qr(t(x), LAPACK = TRUE)$pivot[seq_len(p)]
  .parametric_verified_basis(x[basis, , drop = FALSE])
}

.parametric_proof_design <- function(z) {
  scale <- numeric()
  if (ncol(z)) {
    magnitude <- apply(abs(z), 2L, max)
    magnitude[magnitude == 0] <- 1
    scale <- 2^pmax(-1074, pmin(1023, floor(log2(magnitude))))
    x <- sweep(z, 2L, scale, "/")
    if (any(sweep(x, 2L, scale, "*") != z)) return(NULL)
    z <- x
  }
  list(x = cbind(1, z), scale = scale)
}

.parametric_dot_box <- function(x, v) {
  out <- .parametric_iv(rep(0, nrow(x)))
  for (j in seq_along(v)) out <- .parametric_add(out, .parametric_mul(.parametric_iv(x[, j]), .parametric_iv(v[j])))
  out
}

# Exact zero is distinguished from a sign that could not be verified.
# Try a dyadic rescaling to integers with an exact binary64 dot-product budget.
.parametric_dot_sign <- function(x, v) {
  box <- .parametric_dot_box(x, v)
  sign <- ifelse(box$lo > 0, 1, ifelse(box$hi < 0, -1, NA_real_))
  integerize <- function(z) {
    for (j in 0:52) {
      s <- z * 2^j
      if (any(abs(s) > 2^52)) return(NULL)
      if (all(s == trunc(s))) return(s)
    }
    NULL
  }
  b <- integerize(v)
  if (!is.null(b)) for (i in which(is.na(sign))) {
    active <- x[i, ] != 0 & b != 0
    a <- integerize(x[i, active])
    if (!is.null(a)) {
      products <- a * b[active]
      if (sum(abs(products)) <= 2^52) sign[i] <- base::sign(sum(products))
    }
  }
  sign
}

.parametric_separation <- function(x, before, event, proper) {
  # Constraints are Xd >= 0 for before, Xd <= 0 for events.
  a <- rbind(x[before, , drop = FALSE], -x[event, , drop = FALSE])
  p <- ncol(x)
  basis <- diag(p)
  if (any(proper)) {
    v <- eigen(crossprod(x[proper, , drop = FALSE]), symmetric = TRUE)
    basis <- v$vectors[, v$values <= max(v$values) * 1e-12, drop = FALSE]
  }
  if (!ncol(basis)) return(list())
  reduced <- a %*% basis
  strict <- rowSums(abs(reduced)) > 1e-10
  targets <- list(
    function(d) sum(pmax(0, 1 - drop(reduced[strict, , drop = FALSE] %*% d))^2),
    function(d) {
      w <- drop(reduced %*% d)
      sum(pmin(w, 0)^2) + (sum(w) - 1)^2
    }
  )
  suspected <- FALSE
  for (loss in targets) {
    search <- stats::optim(numeric(ncol(basis)), loss, method = "BFGS",
                            control = list(reltol = 1e-13, maxit = 200L))
    v <- drop(basis %*% search$par)
    if (max(abs(v)) == 0) next
    v <- v / max(abs(v))
    for (precision in c(0L, 4L, 10L, 20L, 40L)) {
      candidate <- round(v * 2^precision) / 2^precision
      sign <- .parametric_dot_sign(a, candidate)
      if (!anyNA(sign) && all(sign >= 0) && any(sign > 0)) {
        return(list(direction = candidate))
      }
    }
    test <- drop(a %*% v)
    suspected <- suspected || (min(test) >= -1e-7 && max(test) > 1e-7)
  }
  list(suspected = suspected)
}

# A strict time conflict bounds k above on any positive-likelihood
# superlevel set. Look for an early event whose design is a convex
# combination of observations known to survive past its upper endpoint.
.parametric_time_conflict <- function(x, L, R, profile, fixed_bounded) {
  before <- which(L > 0)
  events <- which(is.finite(R))
  p <- ncol(x)
  latest <- tapply(L, profile, max)
  found <- any(latest[profile[events]] > R[events])
  if (found && (p == 1L || fixed_bounded)) return(list(found = TRUE, full = p == 1L))
  ordered <- events[order(R[events])]
  if (length(ordered) > 24L) ordered <- ordered[unique(round(seq(1, length(ordered), length.out = 24L)))]
  for (i in ordered) {
    late <- before[L[before] > R[i]]
    if (length(late) < 2L) next
    # Handles factor strata and one continuous predictor in a stratum.
    if (p > 1L) for (j in seq.int(2L, p)) {
      same <- late[rowSums(x[late, -j, drop = FALSE] !=
                              matrix(x[i, -j], length(late), p - 1L, byrow = TRUE)) == 0L]
      if (length(same) && min(x[same, j]) < x[i, j] && max(x[same, j]) > x[i, j]) {
        if (p == 2L || fixed_bounded) return(list(found = TRUE, full = p == 2L))
        found <- TRUE
      }
    }
    if (p < 3L || p > 5L || length(late) < p) next
    distance <- rowSums(sweep(x[late, , drop = FALSE], 2L, x[i, ], "-")^2)
    extreme <- unlist(lapply(seq.int(2L, p), function(j) {
      c(which.min(x[late, j]), which.max(x[late, j]))
    }))
    pool <- unique(c(order(distance)[seq_len(min(10L, length(late)))], extreme))
    pool <- pool[seq_len(min(14L, length(pool)))]
    if (length(pool) < p) next
    candidates <- utils::combn(late[pool], p)
    trials <- unique(round(seq(1L, ncol(candidates), length.out = min(ncol(candidates), 180L))))
    for (j in trials) {
      m <- t(x[candidates[, j], , drop = FALSE])
      weights <- tryCatch(solve(m, x[i, ]), error = function(e) NULL)
      if (length(weights) && all(weights > 0) && .parametric_verified_basis(m, x[i, ])) {
        return(list(found = TRUE, full = TRUE))
      }
    }
  }
  list(found = found, full = FALSE)
}

.parametric_scale_recession <- function(x, L, R) {
  low <- which(L > 0)
  high <- which(is.finite(R))
  lo <- log(L[low])
  hi <- log(R[high])
  lower <- .parametric_log_interval(L[low])
  upper <- .parametric_log_interval(R[high])
  loss <- function(b, margin) {
    value <- drop(x %*% b)
    r <- pmax(0, lo + margin - value[low])
    s <- pmax(0, value[high] - hi + margin)
    sum(r^2) + sum(s^2)
  }
  gradient <- function(b, margin) {
    value <- drop(x %*% b)
    r <- pmax(0, lo + margin - value[low])
    s <- pmax(0, value[high] - hi + margin)
    2 * drop(crossprod(x[high, , drop = FALSE], s) - crossprod(x[low, , drop = FALSE], r))
  }
  start <- numeric(ncol(x))
  start[1L] <- stats::median(c(lo, hi))
  suspected <- FALSE
  for (margin in c(1e-3, 0)) {
    s <- stats::optim(start, loss, gradient, margin = margin, method = "BFGS",
                      control = list(reltol = 1e-13, maxit = 300L))
    start <- s$par
    box <- .parametric_dot_box(x, start)
    if (!is.null(lower) && !is.null(upper) &&
        all(box$lo[low] > lower$hi) && all(box$hi[high] < upper$lo)) {
      return(list(direction = start))
    }
    suspected <- suspected || loss(start, 0) <= 1e-12
  }
  list(suspected = suspected)
}

.parametric_shape_zero <- function(x, before, event, time, profile) {
  informative <- before | event
  groups <- split(which(informative), profile[informative])
  rows <- vapply(groups, function(i) i[1L], 1L)
  if (length(groups) != ncol(x) || !.parametric_cert_rank(x[rows, , drop = FALSE])) return("unknown")
  if (any(vapply(groups, function(i) !any(event[i]) || all(event[i]), FALSE))) return("unknown")
  if (all(vapply(groups, function(i) length(unique(time[i])) == 1L, FALSE))) return("not_identified")
  equal_rates <- function(i) {
    cells <- split(event[i], sprintf("%a", time[i]))
    n <- as.double(lengths(cells))
    s <- as.double(vapply(cells, sum, 1L))
    length(i) <= 2^26 && all(s * n[1L] == s[1L] * n)
  }
  if (all(vapply(groups, equal_rates, FALSE))) return("shape_zero_boundary")
  score <- .parametric_iv(0)
  for (i in groups) {
    yes <- i[event[i]]
    no <- i[!event[i]]
    a <- .parametric_log_interval(time[yes])
    b <- .parametric_log_interval(time[no])
    counts <- .parametric_log_interval(c(length(i), length(no)))
    if (is.null(a) || is.null(b) || is.null(counts)) return("unknown")
    h <- .parametric_sub(.parametric_take(counts, 1L), .parametric_take(counts, 2L))
    ratio <- .parametric_div(.parametric_iv(length(no)), .parametric_iv(length(yes)))
    diff <- .parametric_sub(.parametric_mul(ratio, .parametric_sum(a)), .parametric_sum(b))
    score <- .parametric_add(score, .parametric_mul(h, diff))
  }
  if (score$hi < 0) "shape_zero_boundary" else if (score$lo > 0) "interior" else "unknown"
}

# Upper bound at k = 0 by allowing one unrestricted binomial rate per
# profile. The rate is common to all inspection times within each profile.
.parametric_shape_zero_upper <- function(event, profile) {
  groups <- split(event, profile)
  n <- as.double(lengths(groups))
  yes <- unname(vapply(groups, sum, 0))
  counts <- c(yes, n - yes)
  totals <- rep(n, 2L)
  use <- counts > 0 & counts < totals
  counts <- counts[use]
  log_rate <- .parametric_log_box(.parametric_hull(counts / totals[use]))
  if (is.null(log_rate)) return(NULL)
  .parametric_sum(.parametric_mul(.parametric_iv(counts), log_rate))$hi
}

# Verify a likelihood lower bound at a proposed finite point. The
# floating-point exp/expm1 values propose bounds. Monotonicity and
# outward log intervals decide whether those bounds are valid.
.parametric_current_status_lower <- function(check, gamma, k) {
  time <- .parametric_log_interval(check$time)
  if (is.null(time)) return(NULL)
  eta <- .parametric_sub(.parametric_mul(.parametric_iv(k), time), .parametric_dot_box(check$x, gamma))
  if (!all(is.finite(c(eta$lo, eta$hi)))) return(NULL)
  event <- check$event
  padding <- 2^-30

  hazard_upper <- exp(eta$hi[!event]) * (1 + padding)
  right_check <- .parametric_log_box(.parametric_iv(hazard_upper))
  if (is.null(right_check) || !all(right_check$lo >= eta$hi[!event])) return(NULL)

  # Include absolute slack for verifying log(1 - p) when p is small.
  probability_lower <- -expm1(-exp(eta$lo[event])) * (1 - padding) - 2^-44
  log_survival <- .parametric_log_box(.parametric_sub(.parametric_iv(1), .parametric_iv(probability_lower)))
  if (is.null(log_survival)) return(NULL)
  left_check <- .parametric_log_box(list(lo = -log_survival$hi, hi = -log_survival$lo))
  log_event <- .parametric_log_box(.parametric_iv(probability_lower))
  if (is.null(left_check) || is.null(log_event) ||
      !all(left_check$hi <= eta$lo[event])) return(NULL)
  .parametric_sum(.parametric_iv(c(-hazard_upper, log_event$lo)))$lo
}

.parametric_shape_zero_gap <- function(problem, check, theta) {
  p <- ncol(problem$x)
  k <- exp(-theta[p + 1L])
  gamma <- k * drop(.parametric_location_jacobian(problem) %*% theta[seq_len(p)])
  gamma[-1L] <- gamma[-1L] * check$scale
  if (!is.finite(k) || k <= 0 || !all(is.finite(gamma))) return(NULL)
  upper <- .parametric_shape_zero_upper(check$event, check$profile)
  lower <- .parametric_current_status_lower(check, gamma, k)
  if (is.null(lower) || is.null(upper) || !all(is.finite(c(lower, upper)))) return(NULL)
  list(interior_lower = lower, shape_zero_upper = upper)
}

.parametric_existence <- function(problem, free_scale, symmetric = FALSE) {
  out <- function(status, reason) list(status = status, reason = reason)
  early <- .parametric_boundary(problem, free_scale, coordinates = !symmetric)
  if (symmetric && identical(early, "no_finite_location")) early <- "separation"
  if (!is.null(early)) return(out(early, "elementary_witness"))
  if (!problem$rank_ok) return(out("rank_deficient", "design_rank_at_working_precision"))
  design <- .parametric_proof_design(problem$z)
  if (is.null(design)) return(out("existence_inconclusive", "design_scale_unavailable"))
  x <- design$x
  x[x == 0] <- 0
  with_direction <- function(status, reason, direction) {
    c(out(status, reason), list(direction = direction, covariate_scale = design$scale))
  }
  L <- problem$left
  R <- problem$right
  before <- L > 0
  event <- is.finite(R)
  proper <- before & event
  profile <- do.call(paste, lapply(seq_len(ncol(x)), function(j) sprintf("%a", x[, j])))
  equality <- profile %in% intersect(profile[before], profile[event])
  fixed_bounded <- .parametric_cert_rank(unique(x[equality, , drop = FALSE]))
  if (!symmetric && free_scale && !any(proper)) {
    zero <- .parametric_shape_zero(x, before, event, ifelse(event, R, L), profile)
    if (zero %in% c("not_identified", "shape_zero_boundary")) return(out(zero, "current_status_boundary"))
  } else zero <- "interior"

  conflict <- list(found = FALSE, full = FALSE)
  if (free_scale || !fixed_bounded) {
    conflict <- .parametric_time_conflict(x, L, R, profile, fixed_bounded)
    if (!conflict$full && (!conflict$found || !fixed_bounded)) {
      conflict <- .parametric_time_conflict_nnls(x, L, R, profile, equality,
                                                fixed_bounded, conflict)
    }
  }
  fixed_bounded <- fixed_bounded || conflict$full
  if (!fixed_bounded) {
    witness <- .parametric_separation(x, before, event, proper)
    if (!is.null(witness$direction)) {
      return(with_direction("separation", "verified_multivariate_recession", witness$direction))
    }
    if (!symmetric && isTRUE(witness$suspected)) {
      return(out("suspected_recession", "unverified_separation_direction"))
    }
  }
  if (free_scale && !conflict$found) {
    witness <- .parametric_scale_recession(x, L, R)
    if (!is.null(witness$direction)) {
      return(with_direction("scale_collapse", "verified_conditional_scale_recession", witness$direction))
    }
    if (!symmetric && isTRUE(witness$suspected)) {
      return(out("suspected_recession", "unverified_scale_direction"))
    }
  }
  if (symmetric && free_scale && !any(proper)) {
    informative <- before | event
    zero <- .parametric_symmetric_shape_zero(x[informative, , drop = FALSE],
      ifelse(event, R, L)[informative], event[informative], profile[informative])
    if (zero %in% c("not_identified", "shape_zero_boundary")) return(out(zero, "current_status_boundary"))
  }
  if (fixed_bounded && (!free_scale || conflict$found && zero == "interior")) {
    return(out("finite", "bounded_interior_likelihood_superlevel"))
  }
  if (fixed_bounded && conflict$found && zero == "unknown") {
    if (symmetric) return(out("existence_inconclusive", "shape_zero_not_excluded"))
    informative <- before | event
    check <- list(x = x[informative, , drop = FALSE], scale = design$scale,
                  event = event[informative], profile = profile[informative],
                  time = ifelse(event, R, L)[informative])
    return(c(out("existence_inconclusive", "shape_zero_not_excluded"), list(boundary_check = check)))
  }
  out("existence_inconclusive", "boundedness_not_verified")
}

.parametric_symmetric_shape_zero <- function(x, time, event, profile) {
  groups <- split(seq_along(time), profile)
  single <- vapply(groups, function(i) length(unique(time[i])) == 1L, FALSE)
  if (length(unique(time)) == 1L) return("not_identified")
  rows <- vapply(groups, function(i) i[1L], 1L)
  if (length(groups) != ncol(x) || !.parametric_cert_rank(x[rows, , drop = FALSE])) return("unknown")
  if (all(single)) return("not_identified")
  signs <- vapply(groups, function(i) {
    yes <- i[event[i]]
    no <- i[!event[i]]
    if (!length(yes) || !length(no)) return(NA_real_)
    times <- unique(time[i])
    a <- tabulate(match(time[yes], times), length(times))
    b <- tabulate(match(time[no], times), length(times))
    if (length(i) <= 2^26 && all(as.double(a) * length(no) == as.double(b) * length(yes))) return(0)
    A <- .parametric_log_interval(time[yes])
    B <- .parametric_log_interval(time[no])
    if (is.null(A) || is.null(B)) return(NA_real_)
    change <- .parametric_sub(.parametric_mul(.parametric_iv(length(no)), .parametric_sum(A)),
                                .parametric_mul(.parametric_iv(length(yes)), .parametric_sum(B)))
    if (change$lo > 0) 1 else if (change$hi < 0) -1 else NA_real_
  }, 0)
  if (anyNA(signs)) return("unknown")
  if (all(signs <= 0)) return("shape_zero_boundary")
  if (all(signs >= 0)) return("interior")
  "unknown"
}
