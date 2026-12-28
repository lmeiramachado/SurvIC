# Outward binary64 intervals. Each elementary result is stored as a double
# before widening. The normal-range pad exceeds a rounding unit of both the
# operation and the widening; the absolute pad also covers subnormal results.
.sun_bound_out <- function(x, direction) {
  out <- x + direction * pmax(4 * .Machine$double.eps * abs(x), .Machine$double.xmin)
  if (any(!is.finite(out))) .sun_exact_limit()
  out
}

.sun_bound_machine <- function() {
  .Machine$double.base == 2L && .Machine$double.digits == 53L &&
    .Machine$double.rounding == 5L && .Machine$double.min.exp == -1022L &&
    .Machine$double.xmin / 2 > 0
}

.sun_bound_add <- function(a, b) {
  if (all(a == 0)) return(b)
  if (all(b == 0)) return(a)
  .sun_bound_out(a + b, c(-1, 1))
}
.sun_bound_neg <- function(a) -rev(a)

.sun_bound_mul <- function(a, b) {
  if (all(a == 0) || all(b == 0)) return(c(0, 0))
  .sun_bound_out(range(a[1L] * b, a[2L] * b), c(-1, 1))
}

.sun_bound_div <- function(a, b) {
  if (b[1L] <= 0) .sun_exact_limit()
  if (all(a == 0)) return(c(0, 0))
  .sun_bound_out(range(a[1L] / b, a[2L] / b), c(-1, 1))
}

.sun_bound_sum <- function(x) {
  total <- c(0, 0)
  for (j in seq_len(ncol(x))) total <- .sun_bound_add(total, x[, j])
  total
}

.sun_bound_radius <- function(gap) {
  upper <- .sun_bound_mul(c(2, 2), c(gap, gap))[2L]
  r <- .sun_bound_out(sqrt(upper), 1)
  # The square-root proposal itself is never used as proof.
  for (step in seq_len(4L)) {
    if (.sun_bound_mul(c(r, r), c(r, r))[1L] >= upper) return(r)
    r <- 2 * r
  }
  .sun_exact_limit()
}

.sun_bound_anchor <- function(p) {
  # Only the resulting exact integers enter the certificate. The proposal
  # may be computed with ordinary arithmetic and may lie on a simplex face.
  num <- round(p * 2^50)
  den <- sum(num)
  if (any(!is.finite(num) | num < 0) || den <= 0 || den > .sun_integer_limit) {
    .sun_exact_limit()
  }
  list(num = num, den = den)
}

.sun_bound_geometry <- function(ranges, patterns) {
  m <- length(patterns)
  # Verify the consecutive ranges against the original incidence patterns.
  if (any(ranges$first < 1L | ranges$last > m | ranges$last < ranges$first)) return(NULL)
  for (j in seq_len(m)) {
    if (!identical(which(ranges$first <= j & j <= ranges$last), sort(patterns[[j]]))) return(NULL)
  }
  counts <- tabulate(ranges$first + (ranges$last - 1L) * m, m * m)
  slots <- which(counts > 0)
  first <- (slots - 1L) %% m + 1L
  last <- (slots - 1L) %/% m + 1L
  A <- outer(first, seq_len(m), "<=") & outer(last, seq_len(m), ">=")
  witness <- match(seq_len(m), first)
  if (anyNA(witness)) return(NULL)
  B <- A[witness, , drop = FALSE]
  if (any(B[lower.tri(B)]) || !all(diag(B))) return(NULL)
  inverse <- diag(m)
  for (j in rev(seq_len(m))) {
    for (k in which(B[j, ] & seq_len(m) > j)) {
      inverse[j, ] <- .sun_integer(inverse[j, ] - inverse[k, ])
    }
  }
  list(A = A, counts = counts[slots], first = first, last = last,
       row = match(ranges$first + (ranges$last - 1L) * m, slots), T = inverse)
}

.sun_bound_box <- function(geometry, anchor) {
  A <- geometry$A
  T <- geometry$T
  n <- sum(geometry$counts)
  m <- ncol(A)
  num <- anchor$num
  den <- anchor$den
  stopifnot(sum(num) == den, all(num >= 0))
  prefix <- c(0, cumsum(num))
  qnum <- prefix[geometry$last + 1L] - prefix[geometry$first]
  if (any(qnum <= 0)) return(NULL)
  center <- function(v) {
    if (v == 0) return(c(0, 0))
    if (v == den) return(c(1, 1))
    .sun_bound_div(c(v, v), c(den, den))
  }
  q <- vapply(qnum, center, numeric(2L))
  gradient <- function(box, j) {
    rows <- which(A[, j])
    terms <- vapply(rows, function(i) {
      count <- geometry$counts[i]
      .sun_bound_div(c(count, count), box[, i])
    }, numeric(2L))
    .sun_bound_sum(terms)
  }
  g <- vapply(seq_len(m), function(j) gradient(q, j), numeric(2L))
  gap <- .sun_bound_out(max(g[2L, ]) - n, 1)
  radius <- .sun_bound_radius(max(gap, 0))
  residual <- .sun_bound_out(g - n, c(-1, 1))
  residual[, num == 0] <- pmax(residual[, num == 0, drop = FALSE], 0)
  contributions <- vapply(seq_len(m), function(j) {
    terms <- vapply(seq_len(m), function(k) {
      .sun_bound_mul(rep(T[k, j], 2L), residual[, k])
    }, numeric(2L))
    .sun_bound_sum(terms)
  }, numeric(2L))
  norm <- .sun_bound_sum(rbind(rep(0, m), apply(abs(contributions), 2L, max)))[2L]
  radius <- min(radius, .sun_bound_out(2 * norm, 1))
  qbox <- function(i) pmin(1, pmax(0, .sun_bound_add(q[, i], c(-radius, radius))))
  qglobal <- vapply(seq_along(qnum), qbox, numeric(2L))
  zero <- if (all(qglobal[1L, ] > 0)) {
    vapply(seq_len(m), function(j) gradient(qglobal, j)[2L] < n, logical(1L))
  } else {
    rep(FALSE, m)
  }

  subset <- function(indices) {
    selected <- seq_len(m) %in% indices & !zero
    if (!any(selected)) return(c(0, 0))
    if (all(selected | zero)) return(c(1, 1))
    bound <- function(mask) {
      # Exact integer coefficient reduction; check the total absolute bound
      # before summing, including cancellation.
      D <- T[mask, , drop = FALSE]
      .sun_integer(sum(abs(D)))
      w <- .sun_bound_out(radius * sum(abs(colSums(D))), 1)
      .sun_bound_add(center(sum(num[mask])), c(-w, w))
    }
    direct <- bound(selected)
    complement <- .sun_bound_add(c(1, 1), .sun_bound_neg(bound(!selected & !zero)))
    result <- c(max(0, direct[1L], complement[1L]), min(1, direct[2L], complement[2L]))
    if (result[1L] > result[2L]) .sun_exact_limit()
    result
  }
  list(radius = radius, zero = zero, subset = subset, q = qglobal)
}

.sun_bound_scores <- function(geometry, box) {
  m <- ncol(geometry$A)
  mass <- vapply(seq_len(m), box$subset, numeric(2L))
  tails <- vapply(seq_len(m), function(j) box$subset(j:m), numeric(2L))
  B <- matrix(0, 2L, m + 1L)
  for (k in seq_len(m - 1L)) {
    after <- tails[, k + 1L]
    for (j in seq_len(k)) {
      p <- mass[, j]
      s <- tails[, j]
      if (p[2L] == 0 || after[2L] == 0) next
      numerator <- .sun_bound_mul(p, after)
      lower <- max(0, .sun_bound_div(numerator, rep(s[2L], 2L))[1L])
      upper <- min(p[2L], after[2L])
      if (s[1L] > 0) upper <- min(upper, .sun_bound_div(numerator, s)[2L])
      B[, k + 1L] <- .sun_bound_add(B[, k + 1L], c(lower, upper))
    }
  }
  for_row <- function(i) {
    first <- geometry$first[i]
    last <- geometry$last[i]
    if (all(box$zero | seq_len(m) %in% (first:last))) return(c(0, 0))
    q <- box$subset(first:last)
    q <- c(max(q[1L], box$q[1L, i]), min(q[2L], box$q[2L, i]))
    if (q[1L] <= 0) return(c(1 - m, 1))
    difference <- .sun_bound_add(B[, last + 1L], .sun_bound_neg(B[, first]))
    value <- .sun_bound_div(difference, q)
    c(max(1 - m, value[1L]), min(1, value[2L]))
  }
  scores <- vapply(seq_along(geometry$first), for_row, numeric(2L))
  kept <- c(0L, cumsum(!box$zero))
  key <- kept[geometry$first] + (m + 1) * kept[geometry$last + 1L]
  id <- match(key, unique(key))
  scores <- vapply(seq_len(max(id)), function(j) {
    c(max(scores[1L, id == j]), min(scores[2L, id == j]))
  }, numeric(2L))
  if (any(scores[1L, ] > scores[2L, ])) .sun_exact_limit()
  list(scores = scores, id = id[geometry$row])
}

# Approximate Newton on a proposed face. All its outputs are only proposals;
# accepted bounds and rational optima are checked on every original column.
.sun_bound_propose <- function(geometry, face, initial, iterations) {
  X <- 1 * geometry$A[, face, drop = FALSE]
  if (any(rowSums(X) == 0)) return(NULL)
  k <- length(face)
  p <- initial[face]
  p <- p / sum(p)
  if (k > 1L) {
    D <- X[, -k, drop = FALSE] - X[, k]
    for (i in seq_len(iterations)) {
      q <- as.numeric(X %*% p)
      if (any(!is.finite(q) | q <= 0)) break
      z <- D / q
      weights <- geometry$counts
      gradient <- colSums(z * weights)
      if (max(abs(gradient)) < 4 * .Machine$double.eps) break
      direction <- tryCatch(as.numeric(solve(crossprod(z, z * weights), gradient)),
                            error = function(e) NULL)
      if (is.null(direction) || any(!is.finite(direction))) break
      direction <- c(direction, -sum(direction))
      down <- direction < 0
      step <- min(1, p[down] / (-2 * direction[down]))
      relative <- as.numeric(X %*% direction) / q
      for (halve in seq_len(16L)) {
        change <- step * relative
        if (all(is.finite(change) & change > -1) && sum(weights * log1p(change)) >= 0) break
        step <- step / 2
      }
      new <- p + step * direction
      if (identical(new, p) || any(new <= 0)) break
      p <- new
    }
  }
  result <- numeric(ncol(geometry$A))
  result[face] <- p / sum(p)
  result
}

.sun_bound_classifier <- function(scored, membership, sizes) {
  scores <- scored$scores
  k <- ncol(scores)
  if (k == 1L) return(function(labels) 2L)
  n <- length(membership)
  # Eliminate the last score using the zero sum at the NPMLE. Frequencies
  # enter as integers. The bound covers every product and signed sum up to
  # and including the difference between two allocation polynomials.
  multiple <- .sun_lcm(sizes)
  factor <- multiple / sizes
  n_squared <- as.double(n) * n
  .sun_integer(4 * length(sizes) * n_squared * n_squared * max(factor))
  f <- tabulate(scored$id, k)
  terms <- which(upper.tri(matrix(0, k - 1L, k - 1L), diag = TRUE), arr.ind = TRUE)
  j <- terms[, 1L]
  l <- terms[, 2L]
  diagonal <- j == l
  multiplier <- ifelse(diagonal, 1, 2)
  polynomial <- function(labels) {
    group_counts <- matrix(tabulate(scored$id + (labels - 1L) * k, k * length(sizes)), k)
    Y <- f[k] * group_counts[-k, , drop = FALSE] -
      f[-k] %o% group_counts[k, ]
    as.numeric((Y[j, , drop = FALSE] * Y[l, , drop = FALSE]) %*% factor) * multiplier
  }
  target <- polynomial(membership)
  products <- vapply(seq_along(j), function(i) {
    a <- scores[, j[i]]
    if (!diagonal[i]) return(.sun_bound_mul(a, scores[, l[i]]))
    if (all(a == 0)) return(a)
    square <- .sun_bound_out(range(a * a), c(-1, 1))
    if (a[1L] <= 0 && a[2L] >= 0) square[1L] <- 0
    square
  }, numeric(2L))
  function(labels) {
    coefficients <- polynomial(labels) - target
    selected <- which(coefficients != 0)
    if (!length(selected)) return(2L)
    value <- c(0, 0)
    for (i in selected) {
      value <- .sun_bound_add(value, .sun_bound_mul(rep(coefficients[i], 2L), products[, i]))
    }
    if (value[1L] > 0) return(1L)
    if (value[2L] < 0) return(3L)
    if (all(value == 0)) return(2L)
    4L
  }
}

.sun_bound_enumerate <- function(membership, classify, pending_limit) {
  counts <- numeric(4L)
  pending <- vector("list", pending_limit)
  retained <- 0L
  labels <- sort(membership, method = "radix")
  n <- length(labels)
  left <- seq_len(n - 1L)
  right <- left + 1L
  repeat {
    category <- classify(labels)
    counts[category] <- counts[category] + 1
    if (category == 4L && retained < pending_limit) {
      retained <- retained + 1L
      pending[[retained]] <- labels
    }
    ascents <- which(labels[left] < labels[right])
    if (!length(ascents)) break
    pivot <- ascents[length(ascents)]
    suffix <- seq.int(pivot + 1L, n)
    candidates <- suffix[labels[suffix] > labels[pivot]]
    swap <- candidates[length(candidates)]
    labels[c(pivot, swap)] <- labels[c(swap, pivot)]
    labels[suffix] <- rev(labels[suffix])
  }
  list(counts = counts, pending = pending[seq_len(retained)])
}

.sun_certify_bounds <- function(patterns, membership, sizes, assignments, mass = NULL) {
  n <- length(membership)
  m <- length(patterns)
  inconclusive <- function(reason) list(reason = reason)
  if (!.sun_bound_machine()) return(inconclusive("unsupported_binary64"))
  # Explicit limits for work beyond the existing exact enumeration budget.
  if (m > 16L) return(inconclusive("bounds_dimension_budget"))
  ranges <- .sun_observation_ranges(patterns, n)
  tryCatch({
    geometry <- .sun_bound_geometry(ranges, patterns)
    if (is.null(geometry)) return(inconclusive("unsupported_support_geometry"))
    if (assignments * (n + nrow(geometry$A)^2) > 2e6) {
      return(inconclusive("bounds_comparison_budget"))
    }
    order_rows <- order(geometry$row, membership, method = "radix")
    labels <- membership[order_rows]
    initial <- rep(1 / m, m)
    full <- seq_len(m)
    proposed <- .sun_bound_propose(geometry, full, initial, 8L)
    if (is.null(proposed)) return(inconclusive("no_feasible_bounds_anchor"))
    best <- .sun_bound_box(geometry, if (is.null(mass)) .sun_bound_anchor(proposed) else mass)
    if (is.null(best)) best <- .sun_bound_box(geometry, .sun_bound_anchor(initial))
    classifier <- function(box) {
      scored <- .sun_bound_scores(geometry, box)
      scored$id <- scored$id[order_rows]
      .sun_bound_classifier(scored, labels, sizes)
    }
    pending_limit <- min(1024L, 65536L %/% n)
    enumeration <- .sun_bound_enumerate(labels, classifier(best), pending_limit)
    counts <- enumeration$counts
    refined <- 0L
    reason <- NULL
    if (counts[4L] > 0) {
      # Keep only a bounded batch of unresolved allocations. The remainder,
      # if any, stays in the upper tail bound. Try at most m faces and one re-pass.
      reason <- if (counts[4L] > pending_limit) "bounds_pending_budget" else "unresolved_comparisons"
      refine <- function() {
        order_mass <- order(-proposed, full, method = "radix")
        for (k in rev(full)) {
          face <- sort(order_mass[seq_len(k)])
          p <- .sun_bound_propose(geometry, face, proposed, 48L)
          if (is.null(p)) next
          box <- .sun_bound_box(geometry, .sun_bound_anchor(p))
          if (!is.null(box) && box$radius < best$radius) best <- box
        }
        classify <- classifier(best)
        updated <- vapply(enumeration$pending, classify, integer(1L))
        list(counts = counts + tabulate(updated, 4L) - c(0, 0, 0, length(updated)),
             refined = length(updated))
      }
      improved <- tryCatch(refine(), survic_sun_exact_limit = function(e) NULL)
      if (is.null(improved)) {
        reason <- "bounds_refinement_arithmetic_budget"
      } else {
        counts <- improved$counts
        refined <- improved$refined
      }
    }
    stopifnot(sum(counts) == assignments)
    lower <- counts[1L] + counts[2L]
    limits <- if (counts[4L] == 0) {
      rep(lower / assignments, 2L)
    } else {
      pmin(1, pmax(0, .sun_bound_out(c(lower, lower + counts[4L]) / assignments, c(-1, 1))))
    }
    list(reason = if (counts[4L] > 0) reason else NULL,
         p.lower = limits[1L], p.upper = limits[2L],
         n_more_extreme = counts[1L], n_equal = counts[2L],
         n_less_extreme = counts[3L], n_unresolved = counts[4L], n_total = assignments,
         n_refined = refined)
  }, survic_sun_exact_limit = function(e) inconclusive("bounds_arithmetic_budget"))
}
