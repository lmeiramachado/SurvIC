# Checked arithmetic for small rational certificates, using exact double integers.
# The spare bit allows the product in the Euclidean remainder to be exact.
.sun_integer_limit <- 2^52 - 1

.sun_exact_limit <- function() {
  stop(structure(list(message = "Exact integer arithmetic budget exceeded.", call = NULL),
                 class = c("survic_sun_exact_limit", "error", "condition")))
}

.sun_integer <- function(x) {
  if (any(!is.finite(x) | abs(x) > .sun_integer_limit)) .sun_exact_limit()
  x
}

.sun_gcd <- function(a, b) {
  a <- abs(a)
  b <- abs(b)
  while (b != 0) {
    r <- a - floor(a / b) * b
    # Correct a quotient rounded across an integer before taking its floor.
    if (r < 0) r <- r + b
    if (r >= b) r <- r - b
    a <- b
    b <- r
  }
  a
}

.sun_fraction <- function(num, den) {
  d <- .sun_gcd(num, den)
  c(num / d, den / d)
}

.sun_fraction_add <- function(a, b) {
  d <- .sun_gcd(a[2L], b[2L])
  an <- .sun_integer(a[1L] * (b[2L] / d))
  bn <- .sun_integer(b[1L] * (a[2L] / d))
  .sun_fraction(.sun_integer(an + bn), .sun_integer((a[2L] / d) * b[2L]))
}

.sun_lcm <- function(x) {
  value <- 1
  for (d in x) value <- .sun_integer((value / .sun_gcd(value, d)) * d)
  value
}

.sun_assignment_count <- function(sizes, strict = TRUE) {
  n <- sum(sizes)
  limit <- min(1e5, floor(1e7 / n))
  excess <- function() {
    if (!strict) return(NULL)
    message <- paste("Exact enumeration exceeds 100,000 assignments or 10,000,000 row assignments;",
                     "use Monte Carlo calibration.")
    stop(structure(list(message = message, call = NULL),
                   class = c("survic_permutation_budget", "simpleError", "error", "condition")))
  }
  # With at least two groups there are at least n distinct assignments.
  if (n > limit) return(excess())
  remaining <- n
  assignments <- 1
  for (size in sizes[-length(sizes)]) {
    k <- min(size, remaining - size)
    binomial <- 1
    for (j in seq_len(k)) {
      # The binomial recurrence divides exactly, with small integer
      # products because both n and the partial count are capped.
      binomial <- (binomial * (remaining - k + j)) / j
      if (assignments * binomial > limit) return(excess())
    }
    assignments <- assignments * binomial
    remaining <- remaining - size
  }
  assignments
}

# The observations are unweighted, and each occupies a consecutive range of
# the ordered original support. The patterns work for either matrix storage.
.sun_observation_ranges <- function(patterns, n) {
  first <- last <- integer(n)
  for (j in seq_along(patterns)) {
    ix <- patterns[[j]]
    new <- ix[first[ix] == 0L]
    first[new] <- j
    last[ix] <- j
  }
  list(first = first, last = last)
}

.sun_rational_kkt <- function(num, den, patterns, ranges) {
  if (den <= 0 || any(num < 0) || sum(num) != den) return(FALSE)
  accumulated <- c(0, cumsum(num))
  q <- accumulated[ranges$last + 1L] - accumulated[ranges$first]
  if (any(q <= 0)) return(FALSE)
  target <- .sun_fraction(length(q), den)
  for (j in seq_along(patterns)) {
    counts <- tabulate(q[patterns[[j]]], nbins = den)
    total <- c(0, 1)
    for (k in which(counts > 0L)) {
      total <- .sun_fraction_add(total, .sun_fraction(counts[k], k))
    }
    comparison <- .sun_fraction_add(total, c(-target[1L], target[2L]))
    if (comparison[1L] > 0 || (num[j] > 0 && comparison[1L] != 0)) return(FALSE)
  }
  TRUE
}

.sun_partition_candidate <- function(active, ranges, m, n) {
  cumulative <- c(0L, cumsum(seq_len(m) %in% active))
  count <- cumulative[ranges$last + 1L] - cumulative[ranges$first]
  if (any(count != 1L)) return(NULL)
  slot <- cumulative[ranges$last + 1L]
  num <- numeric(m)
  num[active] <- tabulate(slot, length(active))
  common <- Reduce(.sun_gcd, num[active], init = n)
  list(num = num / common, den = n / common)
}

# Rank rational proposals by proximity. This ranking only limits the search,
# and plays no role in verification or in deciding that a mass is zero.
.sun_rational_proposals <- function(p) {
  denominators <- seq_len(4096L)
  discrepancy <- numeric(length(denominators))
  total <- numeric(length(denominators))
  positive <- rep(TRUE, length(denominators))
  for (mass in p) {
    scaled <- denominators * mass
    rounded <- round(scaled)
    discrepancy <- pmax(discrepancy, abs(scaled - rounded))
    total <- total + rounded
    positive <- positive & (rounded > 0)
  }
  eligible <- which(positive & total == denominators)
  eligible[order(discrepancy[eligible], eligible)]
}

.sun_certify_mass <- function(patterns, ranges, n, em) {
  m <- length(patterns)
  # Try a few nested faces defined only by gradient deficits. The full
  # support is always tried, and every candidate is checked on all columns.
  below <- which(em$gradient < 1)
  below <- below[order(em$gradient[below], below)]
  sizes <- unique(c(0L, seq_len(min(4L, length(below))), length(below)))
  faces <- lapply(sizes, function(k) setdiff(seq_len(m), below[seq_len(k)]))
  limited <- FALSE
  check <- function(num, den) {
    tryCatch(.sun_rational_kkt(num, den, patterns, ranges),
             survic_sun_exact_limit = function(e) {
               limited <<- TRUE
               FALSE
             })
  }
  for (active in faces) {
    candidate <- .sun_partition_candidate(active, ranges, m, n)
    if (!is.null(candidate) && check(candidate$num, candidate$den)) {
      return(list(status = "certified", reason = NULL, mass = candidate))
    }
  }
  for (active in faces) {
    total <- sum(em$mass[active])
    if (total <= 0) next
    p <- em$mass[active] / total
    tried <- character()
    for (d in .sun_rational_proposals(p)) {
      num <- numeric(m)
      num[active] <- round(d * p)
      common <- Reduce(.sun_gcd, num[active], init = d)
      den <- d / common
      num <- num / common
      key <- paste(c(den, num), collapse = "/")
      if (key %in% tried) next
      if (check(num, den)) {
        return(list(status = "certified", reason = NULL, mass = list(num = num, den = den)))
      }
      tried <- c(tried, key)
      if (length(tried) == 8L) break
    }
  }
  list(status = if (limited) "numerical_failure" else "not_certified",
       reason = if (limited) "kkt_integer_budget" else "no_verified_rational_optimum",
       mass = NULL)
}

.sun_rational_scores <- function(num, ranges) {
  m <- length(num)
  past <- c(0, cumsum(num))
  tail <- rev(cumsum(rev(num)))
  boundary <- matrix(0, nrow = 2L, ncol = m + 1L)
  boundary[2L, ] <- 1
  H <- c(0, 1)
  # Boundary value is the remaining mass times the cumulative discrete hazard.
  for (j in seq_len(m - 1L)) {
    if (tail[j + 1L] == 0) break
    H <- .sun_fraction_add(H, .sun_fraction(num[j], tail[j]))
    d <- .sun_gcd(tail[j + 1L], H[2L])
    boundary[, j + 1L] <- c(.sun_integer(H[1L] * (tail[j + 1L] / d)), H[2L] / d)
  }
  first <- ranges$first
  last <- ranges$last + 1L
  key <- first + (as.double(m) + 1) * last
  at <- which(!duplicated(key))
  score <- vapply(at, function(i) {
    a <- boundary[, first[i]]
    b <- boundary[, last[i]]
    value <- .sun_fraction_add(b, c(-a[1L], a[2L]))
    q <- past[last[i]] - past[first[i]]
    d <- .sun_gcd(value[1L], q)
    c(value[1L] / d, .sun_integer(value[2L] * (q / d)))
  }, numeric(2L))
  den <- .sun_lcm(score[2L, ])
  scaled <- .sun_integer(score[1L, ] * (den / score[2L, ]))
  list(num = scaled[match(key, key[at])], den = den)
}

.sun_integer_statistic <- function(scores, sizes) {
  if (all(scores == 0)) return(function(labels) 0)
  # Remove a common factor to reduce the size of the comparison integers.
  common <- Reduce(.sun_gcd, scores)
  scores <- scores / common
  multiple <- .sun_lcm(sizes)
  coefficients <- multiple / sizes
  bound <- .sun_integer(sum(abs(scores)))
  # This bound covers every partial group sum and the full quadratic form.
  .sun_integer(.sun_integer(bound * bound) * max(coefficients))
  function(labels) {
    totals <- as.numeric(rowsum(scores, labels))
    sum((totals * totals) * coefficients)
  }
}

.sun_certify_test <- function(patterns, n, em, sizes) {
  ranges <- .sun_observation_ranges(patterns, n)
  candidate <- .sun_certify_mass(patterns, ranges, n, em)
  candidate$scores <- NULL
  candidate$statistic <- NULL
  if (candidate$status != "certified") return(candidate)
  tryCatch({
    candidate$scores <- .sun_rational_scores(candidate$mass$num, ranges)
    candidate$statistic <- .sun_integer_statistic(candidate$scores$num, sizes)
    candidate
  }, survic_sun_exact_limit = function(e) {
    candidate$status <- "numerical_failure"
    candidate$reason <- "permutation_integer_budget"
    candidate
  })
}
