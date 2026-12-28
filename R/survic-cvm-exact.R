.survic_cvm_integer_key <- function(num, ranges, sizes) {
  integer <- .sun_integer
  gcd <- .sun_gcd
  lcm <- .sun_lcm
  N <- sum(sizes)
  mass <- num[num > 0]
  active <- which(num > 0)
  first <- findInterval(ranges$first - 1L, active) + 1L
  last <- findInterval(ranges$last, active)
  if (any(first > last)) stop("Nonpositive rational observation probability.")

  patterns <- paste(first, last, sep = "/")
  take <- which(!duplicated(patterns))
  row <- match(patterns, patterns[take])
  first <- first[take]
  last <- last[take]
  m <- length(mass)
  split <- seq_len(m - 1L)
  prefix <- c(0, cumsum(mass))
  q <- prefix[last + 1L] - prefix[first]
  # A pattern's reduced denominator is valid for all its cumulative scores.
  common <- vapply(seq_along(q), function(i) {
    Reduce(gcd, mass[seq.int(first[i], last[i])], init = q[i])
  }, numeric(1L))
  denominator <- lcm(q / common)
  numerator <- matrix(0, length(q), length(split))
  for (i in seq_along(q)) {
    end <- pmin(split, last[i])
    subtotal <- pmax(0, prefix[end + 1L] - prefix[first[i]])
    numerator[i, ] <- integer((subtotal / common[i]) * (denominator / (q[i] / common[i])))
  }
  group_lcm <- lcm(sizes)
  factor <- group_lcm / sizes
  weights <- mass[split]

  # Translation by the per-column minimum changes the scaled statistic by
  # a constant shared by every allocation. Drop constant columns.
  if (length(split)) {
    shifted <- sweep(numerator, 2L, apply(numerator, 2L, min), "-")
    span <- apply(shifted, 2L, max)
    keep <- span > 0
    shifted <- shifted[, keep, drop = FALSE]
    weights <- weights[keep]
    span <- span[keep]
  } else {
    shifted <- numerator
    span <- numeric()
  }
  if (!length(span)) {
    key <- function(labels) 0
  } else {
    # K <= group_lcm*N*sum_j weights[j]*span[j]^2. All group sums,
    # squares, products and partial sums in K are nonnegative.
    weighted <- integer(weights * integer(span * span))
    integer(integer(group_lcm * N) * integer(sum(weighted)))
    k <- nrow(shifted)
    G <- length(sizes)
    key <- function(labels) {
      counts <- matrix(tabulate(row + k * (labels - 1L), k * G), k, G)
      total <- 0
      for (g in seq_len(G)) {
        group_sum <- colSums(shifted * counts[, g])
        total <- total + factor[g] * sum(weights * group_sum^2)
      }
      total
    }
  }
  list(numerator = numerator, denominator = denominator, q_num = q,
       row = row, active = active, key = key)
}

.survic_cvm_certify_rational <- function(incidence, support, em, membership, sizes, total) {
  unavailable <- function(reason, mass = NULL) {
    list(status = "not_certified", reason = reason, p.value = NA_real_, mass = mass)
  }
  if (!.sun_bound_machine()) return(unavailable("unsupported_binary64"))
  issue <- .survic_cvm_incidence_issue(incidence)
  if (!is.null(issue)) return(unavailable(issue))
  n <- nrow(incidence$A)
  ranges <- .survic_wilcoxon_ranges(incidence)
  patterns <- support$patterns
  m <- ncol(incidence$A)
  if (length(ranges$invalid) || length(patterns) != m || any(tabulate(ranges$first, m) == 0L)) {
    return(unavailable("unsupported_incidence"))
  }
  # A row starting at each column supplies a triangular unit-diagonal
  # witness. Verify that the patterns used in the KKT check are the same
  # incidence matrix used by the comparison key.
  expected <- cumsum(tabulate(ranges$first, m) - c(0L, tabulate(ranges$last, m)[-m]))
  if (any(lengths(patterns) != expected)) return(unavailable("inconsistent_support"))
  for (j in seq_len(m)) {
    rows <- patterns[[j]]
    if (!is.integer(rows) || anyNA(rows) || any(rows < 1L | rows > n) ||
        anyDuplicated(rows) || any(ranges$first[rows] > j | ranges$last[rows] < j)) {
      return(unavailable("inconsistent_support"))
    }
  }
  k <- nrow(unique(data.frame(first = ranges$first, last = ranges$last)))
  if (total * (n + as.double(k) * m * length(sizes)) > 2e7) {
    return(unavailable("comparison_work_budget"))
  }

  candidate <- .sun_certify_mass(patterns, ranges, n, em)
  if (candidate$status != "certified") return(unavailable(candidate$reason))
  mass <- candidate$mass
  tryCatch({
    scores <- .survic_cvm_integer_key(mass$num, ranges, sizes)
    observed <- scores$key(membership)
    classify <- function(labels) {
      value <- scores$key(labels)
      if (value > observed) 1L else if (value == observed) 2L else 3L
    }
    counts <- .sun_bound_enumerate(membership, classify, pending_limit = 0L)$counts
    stopifnot(sum(counts) == total, counts[4L] == 0)
    tail <- counts[1L] + counts[2L]
    list(status = "certified", p.value = tail / total, fraction = c(tail, total),
         counts = stats::setNames(counts, c("greater", "equal", "less", "unresolved")),
         mass = mass, scores = scores, observed_key = observed)
  }, survic_sun_exact_limit = function(e) unavailable("cvm_integer_budget", mass))
}
