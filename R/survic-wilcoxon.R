# Verify consecutive incidence directly in the representation used by the fit.
.survic_wilcoxon_ranges <- function(incidence) {
  A <- incidence$A
  first <- last <- covered <- integer(nrow(A))
  sparse <- inherits(A, "dgCMatrix")
  for (j in seq_len(ncol(A))) {
    if (sparse) {
      start <- A@p[j] + 1
      end <- A@p[j + 1L]
      if (start > end) next
      cells <- seq.int(start, end)
      rows <- A@i[cells[A@x[cells] != 0]] + 1L
    } else {
      rows <- which(A[, j] != 0)
    }
    new <- rows[first[rows] == 0L]
    first[new] <- j
    last[rows] <- j
    covered[rows] <- covered[rows] + 1L
  }
  list(first = first, last = last,
       invalid = which(covered == 0L | covered != last - first + 1L))
}

.survic_wilcoxon_scores <- function(incidence, mass,
                                    ranges = .survic_wilcoxon_ranges(incidence)) {
  n <- nrow(incidence$A)
  m <- ncol(incidence$A)
  invalid <- function(issue, reason, rows = integer()) {
    list(scores = rep(NA_real_, n), issue = issue, reason = reason,
         bad_rows = incidence$rows[rows])
  }
  if (!.turnbull_em_real_vector(mass) || length(mass) != m ||
      any(!is.finite(mass) | mass < 0) || abs(sum(mass) - 1) > 64 * .Machine$double.eps) {
    return(invalid("Invalid regional masses.", "invalid_regional_masses"))
  }
  if (length(ranges$invalid)) {
    return(invalid("Wilcoxon scores require a nonempty consecutive span of regions for every observation.",
                   "invalid_wilcoxon_incidence", ranges$invalid))
  }
  # With nonnegative masses, an interval has positive probability if and
  # only if it includes a positive mass. Count these without subtracting CDFs.
  positive <- c(0L, cumsum(mass > 0))
  bad <- which(positive[ranges$last + 1L] == positive[ranges$first])
  if (length(bad)) {
    return(invalid("Nonpositive observation probability.",
                   "nonpositive_observation_probability", bad))
  }
  prefix <- c(0, cumsum(mass))
  suffix <- c(rev(cumsum(rev(mass))), 0)
  scores <- suffix[ranges$last + 1L] - prefix[ranges$first]
  # Bound the accumulation and final subtraction error on the unit scale.
  # This is a conservative screen for variance, never a tie decision.
  steps <- (as.double(m) + 2) * .Machine$double.eps
  radius <- steps / (1 - steps) * sum(mass) + .Machine$double.xmin
  if (sum(mass > 0) > 1L && diff(range(scores)) <= 2 * radius) {
    return(invalid("The spread of the Wilcoxon scores is within arithmetic roundoff.",
                   "unresolved_wilcoxon_variance"))
  }
  list(scores = scores, issue = NULL, reason = NULL, bad_rows = integer())
}

# For a verified rational fit, conservative integer bounds and exact
# cumulative sums give a common-denominator Wilcoxon score representation.
.survic_wilcoxon_rational_scores <- function(mass, ranges) {
  prefix <- c(0, cumsum(mass$num))
  num <- (mass$den - prefix[ranges$last + 1L]) - prefix[ranges$first]
  list(num = .sun_integer(num), den = mass$den)
}

.survic_wilcoxon_certify <- function(patterns, ranges, n, em, sizes) {
  if (length(ranges$invalid)) {
    return(list(status = "numerical_failure", reason = "invalid_wilcoxon_incidence"))
  }
  candidate <- .sun_certify_mass(patterns, ranges, n, em)
  if (candidate$status != "certified") return(candidate)
  tryCatch({
    candidate$scores <- .survic_wilcoxon_rational_scores(candidate$mass, ranges)
    candidate$statistic <- .sun_integer_statistic(candidate$scores$num, sizes)
    candidate
  }, survic_sun_exact_limit = function(e) {
    candidate$status <- "numerical_failure"
    candidate$reason <- "permutation_integer_budget"
    candidate
  })
}
