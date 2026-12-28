# The hexadecimal encoding preserves distinctions between binary64 values.
.ph_profiles <- function(z) {
  do.call(paste, lapply(seq_len(ncol(z)), function(j) {
    value <- z[, j]
    value[value == 0] <- 0
    sprintf("%a", value)
  }))
}

.ph_separation <- function(data, z, common_visit) {
  event <- data$type == "left"
  right <- data$type == "right"
  window <- data$type == "interval"
  # A genuinely informative event ending at or before L forces H(L)>0
  # at any feasible fit. Only such right rows can witness strict ascent.
  first_event <- min(data$right[!right])
  positive_before <- right & (data$left >= first_event)
  tied <- NULL
  witness <- function(score, direction) {
    lower_event <- if (any(event)) min(score[event]) else Inf
    upper_right <- if (any(right)) max(score[right]) else -Inf
    threshold <- upper_right
    if (any(window)) {
      levels <- unique(score[window])
      if (length(levels) != 1L) return(NULL)
      threshold <- levels[[1L]]
    }
    if (threshold < upper_right || threshold > lower_event ||
        !(any(score[event] > threshold) || any(score[positive_before] < threshold))) {
      return(NULL)
    }
    complete <- common_visit && upper_right < lower_event
    list(status = if (complete) "separation_complete" else "separation_unclassified",
         evidence = "monotone_likelihood_direction", direction = direction,
         threshold = threshold)
  }
  p <- ncol(z)
  for (j in seq_len(p)) for (sign in c(1, -1)) {
    direction <- numeric(p)
    direction[j] <- sign
    one <- witness(sign * z[, j], direction)
    if (identical(one$status, "separation_complete")) return(one)
    if (!is.null(one) && is.null(tied)) tied <- one
  }
  # A small deterministic search of two-column integer contrasts. Addition
  # is exact here. For arbitrary real coefficients, a rounded zero is not
  # a witness that a genuinely interval-censored probability is invariant.
  integer <- which(vapply(seq_len(p), function(j) {
    all(z[, j] == trunc(z[, j]) & abs(z[, j]) <= 2^51)
  }, logical(1L)))
  if (length(integer) >= 2L && length(integer) <= 8L) {
    for (a in seq_len(length(integer) - 1L)) for (b in seq.int(a + 1L, length(integer))) {
      j <- integer[a]
      k <- integer[b]
      for (s in c(1, -1)) for (t in c(1, -1)) {
        direction <- numeric(p)
        direction[c(j, k)] <- c(s, t)
        one <- witness(s * z[, j] + t * z[, k], direction)
        if (identical(one$status, "separation_complete")) return(one)
        if (!is.null(one) && is.null(tied)) tied <- one
      }
    }
  }
  if (!is.null(tied) && common_visit) {
    groups <- split(event, .ph_profiles(z))
    mixed <- any(vapply(groups, function(x) any(x) && !all(x), logical(1L)))
    if (mixed) tied$status <- "separation_partial"
  }
  tied
}

.ph_structure <- function(problem) {
  z <- problem$z
  p <- ncol(z)
  if (!p) return(NULL)
  if (!length(problem$interval_rows)) {
    return(list(status = "not_identified", evidence = "likelihood_independent_of_coefficients"))
  }
  data <- problem$data
  # An absorbing upper cut changes an interval contribution to S(L).
  # An already absorbed left-censored row contributes one.
  ignore <- problem$closed & !is.finite(data$left)
  data$type[problem$closed] <- "right"
  data <- data[!ignore, , drop = FALSE]
  z <- z[!ignore, , drop = FALSE]
  cut <- ifelse(data$type == "left", data$right, data$left)
  current_status <- !any(data$type == "interval")
  common_visit <- current_status && length(unique(cut)) == 1L
  witness <- .ph_separation(data, z, common_visit)
  if (!is.null(witness)) return(witness)

  # Saturated current status: a full-rank affine map lets each profile
  # attain its own binomial maximum, or a boundary supremum if pure.
  if (!current_status || any(ignore)) return(NULL)
  groups <- split(seq_len(nrow(z)), .ph_profiles(z))
  if (length(groups) != p + 1L ||
      any(vapply(groups, function(i) length(unique(cut[i])) != 1L, logical(1L)))) return(NULL)
  passed <- vapply(groups, function(i) sum(data$type[i] == "left"), integer(1L))
  pure <- passed == 0L | passed == lengths(groups)
  if (common_visit) {
    status <- if (all(pure)) "separation_complete" else if (any(pure)) {
      "separation_partial"
    } else "finite_identified"
    return(list(status = status, evidence = "saturated_common_visit_design"))
  }
  if (!any(pure)) {
    return(list(status = "not_identified", evidence = "flat_profile_across_disjoint_visits"))
  }
  NULL
}

.ph_flat_profile <- function(problem, increments) {
  # When each finite knot is used by only one profile, its hazard can
  # absorb a coefficient change. Positive increments allow movement in
  # either direction. A tied positive cumulative hazard requires the
  # involved profiles to have the same coordinate in that direction.
  z <- problem$z
  rows <- which(problem$lower > 0L)
  event <- problem$interval_rows
  cuts <- c(problem$lower[rows], problem$upper[event])
  profile <- .ph_profiles(z)
  at_cut <- match(seq_along(increments), cuts)
  if (anyNA(at_cut)) return(NULL)
  observation <- c(rows, event)
  knot_rows <- observation[at_cut]
  if (any(profile[observation] != profile[knot_rows[cuts]])) return(NULL)
  tied <- which(increments == 0 & cumsum(increments) > 0)
  coordinates <- vapply(seq_len(ncol(z)), function(j) {
    all(z[knot_rows[tied - 1L], j] == z[knot_rows[tied], j])
  }, logical(1L))
  if (any(coordinates)) {
    list(status = "not_identified", evidence = "invariant_knotwise_hazard_rescaling",
         coordinate = which(coordinates)[1L])
  } else NULL
}
