.survic_cvm_scores <- function(incidence, mass) {
  A <- incidence$A
  if (!.turnbull_em_real_vector(mass) || length(mass) != ncol(A) ||
      any(!is.finite(mass) | mass < 0) || abs(sum(mass) - 1) > 64 * .Machine$double.eps) {
    return(list(status = "invalid_mass", bad_rows = integer()))
  }
  ranges <- .survic_wilcoxon_ranges(incidence)
  if (length(ranges$invalid)) {
    return(list(status = "invalid_incidence", bad_rows = incidence$rows[ranges$invalid]))
  }

  # Zero-mass regions contribute nothing. Compress the indices, so ranges
  # that differ only by zero-mass regions share their conditional weights.
  active <- which(mass > 0)
  first <- findInterval(ranges$first - 1L, active) + 1L
  last <- findInterval(ranges$last, active)
  bad <- first > last
  if (any(bad)) {
    return(list(status = "nonpositive_observation_probability", bad_rows = incidence$rows[bad]))
  }
  pattern <- paste(first, last, sep = "/")
  ordered <- order(first, last, method = "radix")
  unique_rows <- ordered[!duplicated(pattern[ordered])]
  index <- match(pattern, pattern[unique_rows])
  mass <- mass[active]
  spans <- Map(seq.int, first[unique_rows], last[unique_rows])
  probabilities <- lapply(spans, function(span) {
    weights <- mass[span]
    # Divide directly. A reciprocal of a positive subnormal can overflow.
    weights / sum(weights)
  })
  m <- length(active)
  before <- cumsum(mass)[-m]
  after <- rev(cumsum(rev(mass)))[-1L]
  list(status = if (length(spans) == 1L) "no_contrast" else "ok",
       active = active, mass = mass, spans = spans, probabilities = probabilities,
       pattern = index, counts = tabulate(index, length(spans)),
       use_prefix = before <= after, root_weight = sqrt(mass[-m]))
}

# Shared binary scale for the observed and all permuted norms. The smallest
# nonzero double is 2^-1074, sqrt(mass) >= 2^-537, and the budget below
# bounds n*sqrt(n_g) by 2^40. The scale leaves the smallest surviving
# weighted contrast above 2^-1001 and the largest intermediates below overflow.
.survic_cvm_scale <- 2^650

.survic_cvm_key <- function(scores, sizes) {
  # With one conditional pattern every conditional CDF is identical.
  if (scores$status == "no_contrast") return(function(membership) 0)
  stopifnot(scores$status == "ok")
  n <- as.double(length(scores$pattern))
  n_patterns <- length(scores$spans)
  n_groups <- length(sizes)
  m <- length(scores$mass)
  # Count differences N*n_pg - n_g*n_p are formed on an exact integer scale.
  if (n^2 > 2^53 || as.double(n_patterns) * n_groups > .Machine$integer.max) {
    return(NULL)
  }
  n_cells <- n_patterns * n_groups

  function(membership) {
    cells <- scores$pattern + n_patterns * (membership - 1L)
    counts <- matrix(tabulate(cells, n_cells), n_patterns, n_groups)
    components <- matrix(0, m - 1L, n_groups)
    has_contrast <- FALSE
    for (g in seq_len(n_groups)) {
      signed_counts <- (n * counts[, g] - as.double(sizes[g]) * scores$counts) * .survic_cvm_scale
      totals <- correction <- numeric(m)
      for (k in which(signed_counts != 0)) {
        span <- scores$spans[[k]]
        term <- signed_counts[k] * scores$probabilities[[k]] - correction[span]
        updated <- totals[span] + term
        correction[span] <- (updated - totals[span]) - term
        totals[span] <- updated
      }

      # Each exact conditional distribution sums to one. The centered tail
      # is the negative of the centered CDF. Accumulate from the side with
      # less pooled probability instead of subtracting a CDF from one.
      before <- cumsum(totals)[-m]
      after <- -rev(cumsum(rev(totals)))[-1L]
      contrast <- ifelse(scores$use_prefix, before, after)
      has_contrast <- has_contrast || any(contrast != 0)
      components[, g] <- (contrast * scores$root_weight) / (n * sqrt(sizes[g]))
    }

    # A norm has the same order as its square and avoids squaring tiny
    # components when comparing permutation statistics.
    peak <- max(abs(components))
    if (peak == 0) return(if (has_contrast) NA_real_ else 0)
    peak * sqrt(sum((components / peak)^2))
  }
}

.survic_cvm_test <- function(result, incidence, support, membership, sizes, total,
                            n_perm, seed) {
  em <- result$fit
  mass <- if (em$converged) em$mass else NULL
  result$scores <- NULL
  if (result$calibration == "exact") {
    rational <- enclosure <- NULL
    if (!is.null(total)) {
      rational <- .survic_cvm_certify_rational(incidence, support, em, membership, sizes, total)
      if (!is.null(rational$mass)) mass <- rational$mass$num / rational$mass$den
      if (rational$status != "certified") {
        enclosure <- .survic_cvm_certify_enclosure(incidence, support, em, membership, sizes, total)
      }
    }
    certificate <- if (is.null(enclosure)) rational else enclosure
    certified <- isTRUE(certificate$status %in% c("certified", "certified_bounds"))
    counts <- certificate$counts
    result$status <- if (certified) "ok" else "certification_unavailable"
    result$certification <- list(
      status = if (certified) certificate$status else "not_certified",
      reason = if (is.null(total)) "enumeration_budget" else certificate$reason,
      method = if (identical(rational$status, "certified")) "rational" else certificate$method,
      rational_reason = rational$reason, mass = rational$mass,
      n_more_extreme = counts[["greater"]], n_equal = counts[["equal"]],
      n_less_extreme = counts[["less"]], n_unresolved = counts[["unresolved"]],
      n_total = total, fraction = certificate$fraction,
      tail_counts = certificate$tail_counts,
      p.lower = certificate$p.lower, p.upper = certificate$p.upper,
      diagnostics = certificate$diagnostics
    )
    if (certified) {
      result$permutations <- total
      result$p.value <- certificate$p.value
      if (certificate$status == "certified") {
        result$exceedances <- counts[["greater"]] + counts[["equal"]]
        result$certification$fraction <- c(result$exceedances, total)
      }
    }
  }

  if (is.null(mass)) return(result)
  scored <- .survic_cvm_scores(incidence, mass)
  if (!scored$status %in% c("ok", "no_contrast")) {
    result$diagnostics$score_issue <- scored$status
    result$diagnostics$bad_rows <- scored$bad_rows
    if (result$calibration == "permutation") result$status <- "numerical_unresolved"
    return(result)
  }
  result$scores <- list(regions = scored$active, pattern = scored$pattern,
                        spans = scored$spans, probabilities = scored$probabilities)
  key <- .survic_cvm_key(scored, sizes)
  observed <- if (is.null(key)) NA_real_ else key(membership)
  statistic <- (observed / .survic_cvm_scale)^2
  if (!is.finite(statistic) || (statistic == 0 && observed != 0)) {
    result$diagnostics$score_issue <- if (is.null(key)) "pattern_table_budget" else
      "statistic_not_representable"
  } else {
    result$statistic <- statistic
  }
  if (result$calibration == "exact") return(result)

  result$certification$reason <- "monte_carlo"
  if (scored$status == "no_contrast") {
    result$status <- "no_contrast"
    result$p.value <- 1
  } else if (is.finite(observed)) {
    calibrated <- .survic_cvm_permute(key, observed, membership, n_perm, seed)
    result[names(calibrated)] <- calibrated
  } else {
    result$status <- "numerical_unresolved"
  }
  result
}

.survic_cvm_permute <- function(key, observed, membership, n_perm, seed) {
  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    saved <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
      if (had_seed) assign(".Random.seed", saved, envir = .GlobalEnv)
      else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(as.integer(seed))
  }
  n <- length(membership)
  # This allowance is for comparison of floating-point Monte Carlo scores.
  # The exact calibration paths never use it.
  tolerance <- 64 * .Machine$double.eps * abs(observed)
  exceedances <- 0
  for (b in seq_len(n_perm)) {
    permuted <- key(membership[sample.int(n)])
    if (!is.finite(permuted)) return(list(status = "numerical_unresolved"))
    exceedances <- exceedances + (permuted >= observed - tolerance)
  }
  n_perm <- as.double(n_perm)
  limits <- c(if (exceedances == 0) 0 else stats::qbeta(0.025, exceedances, n_perm - exceedances + 1),
              if (exceedances == n_perm) 1 else stats::qbeta(0.975, exceedances + 1, n_perm - exceedances))
  list(status = "ok", p.value = (exceedances + 1) / (n_perm + 1),
       exceedances = exceedances, permutations = n_perm,
       monte_carlo = list(seed = seed, confidence_level = 0.95, conf.int = limits,
                          tie_tolerance = tolerance))
}
