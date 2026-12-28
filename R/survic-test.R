survic_test <- function(formula, data, method = "logrank", time_origin = NULL,
                        calibration = c("permutation", "exact"), n_perm = 9999L,
                        seed = NULL, tol = 1e-8, maxit = 10000L,
                        representation = c("auto", "dense", "sparse"), na.action = stats::na.omit) {
  call <- match.call()
  fail <- function(message) stop(message, call. = FALSE)
  wilcoxon <- identical(method, "wilcoxon")
  omnibus <- identical(method, "omnibus")
  if (!omnibus && !wilcoxon && !identical(method, "logrank")) {
    fail("`method` must be 'logrank', 'wilcoxon' or 'omnibus'.")
  }
  calibration <- match.arg(calibration)
  representation <- match.arg(representation)
  .turnbull_em_check_controls(tol, maxit, trace = FALSE)
  integer_scalar <- function(x) {
    .turnbull_em_real_vector(x) && length(x) == 1L && is.finite(x) &&
      abs(x) <= .Machine$integer.max && x == trunc(x)
  }
  if (calibration == "permutation" && (!integer_scalar(n_perm) || n_perm < 1)) {
    fail("`n_perm` must be one positive integer for Monte Carlo calibration.")
  }
  if (!is.null(seed) && !integer_scalar(seed)) fail("`seed` must be NULL or one integer.")
  if (calibration == "permutation") {
    rng <- RNGkind()
    if (rng[3L] == "Rounding") fail("Uniform permutations require the 'Rejection' sample RNG kind.")
    if (!is.null(seed) && any(rng %in% c("Box-Muller", "user-supplied"))) {
      fail("Local `seed` cannot preserve this RNG's full state. Use `seed = NULL`.")
    }
  }
  groups <- .survic_test_groups(formula, data, na.action, "survic_test", time_origin)
  labels <- groups$labels
  membership <- groups$membership
  sizes <- tabulate(membership, length(labels))
  n <- length(membership)
  response <- groups$response
  intervals <- .ic_validate(response, time_origin = time_origin)
  assignments <- NULL
  if (calibration == "exact") {
    assignments <- if (omnibus) .sun_assignment_count(sizes, strict = FALSE) else
      .sun_assignment_count(sizes)
  }

  support <- .ic_support(intervals)
  incidence <- .ic_incidence(intervals, support, representation)
  em <- .turnbull_em(incidence, tol = tol, maxit = maxit)
  result <- structure(list(
    call = call, method = if (omnibus) {
      "Regional Cram\u00e9r\u2013von Mises test for interval-censored data"
    } else if (wilcoxon) {
      "Generalized Wilcoxon-Mann-Whitney test for interval-censored data"
    } else {
      "Sun interval-censored log-rank test"
    },
    calibration = calibration, statistic = NA_real_, p.value = NA_real_,
    status = "fit_not_converged", scores = rep(NA_real_, n),
    groups = data.frame(group = labels, n = sizes, score_sum = NA_real_),
    exceedances = NA_real_, permutations = 0, monte_carlo = NULL,
    regions = support$intervals, fit = em,
    certification = list(status = "not_certified", reason = "fit_not_converged",
                         mass = NULL, scores = NULL, n_more_extreme = NA_real_,
                         n_equal = NA_real_),
    diagnostics = list(representation = incidence$representation, score_issue = NULL,
                       bad_rows = integer(), score_sum = NA_real_, tie_tolerance = NA_real_)
  ), class = c("survic_test", "list"),
  formula = paste(deparse(formula, width.cutoff = 500L), collapse = " "))
  result <- .survic_attach_cases(result, groups$cases)
  if (omnibus) {
    return(.survic_cvm_test(result, incidence, support, membership, sizes,
                            assignments, n_perm, seed))
  }
  if (!em$converged && calibration == "permutation") return(result)
  if (wilcoxon) ranges <- .survic_wilcoxon_ranges(incidence)
  exact_key <- NULL
  bounds <- NULL
  if (calibration == "exact") {
    fields <- c("status", "reason", "mass", "scores")
    # Exact feasibility and KKT are sufficient independently of EM's
    # stopping status. Keep the original EM diagnostics in the result.
    certificate <- if (wilcoxon) {
      .survic_wilcoxon_certify(support$patterns, ranges, n, em, sizes)
    } else {
      .sun_certify_test(support$patterns, n, em, sizes)
    }
    result$certification[fields] <- lapply(fields, function(name) certificate[[name]])
    exact_key <- certificate$statistic
    if (is.null(exact_key)) {
      bounds <- if (wilcoxon) {
        list(reason = "wilcoxon_bounds_unavailable")
      } else {
        .sun_certify_bounds(support$patterns, membership, sizes, assignments,
                            result$certification$mass)
      }
    }
  } else {
    result$certification$reason <- "monte_carlo"
  }
  finish <- function(result) {
    if (is.null(bounds)) return(result)
    cert <- result$certification
    if (is.null(bounds$n_total)) {
      cert["bounds_reason"] <- list(bounds$reason)
      cert$tail_status <- if (is.na(result$p.value)) "unavailable" else "approximate"
    } else {
      cert[names(bounds)[names(bounds) != "reason"]] <- bounds[names(bounds) != "reason"]
      cert["initial_reason"] <- list(cert$reason)
      cert["reason"] <- list(bounds$reason)
      cert$status <- if (bounds$n_unresolved == 0) "certified" else "certified_bounds"
      cert$tail_status <- if (bounds$n_unresolved == 0) "exact" else "bounds"
      cert$p.approximate <- result$p.value
      result$status <- "ok"
      result$p.value <- if (bounds$n_unresolved == 0) bounds$p.lower else NA_real_
      result$exceedances <- if (bounds$n_unresolved == 0) {
        bounds$n_more_extreme + bounds$n_equal
      } else {
        NA_real_
      }
      result$permutations <- bounds$n_total
    }
    result$certification <- cert
    result
  }
  if (!em$converged && is.null(exact_key)) return(finish(result))
  if (is.null(exact_key)) {
    scored <- if (wilcoxon) {
      .survic_wilcoxon_scores(incidence, em$mass, ranges)
    } else {
      .survic_sun_scores(incidence, em$mass)
    }
    mass <- em$mass
  } else {
    scored <- list(scores = certificate$scores$num / certificate$scores$den,
                   issue = NULL, bad_rows = integer())
    mass <- certificate$mass$num
  }
  result$scores <- scored$scores
  result$diagnostics["score_issue"] <- list(scored$issue)
  result$diagnostics$bad_rows <- scored$bad_rows
  result$diagnostics$score_sum <- sum(scored$scores)
  result$status <- "numerical_unresolved"
  if (!is.null(scored$issue)) {
    result$certification$status <- "numerical_failure"
    result$certification$reason <- if (wilcoxon) scored$reason else "nonfinite_approximate_scores"
    return(finish(result))
  }

  scores <- scored$scores
  # Scale before squaring. Subtract a common offset before computing the mean.
  scaled <- scores - min(scores)
  spread <- max(scaled)
  if (spread == 0) {
    if (sum(mass > 0) > 1L) {
      result$diagnostics$score_issue <- "Distinct theoretical scores rounded to a constant."
      result$certification$status <- "numerical_failure"
      result$certification$reason <- "constant_approximate_scores"
      return(finish(result))
    }
    result$status <- "no_contrast"
    result$groups$score_sum[] <- 0
    result$statistic <- 0
    result$p.value <- 1
    if (!is.null(exact_key)) {
      result$certification$n_more_extreme <- 0
      result$certification$n_equal <- assignments
    }
    return(finish(result))
  }
  scaled <- scaled / spread
  centered <- scaled - mean(scaled)
  standardized <- centered / sqrt(sum(centered^2))
  result$groups$score_sum <- as.numeric(rowsum(centered, membership)) * spread
  if (!is.null(bounds$n_unresolved) && bounds$n_unresolved == 0) {
    result$statistic <- (n - 1) * sum(as.numeric(rowsum(standardized, membership))^2 / sizes)
    return(finish(result))
  }
  calibrated <- .survic_sun_permute(standardized, membership, sizes,
                                    calibration, n_perm, seed, exact_key)
  result$diagnostics$tie_tolerance <- calibrated$tie_tolerance
  result$certification$n_more_extreme <- calibrated$n_more_extreme
  result$certification$n_equal <- calibrated$n_equal
  fields <- c("statistic", "p.value", "exceedances", "permutations", "monte_carlo")
  result[fields] <- calibrated[fields]
  result$status <- "ok"
  finish(result)
}

# Incidence has already been validated by the Turnbull core. Score only the
# compatible regions and divide by the observation probability before weighting.
.survic_test_groups <- function(formula, data, na.action, caller, time_origin) {
  fail <- function(message) stop(message, call. = FALSE)
  if (!inherits(formula, "formula") || !is.call(formula) || length(formula) != 3L ||
      !identical(formula[[1L]], as.name("~")) || !is.environment(environment(formula))) {
    fail("`formula` must be a two-sided formula with a Surv response and one grouping column.")
  }
  if (!is.data.frame(data) || !nrow(data) || anyNA(names(data)) ||
      any(!nzchar(names(data))) || anyDuplicated(names(data))) {
    fail("`data` must be a nonempty data frame with unique, nonempty column names.")
  }
  group <- .survic_group_column(formula[[3L]], data, environment(formula))
  if (!is.null(dim(group)) || length(group) != nrow(data) ||
      !(is.factor(group) || !is.object(group) && (is.character(group) || is.logical(group)))) {
    fail("Grouping column must be a factor, character or logical vector; convert numeric categories to factor.")
  }
  if (is.factor(group)) {
    labels <- attr(group, "levels", exact = TRUE)
    code <- unclass(group)
    attributes(code) <- NULL
    if (!is.integer(code) || !is.character(labels) || anyNA(labels) ||
        anyDuplicated(labels) || any(code < 1L | code > length(labels), na.rm = TRUE)) {
      fail("Malformed factor grouping column.")
    }
    group <- labels[code]
  } else {
    group <- as.character(group)
    labels <- sort(unique(group), method = "radix", na.last = NA)
  }
  response <- .survic_test_response(formula, data, caller)
  cases <- .survic_cases(response, predictors = data.frame(group = group),
                         na.action = na.action, row_names = row.names(data), groups = TRUE,
                         time_origin = time_origin)
  original <- labels[labels %in% group]
  if (!is.null(cases)) {
    group <- group[cases$rows]
    response <- response[cases$rows, , drop = FALSE]
  }
  labels <- original[original %in% group]
  empty <- setdiff(original, labels)
  if (length(labels) < 2L) {
    fail(paste0("At least two observed groups are required.",
      if (length(empty)) paste0(" Groups with no eligible observations: ", paste(empty, collapse = ", "), ".")))
  }
  if (!is.null(cases)) cases$empty_groups <- empty
  list(labels = labels, membership = match(group, labels), response = response, cases = cases)
}

.survic_test_response <- function(formula, data, caller) {
  response <- eval(formula[[2L]], envir = data, enclos = environment(formula))
  if (!is.Surv(response) || !is.matrix(response) || nrow(response) != nrow(data)) {
    stop("Formula response must be a Surv matrix with exactly nrow(data) rows.", call. = FALSE)
  }
  response
}

.survic_sun_scores <- function(incidence, mass) {
  A <- incidence$A
  n <- nrow(A)
  invalid <- function(issue, rows = integer()) {
    list(scores = rep(NA_real_, n), issue = issue, bad_rows = incidence$rows[rows])
  }
  if (!.turnbull_em_real_vector(mass) || length(mass) != ncol(A) ||
      any(!is.finite(mass) | mass < 0) || abs(sum(mass) - 1) > 64 * .Machine$double.eps) {
    return(invalid("Invalid regional masses."))
  }
  probability <- as.numeric(A %*% mass)
  bad <- which(!is.finite(probability) | probability <= 0)
  if (length(bad)) return(invalid("Nonpositive or nonfinite observation probability.", bad))

  positive <- which(mass > 0)
  tail_mass <- rev(cumsum(rev(mass[positive])))
  hazard <- mass[positive] / tail_mass
  before <- c(0, cumsum(hazard))[seq_along(positive)]
  after <- c(tail_mass[-1L], 0)
  # 1 - h_j = tail after j / tail at j; avoid subtracting a hazard near 1.
  regional <- after / tail_mass - before
  scores <- correction <- numeric(n)
  sparse <- inherits(A, "dgCMatrix")
  for (k in seq_along(positive)) {
    j <- positive[k]
    if (sparse) {
      cells <- seq.int(as.double(A@p[j]) + 1, A@p[j + 1L])
      rows <- A@i[cells[A@x[cells] != 0]] + 1L
    } else {
      rows <- which(A[, j] == 1)
    }
    term <- (mass[j] / probability[rows]) * regional[k]
    # Compensate the sum for each observation (including signed cancellation).
    increment <- term - correction[rows]
    total <- scores[rows] + increment
    correction[rows] <- (total - scores[rows]) - increment
    scores[rows] <- total
  }
  bad <- which(!is.finite(scores))
  if (length(bad)) return(invalid("Nonfinite Sun scores.", bad))
  list(scores = scores, issue = NULL, bad_rows = integer())
}

.survic_sun_permute <- function(scores, membership, sizes, calibration, n_perm, seed,
                               exact_key = NULL) {
  n <- length(scores)
  statistic <- function(labels) {
    totals <- as.numeric(rowsum(scores, labels))
    (n - 1) * sum(totals^2 / sizes)
  }
  observed <- statistic(membership)
  tie_tolerance <- 64 * .Machine$double.eps * max(1, observed)
  meets_tail <- function(labels) statistic(labels) >= observed - tie_tolerance
  exceed <- 0
  more <- equal <- NA_real_
  mc <- NULL
  if (calibration == "exact") {
    if (!is.null(exact_key)) {
      target <- exact_key(membership)
      more <- equal <- tie_tolerance <- 0
    }
    # Iterate over distinct permutations of the multiset, without storing them.
    labels <- sort(membership, method = "radix")
    left <- seq_len(n - 1L)
    right <- left + 1L
    draws <- 0
    repeat {
      draws <- draws + 1
      if (is.null(exact_key)) {
        exceed <- exceed + meets_tail(labels)
      } else {
        key <- exact_key(labels)
        more <- more + (key > target)
        equal <- equal + (key == target)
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
    if (!is.null(exact_key)) exceed <- more + equal
    p <- exceed / draws
  } else {
    if (!is.null(seed)) {
      saved <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      on.exit({
        if (had_seed) assign(".Random.seed", saved, envir = .GlobalEnv)
        else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
          rm(".Random.seed", envir = .GlobalEnv)
        }
      }, add = TRUE)
      set.seed(as.integer(seed))
    }
    draws <- as.double(n_perm)
    for (b in seq_len(draws)) exceed <- exceed + meets_tail(membership[sample.int(n)])
    p <- (exceed + 1) / (draws + 1)
    # Clopper-Pearson interval for the underlying permutation tail probability.
    mc <- list(seed = seed, confidence_level = 0.95,
               conf.int = c(if (exceed == 0) 0 else stats::qbeta(0.025, exceed, draws - exceed + 1),
                            if (exceed == draws) 1 else stats::qbeta(0.975, exceed + 1, draws - exceed)))
  }
  list(statistic = observed, p.value = p, exceedances = exceed,
       permutations = draws, monte_carlo = mc, tie_tolerance = tie_tolerance,
       n_more_extreme = more, n_equal = equal)
}
