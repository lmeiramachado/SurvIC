survic_pairwise <- function(formula, data, method = "logrank", p.adjust.method = "holm",
                            calibration = c("permutation", "exact"), n_perm = 9999L,
                            seed = NULL, time_origin = NULL, tol = 1e-8, maxit = 10000L,
                            representation = c("auto", "dense", "sparse"), na.action = stats::na.omit) {
  p.adjust.method <- match.arg(p.adjust.method, c("holm", "bonferroni", "BH", "none"))
  calibration <- match.arg(calibration)
  representation <- match.arg(representation)
  if (!is.null(seed)) {
    saved <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    kind <- RNGkind()
    on.exit({
      if (!identical(RNGkind(), kind)) do.call(RNGkind, as.list(kind))
      if (had_seed) assign(".Random.seed", saved, envir = .GlobalEnv)
      else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
  }

  groups <- .survic_test_groups(formula, data, na.action, "survic_pairwise", time_origin)
  response <- groups$response
  labels <- groups$labels
  membership <- groups$membership
  sizes <- tabulate(membership, length(labels))
  pairs <- utils::combn(seq_along(labels), 2L)
  rows <- vector("list", ncol(pairs))
  tests <- vector("list", ncol(pairs))
  formula_text <- paste(deparse(formula, width.cutoff = 500L), collapse = " ")
  for (i in seq_len(ncol(pairs))) {
    ids <- pairs[, i]
    take <- which(membership %in% ids)
    pair_data <- data.frame(group = factor(membership[take], levels = ids, labels = labels[ids]))
    pair_data$response <- response[take, , drop = FALSE]
    test <- tryCatch(
      survic_test(response ~ group, pair_data, method = method, time_origin = time_origin,
                  calibration = calibration, n_perm = n_perm, seed = seed, tol = tol,
                  maxit = maxit, representation = representation),
      survic_permutation_budget = identity
    )
    if (inherits(test, "survic_test")) attr(test, "formula") <- formula_text
    tests[[i]] <- test
    rows[[i]] <- if (is.null(groups$cases)) take else groups$cases$rows[take]
  }

  results <- data.frame(group1 = labels[pairs[1L, ]], group2 = labels[pairs[2L, ]],
                        n1 = sizes[pairs[1L, ]], n2 = sizes[pairs[2L, ]],
                        stringsAsFactors = FALSE)
  results <- cbind(results, do.call(rbind, lapply(tests, .survic_pairwise_row)))
  raw <- results$p.value
  results$p.adjusted <- stats::p.adjust(raw, method = p.adjust.method, n = nrow(results))
  point <- results$certification == "certified"
  uses_family <- p.adjust.method %in% c("holm", "BH")
  supported <- if (uses_family) rep(all(point), length(point)) else point
  results$adjustment_basis <- ifelse(is.na(raw), "unavailable",
                                     ifelse(supported, "certified_points", "uncertified_or_missing"))
  bounds <- .survic_pairwise_bounds(results$p.lower, results$p.upper, p.adjust.method)
  results$p.adjusted.lower <- bounds[, 1L]
  results$p.adjusted.upper <- bounds[, 2L]

  result <- structure(list(call = match.call(), formula = formula_text, groups = labels, method = method,
                 calibration = calibration, p.adjust.method = p.adjust.method, seed = seed,
                 table = results, tests = tests, rows = rows),
            class = c("survic_pairwise", "list"))
  .survic_attach_cases(result, groups$cases)
}

.survic_pairwise_row <- function(test) {
  if (inherits(test, "survic_permutation_budget")) {
    return(data.frame(statistic = NA_real_, p.value = NA_real_, certification = "unavailable",
                      p.lower = NA_real_, p.upper = NA_real_, status = "enumeration_budget",
                      converged = NA, permutations = 0, seed = NA_integer_))
  }
  cert <- test$certification
  status <- if (identical(cert$status, "certified_bounds")) {
    "certified_bounds"
  } else if (is.na(test$p.value)) {
    "unavailable"
  } else if (identical(cert$status, "certified")) {
    "certified"
  } else if (!is.null(test$monte_carlo)) {
    "monte_carlo"
  } else if (identical(test$status, "no_contrast")) {
    "no_contrast"
  } else {
    "uncertified_enumeration"
  }
  bounds <- c(NA_real_, NA_real_)
  if (status == "certified_bounds") {
    bounds <- c(cert$p.lower, cert$p.upper)
  } else if (status == "certified") {
    # A certified rational probability may be rounded in its stored double.
    p <- test$p.value
    if (p %in% c(0, 1)) bounds <- rep(p, 2L)
    else if (.sun_bound_machine()) bounds <- pmin(1, pmax(0, .sun_bound_out(rep(p, 2L), c(-1, 1))))
  }
  seed <- test$monte_carlo$seed
  data.frame(statistic = test$statistic, p.value = test$p.value, certification = status,
             p.lower = bounds[1L], p.upper = bounds[2L], status = test$status,
             converged = test$fit$converged, permutations = test$permutations,
             seed = if (is.null(seed)) NA_integer_ else as.integer(seed))
}

.survic_pairwise_bounds <- function(lower, upper, method) {
  bounds <- cbind(lower, upper)
  known <- !is.na(lower) & !is.na(upper)
  n <- length(lower)
  if (method == "none") return(bounds)
  if (method == "BH" || !.sun_bound_machine()) return(matrix(NA_real_, n, 2L))
  if (n == 1L) return(bounds)
  # With n fixed, the Holm adjusted p-value for i is the maximum over
  # subsets S containing i of min(1, |S| * min(p[S])). It is thus monotone
  # in every input, including at ties and when the sort order can change.
  lower[!known] <- 0
  upper[!known] <- 1
  lo <- stats::p.adjust(lower, method = method, n = n)
  hi <- stats::p.adjust(upper, method = method, n = n)
  # The two implementations select among products of exact integer
  # multipliers and the binary64 endpoints. Widen the selected products.
  bounds[known, 1L] <- pmax(0, .sun_bound_out(lo[known], -1))
  bounds[known, 2L] <- pmin(1, .sun_bound_out(hi[known], 1))
  bounds
}

summary.survic_pairwise <- function(object, ...) {
  .turnbull_summary_dots(...)
  result <- unclass(object)[c("call", "formula", "groups", "method", "calibration",
                             "p.adjust.method", "seed", "table")]
  result$n_comparisons <- nrow(result$table)
  failed <- which(result$table$converged %in% FALSE)
  if (length(failed)) {
    limits <- rep(NA_integer_, result$n_comparisons)
    for (i in failed) {
      limit <- object$tests[[i]]$fit$diagnostics$maxit
      if (length(limit)) limits[i] <- limit
    }
    attr(result, "em_limit") <- limits
  }
  class(result) <- "summary_survic_pairwise"
  .survic_attach_cases(result, attr(object, "analysis_sample", exact = TRUE))
}

print.survic_pairwise <- function(x, digits = 5L, ...) {
  print(summary(x), digits = digits, ...)
  invisible(x)
}

print.summary_survic_pairwise <- function(x, digits = 5L, ...) {
  .turnbull_summary_dots(...)
  if (!.turnbull_em_real_vector(digits) || length(digits) != 1L || !digits %in% seq_len(22L)) {
    stop("`digits` must be an integer-valued scalar between 1 and 22.", call. = FALSE)
  }
  cat("Pairwise interval-censored survival comparisons (", x$method, ")\n", sep = "")
  cat("Formula: ", x$formula, "\n", sep = "")
  calibration <- switch(x$calibration, permutation = "Monte Carlo permutation",
                        exact = "permutation enumeration")
  cat("Comparisons: ", x$n_comparisons, "   Calibration: ", calibration,
      "   Adjustment: ", x$p.adjust.method, "\n\n", sep = "")
  tab <- x$table
  cat("Number of observations: ", sum(tab$n1 + tab$n2) / (length(x$groups) - 1L), "\n", sep = "")
  .survic_print_cases(x)
  view <- tab[c("group1", "group2", "n1", "n2", "statistic", "p.value", "p.adjusted", "certification")]
  print(.survic_display_table(view, digits), row.names = FALSE, right = TRUE)
  if (any(tab$certification == "certified_bounds")) {
    cat("Numerical certificate bounds are available in the comparison table.\n")
  }
  has_points <- !is.na(tab$p.adjusted)
  if (any(has_points & tab$certification == "uncertified_enumeration")) {
    cat("Some adjusted p-values use permutation enumeration without a numerical certificate.\n")
  }
  if (any(has_points) && anyNA(tab$p.value) && x$p.adjust.method %in% c("holm", "BH")) {
    cat("The adjustment uses the full family size, including pairs without point p-values.\n")
  }
  labels <- paste(encodeString(tab$group1, quote = '"'), "vs",
                  encodeString(tab$group2, quote = '"'))
  failed <- which(tab$converged %in% FALSE)
  limit <- attr(x, "em_limit", exact = TRUE)
  for (i in failed) {
    .survic_test_print_em_limit(paste("Pooled Turnbull fit for", labels[i]), limit[i],
      point = !is.na(tab$p.value[i]), bounds = tab$certification[i] == "certified_bounds",
      retry = tab$status[i] == "fit_not_converged", caller = "survic_pairwise")
  }
  other_unavailable <- setdiff(which(tab$certification == "unavailable"), failed)
  if (length(other_unavailable)) {
    cat("No p-value is available for ", paste(labels[other_unavailable], collapse = "; "), ".\n", sep = "")
  }
  invisible(x)
}
