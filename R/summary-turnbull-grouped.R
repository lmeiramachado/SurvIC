NULL

print.survic_turnbull_grouped <- function(x, digits = 5L, ..., details = FALSE) {
  .turnbull_summary_dots(...)
  .turnbull_print_args(digits, details = details)
  s <- .turnbull_group_prepare(x)
  labels <- .turnbull_summary_group_labels(s$groups)
  .turnbull_group_print_table(s, labels)
  if (details) .turnbull_group_print_diagnostics(s, labels)
  invisible(x)
}

summary.survic_turnbull_grouped <- function(object, ..., digits = 5L, show_all = FALSE,
                                            details = FALSE) {
  .turnbull_summary_dots(...)
  .turnbull_print_args(digits, show_all, details)
  result <- .turnbull_group_prepare(object)
  ids <- result$diagnostics$nonconverged_groups
  if (length(ids)) warning(paste0("Summary: convergence not confirmed for groups ",
    paste(ids, collapse = ", "), "; stored marginal summaries are retained without refitting."), call. = FALSE)
  .turnbull_summary_style(result, digits, show_all, details)
}

print.summary_survic_turnbull_grouped <- function(x, digits = 5L, max_regions = Inf, ...,
                                                  show_all = FALSE, details = FALSE) {
  .turnbull_summary_dots(...)
  style <- attr(x, "print_options", exact = TRUE)
  if (!is.null(style)) {
    if (missing(digits)) digits <- style$digits
    if (missing(show_all)) show_all <- style$show_all
    if (missing(details)) details <- style$details
  }
  .turnbull_print_args(digits, show_all, details, max_regions)
  .turnbull_group_check(x, summarized = TRUE)
  labels <- .turnbull_summary_group_labels(x$groups)
  .turnbull_group_print_table(x, labels)
  for (g in which(!vapply(x$summaries, is.null, logical(1)))) {
    cat("\nGroup ", labels[g], "\n", sep = "")
    .turnbull_print_regions(x$summaries[[g]]$regions, digits, show_all, max_regions)
  }
  if (details) .turnbull_group_print_diagnostics(x, labels)
  invisible(x)
}

# Validate metadata and existing values only; never evaluate formulas or calls.
.turnbull_group_check <- function(x, summarized = FALSE) {
  fail <- function(field) stop("Invalid grouped ", if (summarized) "summary" else "fit",
                               ": `", field, "` is missing or inconsistent.", call. = FALSE)
  real <- function(z) (is.double(z) || is.integer(z)) && !is.object(z) && is.null(dim(z))
  scalar <- function(z) real(z) && length(z) == 1L && is.finite(z)
  flag <- function(z) is.logical(z) && !is.object(z) && is.null(dim(z)) && length(z) == 1L && !is.na(z)
  chars <- function(z) is.character(z) && !is.object(z) && is.null(dim(z)) && !anyNA(z)
  record <- function(z, needed, field) {
    if (!is.list(z) || !is.null(dim(z)) || is.null(names(z)) || anyNA(names(z)) ||
        any(!nzchar(names(z))) || anyDuplicated(names(z)) || !all(needed %in% names(z))) fail(field)
  }
  fields <- c("call", "formula", "groups", "group_levels", "time_origin", "control", "diagnostics")
  expected_class <- if (summarized) "summary_survic_turnbull_grouped" else "survic_turnbull_grouped"
  if (!identical(class(x), expected_class)) fail("class")
  record(x, c(fields, if (summarized) c("table", "summaries") else c("fits", "rows")), "object")
  if (!is.call(x$call)) fail("call")
  f <- x$formula
  if (!inherits(f, "formula") || !is.call(f) || length(f) != 3L ||
      !identical(f[[1L]], as.name("~")) || !is.environment(environment(f))) fail("formula")
  vars <- function(e) {
    if (is.symbol(e) && !as.character(e) %in% c(".", "...")) return(as.character(e))
    if (is.call(e) && length(e) == 3L && identical(e[[1L]], as.name("+")))
      return(c(vars(e[[2L]]), vars(e[[3L]])))
    if (is.call(e) && .survic_formula_function(e) %in% c("factor", "as.factor")) {
      return(.survic_group_name(e))
    }
    fail("formula RHS")
  }
  vnames <- vars(f[[3L]])
  if (anyDuplicated(vnames)) fail("formula RHS")
  groups <- x$groups
  gn <- c("group_id", "categories", "n_observations", "n_active", "n_zero", "status", "converged")
  if (!is.data.frame(groups) || !identical(names(groups), gn) || nrow(groups) < 1L) fail("groups")
  ng <- nrow(groups); ids <- paste0("g", seq_len(ng))
  if (!identical(groups$group_id, ids)) fail("groups$group_id")
  for (nm in c("n_observations", "n_active", "n_zero")) {
    z <- groups[[nm]]
    if (!real(z) || length(z) != ng || any(!is.finite(z)) || any(z < 0 | z != floor(z))) fail(paste0("groups$", nm))
  }
  if (any(groups$n_observations < 1 | groups$n_active + groups$n_zero != groups$n_observations)) fail("groups counts")
  available <- groups$n_active > 0
  if (!any(available)) fail("groups: no available fit")
  if (!chars(groups$status) || length(groups$status) != ng ||
      any(!groups$status %in% c("kkt_satisfied", "maxit_reached", "no_positive_weight"))) fail("groups$status")
  z <- groups$converged
  if (!is.logical(z) || is.object(z) || !is.null(dim(z)) || length(z) != ng ||
      !identical(is.na(z), !available) ||
      any(groups$status != ifelse(!available, "no_positive_weight", ifelse(z, "kkt_satisfied", "maxit_reached")))) fail("groups$convergence")
  cats <- groups$categories
  if (!is.list(cats) || !is.null(dim(cats)) || length(cats) != ng) fail("groups$categories")
  record(x$group_levels, vnames, "group_levels")
  if (!identical(names(x$group_levels), vnames)) fail("group_levels names")
  for (g in seq_len(ng)) {
    record(cats[[g]], vnames, paste0("groups$categories[[", g, "]]"))
    if (!identical(names(cats[[g]]), vnames)) fail("category names")
  }
  codes <- vector("list", length(vnames))
  for (j in seq_along(vnames)) {
    nm <- vnames[j]; meta <- x$group_levels[[nm]]
    record(meta, c("type", "levels", "unused"), paste0("group_levels$", nm))
    if (!chars(meta$type) || length(meta$type) != 1L ||
        !meta$type %in% c("factor", "ordered", "character", "logical")) fail("group_levels$type")
    lev <- meta$levels
    if (meta$type == "logical") {
      if (!identical(lev, c(FALSE, TRUE))) fail("logical levels")
    } else if (!chars(lev) || !length(lev) || anyDuplicated(lev)) fail("category levels")
    if (meta$type == "character" && !identical(lev, sort(lev, method = "radix"))) fail("character level order")
    codes[[j]] <- integer(ng)
    for (g in seq_len(ng)) {
      z <- cats[[g]][[nm]]
      if (!is.null(dim(z)) || length(z) != 1L || anyNA(z)) fail(paste0("category ", nm, " in ", ids[g]))
      if (meta$type %in% c("factor", "ordered")) {
        if (!is.factor(z) || is.ordered(z) != (meta$type == "ordered") ||
            !is.integer(unclass(z)) || !identical(levels(z), lev) ||
            as.integer(z) < 1L || as.integer(z) > length(lev)) fail("factor category")
        code <- as.integer(z)
      } else {
        if (is.object(z) || (meta$type == "logical" && !is.logical(z)) ||
            (meta$type == "character" && !is.character(z))) fail("category type")
        code <- match(z, lev)
        if (is.na(code)) fail("category outside levels")
      }
      codes[[j]][g] <- code
    }
    if (!identical(meta$unused, lev[!seq_along(lev) %in% codes[[j]]])) fail("unused levels")
  }
  keys <- do.call(paste, c(codes, sep = ":"))
  if (anyDuplicated(keys) || !identical(do.call(order, c(codes, list(method = "radix"))), seq_len(ng))) fail("category tuple order/duplicates")
  if (!is.null(x$time_origin) && !scalar(x$time_origin)) fail("time_origin")
  ctrl <- x$control
  record(ctrl, c("init", "tol", "maxit", "representation", "trace"), "control")
  if (!is.null(ctrl$init) || !scalar(ctrl$tol) || ctrl$tol <= 0 || ctrl$tol >= 1 ||
      !scalar(ctrl$maxit) || ctrl$maxit < 1 || ctrl$maxit != floor(ctrl$maxit) ||
      !chars(ctrl$representation) || length(ctrl$representation) != 1L ||
      !ctrl$representation %in% c("auto", "dense", "sparse") || !flag(ctrl$trace)) fail("control")
  ds <- x$diagnostics
  counts <- list(n_observations = sum(groups$n_observations), n_groups = ng,
    n_fitted = sum(available), n_unavailable = sum(!available), n_nonconverged = sum(!groups$converged[available]))
  record(ds, c(names(counts), "unavailable_groups", "nonconverged_groups", "warnings"), "diagnostics")
  for (nm in names(counts)) if (!scalar(ds[[nm]]) || ds[[nm]] != counts[[nm]]) fail(paste0("diagnostics$", nm))
  if (!identical(ds$unavailable_groups, ids[!available]) ||
      !identical(ds$nonconverged_groups, ids[available & !is.na(groups$converged) & !groups$converged])) fail("diagnostics group IDs")
  named_list <- function(z, field) {
    if (!is.list(z) || !is.null(dim(z)) || !identical(names(z), ids)) fail(field)
  }
  named_list(ds$warnings, "diagnostics$warnings")
  for (g in seq_len(ng)) {
    if ((!available[g] && !is.null(ds$warnings[[g]])) ||
        (!is.null(ds$warnings[[g]]) && !chars(ds$warnings[[g]]))) fail("diagnostics warning messages")
  }
  marginals <- if (summarized) x$summaries else x$fits
  named_list(marginals, if (summarized) "summaries" else "fits")
  if (!summarized) {
    named_list(x$rows, "rows")
    expected <- attr(x, "analysis_sample", exact = TRUE)$rows
    if (is.null(expected)) expected <- seq_len(counts$n_observations)
    for (g in seq_len(ng)) {
      z <- x$rows[[g]]
      if (!is.integer(z) || is.object(z) || !is.null(dim(z)) || anyNA(z) ||
          length(z) != groups$n_observations[g] || any(!z %in% expected) ||
          is.unsorted(z, strictly = TRUE)) fail(paste0("rows$", ids[g]))
    }
    positions <- unlist(x$rows, use.names = FALSE)
    if (length(positions) != counts$n_observations || anyDuplicated(positions) ||
        !identical(sort(positions), expected)) fail("rows partition")
  }
  for (g in seq_len(ng)) {
    m <- marginals[[g]]
    if (!available[g]) {
      if (!is.null(m)) fail(paste0(ids[g], ": unavailable marginal must be NULL"))
      next
    }
    tryCatch(.turnbull_summary_check(m, summarized = summarized),
      error = function(e) fail(paste0(ids[g], ": ", conditionMessage(e))))
    if (m$dimensions[["n_observations"]] != groups$n_observations[g] ||
        m$dimensions[["n_active"]] != groups$n_active[g] ||
        !identical(m$converged, groups$converged[g]) || !identical(m$status, groups$status[g]) ||
        !identical(m$time_origin, x$time_origin) || !identical(m$control, ctrl)) fail(paste0(ids[g], ": marginal metadata"))
    if (ctrl$representation != "auto" && m$representation != ctrl$representation) fail(paste0(ids[g], ": representation"))
  }
  if (!summarized) {
    original_ids <- unlist(lapply(marginals[available], function(m) m$data$id), use.names = FALSE)
    if (anyDuplicated(original_ids)) fail("duplicate observation IDs across available groups")
  } else if (!identical(x$table, .turnbull_group_table(groups, marginals))) fail("table disagrees with marginal summaries")
  invisible(NULL)
}

# Copy summary fields into a comparable table; no statistical quantities are recomputed.
.turnbull_group_table <- function(groups, summaries) {
  tab <- groups[c("group_id", "categories", "n_observations", "n_active", "n_zero")]
  n <- nrow(tab)
  for (nm in c("weight_sum", "min_positive", "max_positive", "loglik", "kkt_residual", "tolerance", "loglik_change", "mass_change")) tab[[nm]] <- rep(NA_real_, n)
  for (nm in c("sum_finite", "all_positive_equal", "all_positive_unit", "gradient_finite", "loglik_monotonicity_warning")) tab[[nm]] <- rep(NA, n)
  tab$n_regions <- tab$iterations <- rep(NA_integer_, n)
  tab$status <- groups$status; tab$converged <- groups$converged
  tab$representation <- rep(NA_character_, n)
  for (g in seq_len(n)) {
    s <- summaries[[g]]
    if (is.null(s)) { tab$weight_sum[g] <- 0; tab$sum_finite[g] <- TRUE; next }
    w <- s$weight_summary
    tab$weight_sum[g] <- w$sum
    for (nm in c("min_positive", "max_positive", "sum_finite", "all_positive_equal", "all_positive_unit")) tab[[nm]][g] <- w[[nm]]
    for (nm in c("loglik", "kkt_residual", "iterations", "representation", "loglik_change", "mass_change")) tab[[nm]][g] <- s[[nm]]
    tab$n_regions[g] <- s$dimensions[["n_regions"]]
    tab$tolerance[g] <- s$control$tol
    for (nm in c("gradient_finite", "loglik_monotonicity_warning")) tab[[nm]][g] <- s$diagnostics$em[[nm]]
  }
  tab
}

.turnbull_group_prepare <- function(object) {
  .turnbull_group_check(object)
  summaries <- structure(vector("list", length(object$fits)), names = names(object$fits))
  known_warning <- "Summary of a fit whose convergence has not been confirmed (`converged = FALSE`); the stored iterate and diagnostics are retained without refitting."
  for (g in seq_along(object$fits)) {
    fit <- object$fits[[g]]
    if (is.null(fit)) next
    summaries[[g]] <- withCallingHandlers(summary.survic_turnbull(fit), warning = function(w) {
      if (!fit$converged && identical(conditionMessage(w), known_warning)) invokeRestart("muffleWarning")
    })
  }
  result <- list(call = object$call, formula = object$formula, groups = object$groups,
    group_levels = object$group_levels, table = .turnbull_group_table(object$groups, summaries),
    summaries = summaries, time_origin = object$time_origin, control = object$control, diagnostics = object$diagnostics)
  class(result) <- "summary_survic_turnbull_grouped"
  .survic_attach_cases(result, attr(object, "analysis_sample", exact = TRUE))
}

.turnbull_summary_group_labels <- function(groups) {
  labels <- vapply(groups$categories, function(categories) {
    if (length(categories) == 1L) {
      value <- as.character(categories[[1L]])
      return(encodeString(value, quote = if (nzchar(value)) "" else '"'))
    }
    values <- vapply(categories, function(z) {
      if (is.logical(z)) as.character(z) else encodeString(as.character(z), quote = '"')
    }, character(1))
    paste(paste0(encodeString(names(categories), quote = '"'), "=", values), collapse = "; ")
  }, character(1))
  if (anyDuplicated(labels)) labels <- paste0(labels, " [", groups$group_id, "]")
  labels
}

.turnbull_group_print_table <- function(x, labels) {
  cat("Grouped Turnbull interval-censored survival fits\n")
  cat("Observations: ", x$diagnostics$n_observations, "\n", sep = "")
  .survic_print_cases(x)
  cat("\n")
  tab <- x$table
  counts <- vapply(x$summaries, function(s) {
    if (is.null(s)) rep(NA_integer_, 4L) else s$censoring_counts$n
  }, integer(4L))
  display <- data.frame(group = labels, n = tab$n_observations,
    interval = counts[2L, ], left = counts[3L, ], right = counts[4L, ],
    exact = counts[1L, ], regions = tab$n_regions,
    convergence = ifelse(is.na(tab$converged), "unavailable",
                         ifelse(tab$converged, "converged", "NOT CONVERGED")))
  columns <- Map(function(name, values) {
    format(c(name, ifelse(is.na(values), "-", values)),
           justify = if (name == "group") "left" else "right")
  }, names(display), display)
  writeLines(do.call(paste, unname(columns)))
  if (x$diagnostics$n_unavailable) cat("Unavailable: all observation weights are zero.\n")
  affected <- which(tab$loglik_monotonicity_warning %in% TRUE |
                      tab$gradient_finite %in% FALSE)
  for (g in affected) {
    .turnbull_print_anomalies(tab$loglik_monotonicity_warning[g],
                              tab$gradient_finite[g], group = labels[g])
  }
}

.turnbull_group_print_diagnostics <- function(x, labels) {
  cat("\nDiagnostics by group (normalized weighted log-likelihood separately per group)\n")
  for (nm in names(x$group_levels)) {
    unused <- x$group_levels[[nm]]$unused
    if (length(unused)) cat("Unused levels for ", encodeString(nm, quote = '"'), ": ",
      paste(encodeString(as.character(unused), quote = '"'), collapse = ", "), "\n", sep = "")
  }
  for (g in seq_along(x$summaries)) {
    cat("\n", labels[g], " [", x$groups$group_id[g], "]\n", sep = "")
    s <- x$summaries[[g]]
    if (is.null(s)) cat("Unavailable: all observation weights are zero.\n")
    else .turnbull_print_diagnostics(s)
  }
}
