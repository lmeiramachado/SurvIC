turnbull_by <- function(formula, data, weights = NULL, ids = NULL,
                        time_origin = NULL, tol = 1e-8, maxit = 10000L,
                        representation = c("auto", "dense", "sparse"),
                        trace = FALSE, na.action = stats::na.omit) {
  call <- match.call()
  caller <- parent.frame()
  fail <- function(message) stop(message, call. = FALSE)
  if (!inherits(formula, "formula") || !is.call(formula) || length(formula) != 3L ||
      !identical(formula[[1L]], as.name("~")) || !is.environment(environment(formula)))
    fail("`formula` must be a two-sided formula with a Surv response and categorical columns.")
  if (!is.data.frame(data) || nrow(data) == 0L || is.null(names(data)) ||
      anyNA(names(data)) || any(!nzchar(names(data))) || anyDuplicated(names(data)))
    fail("`data` must be a nonempty data frame with unique, nonmissing, nonempty column names.")
  columns <- function(expr) {
    if (is.call(expr) && identical(expr[[1L]], as.name("+")) && length(expr) == 3L)
      return(c(columns(expr[[2L]]), columns(expr[[3L]])))
    list(expr)
  }
  terms <- columns(formula[[3L]])
  vars <- vapply(terms, .survic_group_name, "")
  if (anyDuplicated(vars)) fail("Formula RHS contains duplicate grouping columns.")
  n <- nrow(data)
  grouped <- stats::setNames(lapply(terms, .survic_group_column, data = data, envir = environment(formula)), vars)
  for (v in vars) {
    z <- grouped[[v]]
    if (!is.null(dim(z)) || length(z) != n ||
        !(is.factor(z) || !is.object(z) && (is.character(z) || is.logical(z))))
      fail(paste0("Grouping column `", v, "` must be a factor, character or logical vector of length n; convert numeric categories explicitly to factor."))
    if (is.factor(z)) {
      lev <- levels(z)
      if (!is.integer(unclass(z)) || !is.character(lev) || anyNA(lev) || anyDuplicated(lev) ||
          any(as.integer(z) < 1L | as.integer(z) > length(lev), na.rm = TRUE))
        fail(paste0("Malformed factor grouping column `", v, "`."))
    }
  }
  response <- tryCatch(eval(formula[[2L]], envir = data, enclos = environment(formula)),
    error = function(e) fail(paste0("Cannot evaluate formula response: ", conditionMessage(e))))
  if (!is.Surv(response) || !is.matrix(response) || nrow(response) != n)
    fail("Formula response must be a Surv matrix with exactly nrow(data) rows; rows cannot be omitted or recycled.")
  evaluate <- function(expr, label) tryCatch(eval(expr, envir = data, enclos = caller),
    error = function(e) fail(paste0("Cannot evaluate `", label, "`: ", conditionMessage(e))))
  w <- evaluate(substitute(weights), "weights")
  id <- evaluate(substitute(ids), "ids")
  grouped <- as.data.frame(grouped, optional = TRUE, row.names = row.names(data))
  cases <- .survic_cases(response, predictors = grouped, weights = w, ids = id,
                         na.action = na.action, row_names = row.names(data), groups = TRUE,
                         time_origin = time_origin)
  if (!is.null(cases)) {
    keep <- cases$rows
    keys <- do.call(paste, c(lapply(grouped, function(z) match(z, unique(z))), sep = ":"))
    observed <- stats::complete.cases(grouped)
    gone <- which(observed & !keys %in% keys[keep] & !duplicated(keys))
    cases$empty_groups <- if (length(gone)) {
      do.call(paste, c(lapply(grouped[gone, , drop = FALSE], as.character), sep = " / "))
    } else character()
    response <- response[keep, , drop = FALSE]
    w <- w[keep]
    id <- if (is.null(id)) keep else id[keep]
    grouped <- grouped[keep, , drop = FALSE]
    n <- length(keep)
  }
  codes <- group_levels <- structure(vector("list", length(vars)), names = vars)
  for (v in vars) {
    z <- grouped[[v]]
    if (is.factor(z)) {
      lev <- levels(z)
      code <- as.integer(z)
      kind <- if (is.ordered(z)) "ordered" else "factor"
    } else {
      lev <- if (is.logical(z)) c(FALSE, TRUE) else sort(unique(z), method = "radix")
      code <- match(z, lev)
      kind <- if (is.logical(z)) "logical" else "character"
    }
    codes[[v]] <- code
    group_levels[[v]] <- list(type = kind, levels = lev, unused = lev[!seq_along(lev) %in% code])
  }
  if (is.numeric(w) && !is.complex(w) && is.null(dim(w)) && length(w) == n &&
      all(is.finite(w)) && all(w == 0))
    fail("No adjustable group: all observation weights are zero.")
  validated <- tryCatch(.ic_validate(response, weights = w, ids = id, time_origin = time_origin),
    error = function(e) fail(paste0("Invalid grouped input (original row positions): ", conditionMessage(e))))
  representation <- match.arg(representation)
  # Integer tuple keys cannot collide when category labels contain separators.
  key <- do.call(paste, c(unname(codes), sep = ":"))
  ordering <- do.call(order, c(unname(codes), list(method = "radix")))
  unique_keys <- unique(key[ordering])
  membership <- match(key, unique_keys)
  ng <- length(unique_keys)
  group_id <- paste0("g", seq_len(ng))
  rows <- split(seq_len(n), factor(membership, levels = seq_len(ng)))
  names(rows) <- group_id
  fits <- structure(vector("list", ng), names = group_id)
  categories <- lapply(rows, function(at) lapply(grouped, function(z) z[at[1L]]))
  counts <- lengths(rows)
  active <- vapply(rows, function(at) sum(validated$weight[at] > 0), integer(1))
  groups <- data.frame(group_id = group_id, n_observations = unname(counts),
    n_active = unname(active), n_zero = unname(counts - active),
    status = rep("no_positive_weight", ng), converged = rep(NA, ng), stringsAsFactors = FALSE)
  groups$categories <- I(unname(categories))
  groups <- groups[c("group_id", "categories", "n_observations", "n_active", "n_zero", "status", "converged")]
  recorded <- vector("list", ng)
  common_control <- NULL
  for (g in which(active > 0L)) {
    at <- rows[[g]]
    warnings <- character()
    fit <- tryCatch(withCallingHandlers(
      turnbull(response[at, , drop = FALSE], weights = validated$weight[at],
               ids = validated$id[at], time_origin = time_origin, tol = tol,
               maxit = maxit, representation = representation, trace = trace),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = function(e) fail(paste0("Turnbull fit failed for group ", group_id[g],
        " (see grouping categories; original rows ", paste(at, collapse = ", "), "): ", conditionMessage(e))))
    fits[[g]] <- fit
    groups$status[g] <- fit$status
    groups$converged[g] <- fit$converged
    if (is.null(common_control)) common_control <- fit$control
    recorded[[g]] <- warnings
  }
  names(recorded) <- group_id
  unavailable <- group_id[active == 0L]
  nonconverged <- group_id[!is.na(groups$converged) & !groups$converged]
  diagnostics <- list(n_observations = n, n_groups = ng, n_fitted = sum(active > 0L),
    n_unavailable = length(unavailable), n_nonconverged = length(nonconverged),
    unavailable_groups = unavailable, nonconverged_groups = nonconverged,
    warnings = recorded)
  if (!is.null(cases)) rows <- lapply(rows, function(i) cases$rows[i])
  result <- list(call = call, formula = formula, fits = fits, groups = groups, rows = rows,
    group_levels = group_levels, time_origin = time_origin, control = common_control,
    diagnostics = diagnostics)
  class(result) <- "survic_turnbull_grouped"
  # Consolidate expected non-convergence notices, but preserve every other warning.
  for (g in seq_len(ng)) for (message in recorded[[g]]) {
    if (!is.null(fits[[g]]) && !fits[[g]]$converged && startsWith(message, "EM did not converge (")) next
    warning(paste0("Group ", group_id[g], ": ", message), call. = FALSE)
  }
  notices <- c(if (length(unavailable)) paste0("No positive weights in groups: ", paste(unavailable, collapse = ", "), "; fits retained as NULL."),
    if (length(nonconverged)) paste0("Convergence not confirmed in groups: ", paste(nonconverged, collapse = ", "), "; marginal fits retained."))
  if (length(notices)) warning(paste(notices, collapse = " "), call. = FALSE)
  .survic_attach_cases(result, cases)
}
