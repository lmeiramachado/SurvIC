quantile.survic_turnbull_grouped <- function(x, probs = c(0.25, 0.5, 0.75),
                                            type = "step", ...) {
  type <- match.arg(type, c("bounds", "step", "linear"))
  extra <- as.list(substitute(list(...)))[-1L]
  if (length(extra)) {
    labels <- names(extra)
    if (is.null(labels)) labels <- rep("", length(extra))
    unnamed <- !nzchar(labels)
    labels[unnamed] <- paste0("<position ", which(unnamed), ">")
    stop("Unknown quantile argument(s): ", paste(labels, collapse = ", "), ".", call. = FALSE)
  }
  if (!(is.double(probs) || is.integer(probs)) || is.object(probs) ||
      !is.null(dim(probs)) || anyNA(probs) || any(!is.finite(probs)) ||
      any(probs <= 0 | probs >= 1)) {
    stop("`probs` must be a plain numeric vector with finite values strictly between 0 and 1.", call. = FALSE)
  }
  .turnbull_group_check(x)
  ng <- nrow(x$groups); np <- length(probs)
  if (np > .Machine$integer.max || (np > 0 && ng > .Machine$integer.max / np))
    stop("Grouped quantile output exceeds the supported integer row-index limit.", call. = FALSE)
  at <- rep(seq_len(ng), each = np)
  out <- data.frame(group_id = x$groups$group_id[at],
    prob_index = rep(seq_len(np), times = ng), prob = rep(as.numeric(probs), times = ng),
    lower = rep(NA_real_, length(at)), upper = rep(NA_real_, length(at)),
    lower_attainable = rep(NA, length(at)), upper_attainable = rep(NA, length(at)),
    identified = rep(NA, length(at)), quantile = rep(NA_real_, length(at)))
  out$regions <- I(rep(list(integer()), length(at)))
  out$at_cumulative <- rep(NA, length(at))
  out$status <- x$groups$status[at]; out$converged <- x$groups$converged[at]
  out$value_status <- rep("unavailable_fit", length(at))
  diagnostics <- structure(vector("list", ng), names = x$groups$group_id)
  numerical <- character()
  for (g in seq_len(ng)) {
    fit <- x$fits[[g]]
    if (is.null(fit)) next
    id <- x$groups$group_id[g]
    result <- tryCatch(withCallingHandlers(
      quantile.survic_turnbull(fit, probs, type),
      warning = function(w) {
        if (.turnbull_group_quantile_known_warning(conditionMessage(w))) invokeRestart("muffleWarning")
        w$message <- paste0("Group ", id, ": ", conditionMessage(w)); w$group_id <- id
        warning(w); invokeRestart("muffleWarning")
      }), error = function(e) {
        e$message <- paste0("Group ", id, ": ", conditionMessage(e)); e$group_id <- id
        stop(e)
      })
    if (!is.data.frame(result) || !identical(names(result), names(out)[-1L]) ||
        nrow(result) != np || !identical(result$prob, as.numeric(probs)) ||
        !identical(result$prob_index, seq_len(np)))
      stop("Group ", id, ": invalid marginal quantile evaluation result.", call. = FALSE)
    rows <- (g - 1L) * np + seq_len(np)
    for (column in names(result)) out[[column]][rows] <- result[[column]]
    diagnostics[[g]] <- attr(result, "diagnostics")
    issues <- diagnostics[[g]]$numerical_issues
    if (nrow(issues)) numerical <- c(numerical, paste0(id, " (probability positions ",
      paste(issues$prob_index, collapse = ", "), ")"))
    # Common interpretation comes from the marginal result, not a new formula.
    for (name in c("definition", "conditioning")) attr(out, name) <- attr(result, name)
  }
  attr(out, "type") <- type; attr(out, "prob_names") <- names(probs)
  attr(out, "groups") <- x$groups; attr(out, "group_levels") <- x$group_levels
  attr(out, "time_origin") <- x$time_origin; attr(out, "diagnostics") <- diagnostics
  nc <- x$diagnostics$nonconverged_groups
  notices <- c(if (length(nc)) paste0("convergence has not been confirmed for groups ", paste(nc, collapse = ", ")),
    if (length(numerical)) paste0("numerically unresolved components for groups ", paste(numerical, collapse = "; ")))
  if (length(notices)) warning("Grouped quantiles: ", paste(notices, collapse = "; "),
    ". Supplied marginal masses are used without refitting; see the group diagnostics.", call. = FALSE)
  .survic_functional(out)
}

# Match only the two known marginal warning forms, including their combination.
# Numerical reasons and affected fields are copied from the marginal diagnostics.
.turnbull_group_quantile_known_warning <- function(message) {
  nc <- "Quantiles are evaluated from a fit whose convergence has not been confirmed; supplied masses are used without refitting."
  if (identical(message, nc)) return(TRUE)
  if (startsWith(message, paste0(nc, " "))) message <- substring(message, nchar(nc) + 2L)
  prefix <- "Numerically unresolved components at probability positions: "
  suffix <- ". See `diagnostics$numerical_issues`."
  if (!startsWith(message, prefix) || !endsWith(message, suffix)) return(FALSE)
  positions <- substr(message, nchar(prefix) + 1L, nchar(message) - nchar(suffix))
  grepl("^[1-9][0-9]*(, [1-9][0-9]*)*$", positions)
}
