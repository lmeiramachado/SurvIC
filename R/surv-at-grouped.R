surv_at.survic_turnbull_grouped <- function(object, times, type = c("step", "linear", "bounds")) {
  type <- match.arg(type)
  .turnbull_group_check(object)
  if (!(is.double(times) || is.integer(times)) || is.object(times) ||
      !is.null(dim(times)) || anyNA(times) || any(!is.finite(times))) {
    stop("`times` must be a finite numeric vector without missing values.", call. = FALSE)
  }
  groups <- object$groups
  nt <- length(times)
  ng <- nrow(groups)
  # The table uses integer positions. Reject unsupported sizes before allocation;
  # this is a representation limit, not an arbitrary statistical cutoff.
  if (nt > .Machine$integer.max || (nt > 0 && ng > .Machine$integer.max / nt)) {
    stop("Grouped survival output exceeds the supported integer row-index limit.", call. = FALSE)
  }
  at <- rep(seq_len(ng), each = nt)
  out <- data.frame(group_id = groups$group_id[at],
    time_index = rep(seq_len(nt), times = ng), time = rep(as.numeric(times), times = ng),
    status = groups$status[at], converged = groups$converged[at],
    value_status = rep("unavailable_fit", length(at)), stringsAsFactors = FALSE)
  columns <- if (type == "bounds") c("lower", "upper") else "survival"
  for (column in columns) out[[column]] <- rep(NA_real_, length(at))
  known_warning <- "Survival is evaluated from a fit whose convergence has not been confirmed (`converged = FALSE`); supplied masses are used without refitting."
  for (g in seq_len(ng)) {
    fit <- object$fits[[g]]
    if (is.null(fit)) next
    id <- groups$group_id[g]
    result <- tryCatch(withCallingHandlers(
      surv_at.survic_turnbull(fit, times, type),
      warning = function(w) {
        if (!fit$converged && identical(conditionMessage(w), known_warning)) {
          invokeRestart("muffleWarning")
        }
        # Keep the original condition class, call and payload, adding group
        # context. Signaling in a calling handler does not recurse into itself.
        w$message <- paste0("Group ", id, ": ", conditionMessage(w))
        w$group_id <- id
        warning(w)
        invokeRestart("muffleWarning")
      }), error = function(e) {
        e$message <- paste0("Group ", id, ": ", conditionMessage(e))
        e$group_id <- id
        stop(e)
      })
    # No synthetic estimate is substituted for a failed or malformed result.
    if (!is.data.frame(result) || !identical(names(result), c("time", columns)) ||
        !identical(result$time, as.numeric(times)) || nrow(result) != nt ||
        any(vapply(result[columns], function(z)
          !is.double(z) || !is.null(dim(z)) || length(z) != nt ||
            any(is.nan(z) | is.infinite(z)), logical(1))) ||
        (type == "bounds" && anyNA(result[columns]))) {
      stop("Group ", id, ": invalid marginal survival evaluation result.", call. = FALSE)
    }
    rows <- (g - 1L) * nt + seq_len(nt)
    for (column in columns) out[[column]][rows] <- result[[column]]
    out$value_status[rows] <- if (type == "bounds") rep("defined", nt) else
      ifelse(is.na(result$survival), "undefined_representation", "defined")
  }
  attr(out, "type") <- type
  attr(out, "groups") <- object$groups
  attr(out, "group_levels") <- object$group_levels
  # In base R a NULL attribute is absent; attr(out, "time_origin") is still NULL.
  attr(out, "time_origin") <- object$time_origin
  nonconverged <- object$diagnostics$nonconverged_groups
  if (length(nonconverged)) {
    warning("Survival convergence has not been confirmed for groups ",
      paste(nonconverged, collapse = ", "),
      "; supplied marginal masses are evaluated without refitting.", call. = FALSE)
  }
  .survic_functional(out)
}
