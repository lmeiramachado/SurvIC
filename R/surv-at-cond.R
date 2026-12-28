surv_at.survic_turnbull_cond <- function(object, times, type = c("step", "linear", "bounds")) {
  type <- match.arg(type)
  if (!inherits(object, "survic_turnbull_cond") || !is.list(object) ||
      !is.null(dim(object))) {
    stop("`object` must be a fitted `survic_turnbull_cond` object.", call. = FALSE)
  }
  if (!.turnbull_cond_numeric(times)) {
    stop("`times` must be a finite numeric vector without missing values.", call. = FALSE)
  }
  # Reuse the existing checks of the target records and their marginal fits.
  # keep_summaries = FALSE only reads stored metadata.
  targets <- .turnbull_cond_summary_data(object, keep_summaries = FALSE)$diagnostics
  nt <- length(times)
  n_targets <- nrow(targets)
  if (nt > .Machine$integer.max || (nt > 0 && n_targets > .Machine$integer.max / nt)) {
    stop("Conditional survival output exceeds the supported integer row-index limit.",
         call. = FALSE)
  }
  times <- as.numeric(times)
  at_rows <- rep(seq_len(n_targets), each = nt)
  out <- data.frame(at_index = targets$at_index[at_rows], at = targets$at[at_rows],
    time_index = rep(seq_len(nt), times = n_targets), time = rep(times, times = n_targets),
    status = targets$status[at_rows], converged = targets$converged[at_rows],
    value_status = rep("unavailable_fit", length(at_rows)))
  columns <- if (type == "bounds") c("lower", "upper") else "survival"
  for (column in columns) out[[column]] <- rep(NA_real_, length(at_rows))
  diagnostics <- vector("list", n_targets)
  known_warning <- "Survival is evaluated from a fit whose convergence has not been confirmed (`converged = FALSE`); supplied masses are used without refitting."
  for (j in targets$at_index) {
    fit <- object$fits[[j]]
    if (is.null(fit)) next
    if (!identical(fit$time_origin, object$time_origin)) {
      stop("Target at_index ", j, ": inconsistent `time_origin`.", call. = FALSE)
    }
    result <- tryCatch(withCallingHandlers(
      surv_at.survic_turnbull(fit, times, type),
      warning = function(w) {
        if (!fit$converged && identical(conditionMessage(w), known_warning)) {
          invokeRestart("muffleWarning")
        }
        w$message <- paste0("Target at_index ", j, ": ", conditionMessage(w))
        w$at_index <- j
        warning(w)
        invokeRestart("muffleWarning")
      }), error = function(e) {
        e$message <- paste0("Target at_index ", j, ": ", conditionMessage(e))
        e$at_index <- j
        stop(e)
      })
    if (!is.data.frame(result) || !identical(names(result), c("time", columns)) ||
        !identical(result$time, times) || nrow(result) != nt ||
        any(vapply(result[columns], function(z)
          !is.double(z) || !is.null(dim(z)) || length(z) != nt ||
            any(is.nan(z) | is.infinite(z)), logical(1))) ||
        (type == "bounds" && anyNA(result[columns]))) {
      stop("Target at_index ", j, ": invalid marginal survival evaluation result.",
           call. = FALSE)
    }
    rows <- (j - 1L) * nt + seq_len(nt)
    for (column in columns) out[[column]][rows] <- result[[column]]
    out$value_status[rows] <- if (type == "bounds") rep("defined", nt) else
      ifelse(is.na(result$survival), "undefined_representation", "defined")
    diagnostics[[j]] <- fit$diagnostics
  }
  attr(out, "targets") <- targets
  attr(out, "diagnostics") <- diagnostics
  attr(out, "time_origin") <- object$time_origin
  nonconverged <- targets$at_index[targets$converged %in% FALSE]
  if (length(nonconverged)) {
    warning("Survival convergence has not been confirmed for targets at_index ",
      paste(nonconverged, collapse = ", "),
      ". Supplied marginal masses are evaluated without refitting.", call. = FALSE)
  }
  .survic_functional(out, type)
}
