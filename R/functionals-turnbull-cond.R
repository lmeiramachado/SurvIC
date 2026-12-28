quantile.survic_turnbull_cond <- function(x, probs = c(0.25, 0.5, 0.75),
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
  if (!.turnbull_cond_numeric(probs) || any(probs <= 0 | probs >= 1)) {
    stop("`probs` must be a plain numeric vector with finite values strictly between zero and one.",
         call. = FALSE)
  }
  .turnbull_cond_functional(x, probs, "prob", type, "quantiles",
    function(fit) quantile.survic_turnbull(fit, probs, type),
    .turnbull_group_quantile_known_warning)
}

rmst.survic_turnbull_cond <- function(object, tau, type = "step", start = NULL, ...) {
  type <- match.arg(type, c("bounds", "step", "linear"))
  if (length(as.list(substitute(list(...)))[-1L])) {
    stop("Unknown RMST arguments in `...`.", call. = FALSE)
  }
  if (!.turnbull_cond_numeric(tau)) {
    stop("`tau` must be a finite plain numeric vector.", call. = FALSE)
  }
  if (!is.null(start) && (!.turnbull_cond_numeric(start) || length(start) != 1L)) {
    stop("`start` must be NULL or a finite numeric scalar.", call. = FALSE)
  }
  out <- .turnbull_cond_functional(object, tau, "tau", type, "RMST",
    function(fit) rmst.survic_turnbull(fit, tau, type, start),
    .rmst_group_known_warning)
  attr(out, "effective_start") <- vapply(attr(out, "marginal_metadata"), function(meta) {
    if (is.null(meta)) return(NA_real_)
    if (!is.null(start)) return(as.numeric(start))
    if (!is.null(meta$time_origin)) as.numeric(meta$time_origin) else 0
  }, numeric(1))
  out
}

# Assemble rows from marginal results without making new statistical decisions.
.turnbull_cond_functional <- function(object, query, query_name, type, label, evaluate,
                                       known_warning) {
  if (!inherits(object, "survic_turnbull_cond") || !is.list(object) ||
      !is.null(dim(object))) {
    stop("`object` must be a fitted `survic_turnbull_cond` object.", call. = FALSE)
  }
  targets <- .turnbull_cond_summary_data(object, keep_summaries = FALSE)$diagnostics
  nq <- length(query)
  n_targets <- nrow(targets)
  if (nq > .Machine$integer.max || (nq > 0 && n_targets > .Machine$integer.max / nq)) {
    stop("Conditional ", label, " output exceeds the supported integer row-index limit.",
         call. = FALSE)
  }
  at_rows <- rep(targets$at_index, each = nq)
  index_name <- paste0(query_name, "_index")
  diagnostics <- metadata <- vector("list", n_targets)
  notices <- rep(NA_character_, n_targets)
  out <- NULL
  for (j in targets$at_index) {
    fit <- object$fits[[j]]
    if (is.null(fit)) next
    context <- paste0("Target at_index ", j, ": ")
    result <- tryCatch(withCallingHandlers(evaluate(fit), warning = function(w) {
      if (known_warning(conditionMessage(w))) {
        notices[j] <<- conditionMessage(w)
        invokeRestart("muffleWarning")
      }
      w$message <- paste0(context, conditionMessage(w))
      w$at_index <- j
      warning(w)
      invokeRestart("muffleWarning")
    }), error = function(e) {
      e$message <- paste0(context, conditionMessage(e))
      e$at_index <- j
      stop(e)
    })
    if (!is.data.frame(result) || !identical(result[[query_name]], as.numeric(query)) ||
        nrow(result) != nq || !identical(result[[index_name]], seq_len(nq)) ||
        (!is.null(out) && !identical(names(result), names(out)[-(1:2)]))) {
      stop(context, "invalid marginal ", label, " result.", call. = FALSE)
    }
    if (is.null(out)) {
      # Derive unavailable column types (including list columns) from the
      # first marginal result, even when the query is empty.
      out <- data.frame(at_index = targets$at_index[at_rows], at = targets$at[at_rows])
      missing_rows <- rep(NA_integer_, length(at_rows))
      for (column in names(result)) out[[column]] <- result[[column]][missing_rows]
      if ("regions" %in% names(out)) out$regions[] <- rep(list(integer()), length(at_rows))
      out[[index_name]] <- rep(seq_len(nq), times = n_targets)
      out[[query_name]] <- rep(as.numeric(query), times = n_targets)
      out$status <- targets$status[at_rows]
      out$converged <- targets$converged[at_rows]
      out$value_status <- rep("unavailable_fit", length(at_rows))
      attr(out, "definition") <- attr(result, "definition")
      attr(out, "conditioning") <- attr(result, "conditioning")
    }
    rows <- (j - 1L) * nq + seq_len(nq)
    for (column in names(result)) out[[column]][rows] <- result[[column]]
    diagnostics[j] <- list(attr(result, "diagnostics"))
    attrs <- attributes(result)
    metadata[[j]] <- attrs[!names(attrs) %in% c("names", "row.names", "class", "diagnostics")]
  }
  attr(out, paste0(query_name, "_names")) <- names(query)
  attr(out, "targets") <- targets
  attr(out, "diagnostics") <- diagnostics
  attr(out, "marginal_metadata") <- metadata
  attr(out, "time_origin") <- object$time_origin
  messages <- unique(notices[!is.na(notices)])
  if (length(messages)) {
    details <- vapply(messages, function(message) {
      positions <- targets$at_index[which(notices == message)]
      paste0("Target at_index ", paste(positions, collapse = ", "), ": ", message)
    }, character(1))
    warning("Conditional ", label, ": ", paste(details, collapse = "\n"), call. = FALSE)
  }
  .survic_functional(out, type)
}
