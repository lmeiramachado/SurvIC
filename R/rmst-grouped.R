rmst.survic_turnbull_grouped <- function(object, tau, type = "step", start = NULL, ...) {
  type <- match.arg(type, c("bounds", "step", "linear"))
  if (length(as.list(substitute(list(...)))[-1L]))
    stop("Unknown RMST arguments in `...`.", call. = FALSE)
  real <- function(z) (is.double(z) || is.integer(z)) && !is.object(z) && is.null(dim(z))
  if (!real(tau) || anyNA(tau) || any(!is.finite(tau)))
    stop("`tau` must be a finite plain numeric vector.", call. = FALSE)
  if (!is.null(start) && (!real(start) || length(start) != 1L || !is.finite(start)))
    stop("`start` must be NULL or a finite numeric scalar.", call. = FALSE)
  .rmst_group_check(object)
  ids <- object$groups$group_id; ng <- length(ids); nt <- length(tau)
  if (nt > .Machine$integer.max || (nt > 0 && ng > .Machine$integer.max / nt))
    stop("Grouped RMST output exceeds the supported integer row-index limit.", call. = FALSE)
  at <- rep(seq_len(ng), each = nt); n <- length(at)
  out <- data.frame(group_id = ids[at], tau_index = rep(seq_len(nt), times = ng),
    tau = rep(as.numeric(tau), times = ng), start = rep(NA_real_, n),
    lower = rep(NA_real_, n), upper = rep(NA_real_, n),
    lower_attainable = rep(NA, n), upper_attainable = rep(NA, n),
    identified = rep(NA, n), rmst = rep(NA_real_, n),
    status = object$groups$status[at], converged = object$groups$converged[at],
    value_status = rep("unavailable_fit", n))
  diagnostics <- metadata <- structure(vector("list", ng), names = ids)
  starts <- stats::setNames(rep(NA_real_, ng), ids)
  notices <- character()
  for (g in seq_len(ng)) {
    fit <- object$fits[[g]]; id <- ids[g]
    if (is.null(fit)) next
    result <- tryCatch(withCallingHandlers(
      rmst.survic_turnbull(fit, tau, type, start),
      warning = function(w) {
        message <- conditionMessage(w)
        if (.rmst_group_known_warning(message)) {
          notices <<- c(notices, paste0("Group ", id, ": ", message))
          invokeRestart("muffleWarning")
        }
        w$message <- paste0("Group ", id, ": ", message); w$group_id <- id
        warning(w); invokeRestart("muffleWarning")
      }), error = function(e) {
        e$message <- paste0("Group ", id, ": ", conditionMessage(e)); e$group_id <- id
        stop(e)
      })
    if (!is.data.frame(result) || !identical(names(result), names(out)[-1L]) ||
        nrow(result) != nt || !identical(result$tau, as.numeric(tau)) ||
        !identical(result$tau_index, seq_len(nt)))
      stop("Group ", id, ": invalid marginal RMST evaluation result.", call. = FALSE)
    rows <- (g - 1L) * nt + seq_len(nt)
    for (column in names(result)) out[[column]][rows] <- result[[column]]
    diagnostics[g] <- list(attr(result, "diagnostics"))
    attrs <- attributes(result)
    metadata[g] <- list(attrs[!names(attrs) %in% c("names", "row.names", "class", "diagnostics", "survic_converged")])
    starts[g] <- if (!is.null(start)) as.numeric(start) else
      if (!is.null(fit$time_origin)) as.numeric(fit$time_origin) else 0
    for (name in c("definition", "conditioning")) attr(out, name) <- attr(result, name)
  }
  attr(out, "type") <- type; attr(out, "tau_names") <- names(tau)
  attr(out, "groups") <- object$groups; attr(out, "group_levels") <- object$group_levels
  attr(out, "time_origin") <- object$time_origin
  attr(out, "diagnostics") <- diagnostics; attr(out, "marginal_metadata") <- metadata
  attr(out, "effective_start") <- starts
  if (length(notices)) warning("Grouped RMST: ", paste(notices, collapse = "\n"), call. = FALSE)
  .survic_functional(out)
}

# Reuse the grouped contract without imposing a common origin on RMST.
# Originals pass the marginal check before origin fields in a local view change.
.rmst_group_check <- function(object) {
  view <- object
  origin <- object$time_origin
  if (!is.null(origin) && (!(is.double(origin) || is.integer(origin)) ||
      is.object(origin) || !is.null(dim(origin)) || length(origin) != 1L || !is.finite(origin)))
    stop("Invalid grouped fit: `time_origin` must be NULL or a finite numeric scalar.", call. = FALSE)
  if (is.list(object$fits) && is.null(dim(object$fits))) {
    for (g in seq_along(object$fits)) {
      fit <- object$fits[[g]]
      if (is.null(fit)) next
      tryCatch(.turnbull_summary_check(fit), error = function(e)
        stop("Invalid grouped fit, group position ", g, ": ", conditionMessage(e), call. = FALSE))
      view$fits[[g]]["time_origin"] <- list(NULL)
      attr(view$fits[[g]]$data, "time_origin") <- NULL
    }
  }
  # Do not repair missing fields: the existing checker must still reject them.
  if ("time_origin" %in% names(view)) view["time_origin"] <- list(NULL)
  .turnbull_group_check(view)
}

.rmst_group_known_warning <- function(message) {
  parts <- c(
    "Positive-mass support permits failures before start: interpreting the result as window_area, without conditioning or refitting.",
    "RMST convergence has not been confirmed; supplied masses are retained.",
    "Numerically unresolved RMST components; see diagnostics$numerical_issues.")
  any(vapply(1:7, function(mask) identical(message,
    paste(parts[as.logical(intToBits(mask)[1:3])], collapse = " ")), logical(1)))
}
