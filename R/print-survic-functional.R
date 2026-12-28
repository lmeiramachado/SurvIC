# The result retains base data-frame behavior and all existing metadata.
.survic_functional <- function(x, type = NULL, converged = NULL) {
  if (!is.null(type)) attr(x, "type") <- type
  if (identical(converged, FALSE) && (!"converged" %in% names(x) || !nrow(x)))
    attr(x, "survic_converged") <- FALSE
  class(x) <- c("survic_functional", "data.frame")
  x
}

# A transformed table has its columns and row names, but no longer describes
# one complete evaluation with the original query and group metadata.
.survic_plain_table <- function(x) {
  attrs <- attributes(x)
  attributes(x) <- attrs[c("names", "row.names")]
  class(x) <- "data.frame"
  x
}

`[.survic_functional` <- function(x, i, j, drop) {
  one_index <- (nargs() - !missing(drop)) < 3L
  original <- x
  # Delegate on a plain table. Base drop = TRUE can otherwise copy table
  # attributes onto a one-row list as well as onto data frames.
  x <- .survic_plain_table(x)
  out <- NextMethod("[")
  if (!is.data.frame(out)) return(out)
  # Preserve metadata only for a selection of every original row and column,
  # exactly once and in order. Index positions, not values or row names alone,
  # distinguish repetitions of otherwise identical observations.
  rows <- seq_len(nrow(x))
  if (!one_index && !missing(i)) {
    index <- if (is.character(i)) pmatch(i, row.names(x), duplicates.ok = TRUE) else i
    if (!identical(rows[index], rows)) return(out)
  }
  columns <- stats::setNames(seq_along(x), names(x))
  selected <- if (one_index && !missing(i)) columns[i] else
    if (!one_index && !missing(j)) columns[j] else columns
  if (!identical(selected, columns) || !identical(dim(out), dim(x)))
    return(out)
  attributes(out) <- attributes(original)
  out
}

rbind.survic_functional <- function(..., deparse.level = 1) {
  .survic_plain_table(base::rbind.data.frame(..., deparse.level = deparse.level))
}

print.survic_functional <- function(x, ..., digits = 5L, details = FALSE,
                                    row.names = FALSE, right = TRUE) {
  .turnbull_print_args(digits, details = details)
  plain <- as.data.frame(x)
  type <- attr(x, "type", exact = TRUE)
  kind <- if ("time" %in% names(plain)) "survival" else
    if ("prob" %in% names(plain)) "quantile" else
    if ("tau" %in% names(plain)) "rmst" else NULL
  if (details || is.null(kind) || is.null(type)) {
    print(.survic_display_table(plain, digits, list(c("lower", "upper"))), ...,
          row.names = row.names, right = right)
    return(invisible(x))
  }
  bounds <- identical(type, "bounds")
  query <- switch(kind, survival = "time", quantile = "prob", rmst = "tau")
  limits <- c("lower", "upper")
  columns <- if (identical(kind, "survival")) {
    c(query, if (bounds) limits else "survival")
  } else c(query, if (bounds) limits else kind, "identified")
  if (!all(columns %in% names(plain))) {
    print(plain, ..., row.names = row.names, right = right)
    return(invisible(x))
  }

  labels <- switch(kind, survival = "Survival", quantile = "Quantiles", rmst = "RMST")
  cat(labels, " (", type, ")\n", sep = "")
  view <- plain[columns]
  view[[query]] <- .survic_distinct(plain[[query]], digits)
  if (identical(kind, "rmst") && "start" %in% names(plain) &&
      any(plain$start != 0, na.rm = TRUE)) {
    view$start <- .survic_distinct(plain$start, digits)
    view <- view[c("tau", "start", setdiff(columns, "tau"))]
  }
  if (bounds) view[limits] <- .survic_bound_display(plain$lower, plain$upper, digits)
  else view[[kind]] <- .survic_functional_decimal(plain[[kind]], digits)
  if ("identified" %in% columns) {
    view$identified <- ifelse(is.na(plain$identified), NA_character_,
                             ifelse(plain$identified, "point", "partial"))
  }

  targets <- attr(x, "targets", exact = TRUE)
  conditional <- !is.null(targets) &&
    all(c("at_index", "at") %in% names(plain))
  if (conditional) {
    view <- data.frame(at_index = plain$at_index, at = .survic_distinct(plain$at, digits),
                       view, row.names = row.names(plain))
  }
  groups <- attr(x, "groups", exact = TRUE)
  group_labels <- if (!is.null(groups)) .turnbull_summary_group_labels(groups)
  if ("group_id" %in% names(plain)) {
    group <- plain$group_id
    if (!is.null(groups)) {
      at <- match(group, groups$group_id)
      group[!is.na(at)] <- group_labels[at[!is.na(at)]]
    }
    view <- data.frame(group = group, view, row.names = row.names(plain))
  }
  state <- plain$value_status
  if (is.null(state)) {
    state <- rep("defined", nrow(x))
    if (identical(kind, "survival") && !bounds)
      state[is.na(plain$survival)] <- "undefined_representation"
  }
  note <- rep("", nrow(x))
  note[state %in% "undefined_representation"] <- "undefined representation"
  note[state %in% "numerical_unresolved"] <- "numerically unresolved"
  note[state %in% "unavailable_fit"] <- "fit unavailable"
  numerical <- .survic_functional_numerical(x, kind)
  extra <- numerical & !state %in% "numerical_unresolved"
  if (any(extra)) note[extra] <- ifelse(nzchar(note[extra]),
    paste(note[extra], "unresolved numerical component", sep = "; "),
    "unresolved numerical component")
  if (any(nzchar(note))) view$note <- note
  print(view, ..., row.names = row.names, right = right)

  if (conditional) {
    if (nrow(plain)) targets <- plain
    affected <- unique(targets$at_index[targets$converged %in% FALSE])
    if (length(affected)) {
      cat("Note: convergence has not been confirmed for targets at_index ",
          paste(affected, collapse = ", "), ".\n", sep = "")
    }
  } else if (identical(attr(x, "survic_converged", exact = TRUE), FALSE) ||
      (!"group_id" %in% names(x) && any(plain$converged %in% FALSE))) {
    cat("Note: convergence has not been confirmed.\n")
  } else if (!is.null(groups)) {
    affected <- if (nrow(x) && "group_id" %in% names(x)) {
      match(unique(plain$group_id[plain$converged %in% FALSE]), groups$group_id)
    } else if (!nrow(x)) which(groups$converged %in% FALSE) else integer()
    if (length(affected))
      cat("Note: convergence has not been confirmed for ", paste(group_labels[affected], collapse = ", "), ".\n", sep = "")
  }
  if (bounds) cat("Identification limits are conditional on the fitted regions and masses.\n")
  else cat("Conventional values. Use type = \"bounds\" for identification limits.\n")
  meta <- attr(x, "marginal_metadata", exact = TRUE)
  if (identical(attr(x, "interpretation", exact = TRUE), "window_area") ||
      any(vapply(meta, function(z) identical(z$interpretation, "window_area"), logical(1)))) {
    cat("Note: support before start is possible; affected values are survival window areas.\n")
  }
  invisible(x)
}

.survic_functional_exact_labels <- function(values) {
  labels <- as.character(values)
  if (anyDuplicated(labels[!duplicated(values)]))
    labels <- trimws(formatC(values, digits = 17L, format = "g"))
  labels[is.na(values)] <- NA_character_
  labels
}

.survic_functional_decimal <- function(values, digits) {
  .survic_number(values, digits)
}

# Some diagnostics concern one component while the conventional value is
# defined. Match original query indices within their own groups.
.survic_functional_numerical <- function(x, kind) {
  result <- rep(FALSE, nrow(x))
  index <- switch(kind, quantile = "prob_index", rmst = "tau_index")
  if (is.null(index) || !index %in% names(x)) return(result)
  d <- attr(x, "diagnostics", exact = TRUE)
  marked <- function(rows, info) {
    x[[index]][rows] %in% info$numerical_issues[[index]]
  }
  if ("at_index" %in% names(x) && !is.null(attr(x, "targets", exact = TRUE))) {
    for (j in unique(x$at_index)) {
      rows <- which(x$at_index == j)
      result[rows] <- marked(rows, d[[j]])
    }
    return(result)
  }
  if (!"group_id" %in% names(x)) return(marked(seq_len(nrow(x)), d))
  for (id in intersect(unique(x$group_id), names(d))) {
    rows <- which(x$group_id == id)
    result[rows] <- marked(rows, d[[id]])
  }
  result
}
