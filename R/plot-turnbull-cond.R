plot.survic_turnbull_cond <- function(x, type = c("step", "linear", "bounds"),
                                      xlim = NULL, ylim = c(0, 1.05),
                                      xlab = "Time", ylab = "Survival probability",
                                      main = NULL, col = NULL, lty = NULL, lwd = 1,
                                      legend = "topright", legend_cex = .8, ...,
                                      sub = NULL, show_points = FALSE,
                                        shade = FALSE, add = FALSE) {
  type <- match.arg(type)
  window <- .turnbull_plot_layers(type, shade, add, xlim, if (missing(ylim)) NULL else ylim)
  if (add) {
    xlim <- window$xlim
    ylim <- window$ylim
  }
  info <- .turnbull_cond_summary_data(x, keep_summaries = FALSE)
  targets <- info$diagnostics
  if (!.turnbull_cond_numeric(targets$at) || length(targets$at) != nrow(targets)) {
    stop("Invalid conditional Turnbull fit: malformed target values.", call. = FALSE)
  }
  label <- if (is.null(info$covariate)) "at" else encodeString(info$covariate)
  labels <- paste0(label, " = ", .survic_functional_exact_labels(targets$at))
  result <- .turnbull_plot_overlay(x$fits, targets$at_index, targets$n_active > 0,
    targets$converged, x$time_origin, labels, type, xlim, ylim, xlab, ylab, main,
    col, lty, lwd, legend, legend_cex, as.list(substitute(list(...)))[-1L],
    function() list(...), sub, show_points, .turnbull_plot_engine, at = targets$at,
    shade = shade, add = add)
  invisible(c(result[1:3], list(targets = targets), result[-(1:3)]))
}

# Group identical rendered repetitions while retaining every requested index.
.turnbull_cond_plot_keys <- function(at, available, plots, col, lty, lwd, labels, styles) {
  positions <- seq_along(at)
  by_value <- split(positions, match(at, unique(at)))
  representative <- positions
  for (same in by_value[lengths(by_value) > 1L]) {
    known <- same[1L]
    for (j in same[-1L]) {
      candidates <- known[available[known] == available[j]]
      matches <- vapply(candidates, function(k) {
        !available[j] || (identical(unname(col[j]), unname(col[k])) &&
          identical(unname(lty[j, ]), unname(lty[k, ])) &&
          identical(unname(lwd[j]), unname(lwd[k])) && identical(plots[[j]], plots[[k]]))
      }, logical(1))
      if (any(matches)) representative[j] <- candidates[which(matches)[1L]]
      else known <- c(known, j)
    }
  }
  shown <- positions[representative == positions]
  members <- split(positions, factor(representative, levels = shown))
  repeated <- duplicated(at) | duplicated(at, fromLast = TRUE)
  nc <- ncol(lty)
  draw <- shown[available[shown]]
  common_pair <- nc == 2L && all(lty[draw, 1L] == lty[draw[1L], 1L]) &&
    all(lty[draw, 2L] == lty[draw[1L], 2L])
  bound_labels <- c("Lower identification limit", "Upper identification limit")
  entries <- lapply(seq_along(shown), function(i) {
    j <- shown[i]
    label <- labels[j]
    if (repeated[j]) {
      label <- paste0(label, " [at_index ", paste(members[[i]], collapse = ", "), "]")
    }
    keys <- styles[(j - 1L) * nc + seq_len(nc), , drop = FALSE]
    if (!available[j]) {
      keys <- keys[1L, , drop = FALSE]
      keys$curve <- NA_character_
      keys$lty <- 0L
      label <- paste0(label, " [unavailable: zero weights]")
    } else if (common_pair) {
      keys <- keys[1L, , drop = FALSE]
      keys$curve <- NA_character_
      keys$lty <- 1L  # A colour key; the bound styles are described separately.
    } else if (nc == 2L) {
      label <- paste(label, bound_labels, sep = " - ")
    }
    keys$label <- label
    keys$at_indices <- I(rep(list(members[[i]]), nrow(keys)))
    keys
  })
  table <- do.call(rbind, entries)
  if (common_pair) {
    guide <- data.frame(at_index = NA_integer_, at = NA_real_, curve = c("lower", "upper"),
      col = if (is.numeric(col)) 1L else "black", lty = unname(lty[draw[1L], ]), lwd = 1,
      label = bound_labels)
    guide$at_indices <- I(rep(list(integer()), 2L))
    table <- rbind(table, guide)
  }
  rownames(table) <- NULL
  list(table = table, draw = draw)
}
