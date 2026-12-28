plot.survic_turnbull_grouped <- function(x, type = c("step", "linear", "bounds"),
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
  .turnbull_group_check(x)
  groups <- x$groups
  ids <- groups$group_id
  ng <- length(ids)
  labels <- vapply(seq_len(ng), function(g) {
    cats <- groups$categories[[g]]
    values <- vapply(cats, function(z) encodeString(as.character(z), quote = '"'), character(1))
    if (length(cats) == 1L) as.character(cats[[1L]]) else
      paste(paste0(encodeString(names(cats), quote = '"'), "=", values), collapse = "; ")
  }, character(1))
  # Escaped category tuples are unambiguous; retain IDs only as a fallback.
  if (anyDuplicated(labels)) labels <- paste0(labels, " [", ids, "]")
  result <- .turnbull_plot_overlay(x$fits, ids, groups$n_active > 0, groups$converged,
    x$time_origin, labels, type, xlim, ylim, xlab, ylab, main, col, lty, lwd,
    legend, legend_cex, as.list(substitute(list(...)))[-1L], function() list(...),
    sub, show_points, .turnbull_plot_engine,
    nonconverged = x$diagnostics$nonconverged_groups, shade = shade, add = add)
  invisible(c(result[1:3], list(groups = groups, group_levels = x$group_levels), result[-(1:3)]))
}
