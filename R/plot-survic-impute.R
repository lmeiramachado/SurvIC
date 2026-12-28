plot.survic_impute <- function(x, rows = NULL, xlim = NULL, xlab = "Time",
                               ylab = "Observation ID", main = NULL, legend = TRUE, ...) {
  .turnbull_summary_dots(...)
  n <- nrow(x$outcomes)
  if (is.null(rows)) rows <- seq_len(min(n, 30L))
  if (is.logical(rows) && is.null(dim(rows)) && length(rows) == n && !anyNA(rows)) rows <- which(rows)
  if (!is.numeric(rows) || is.complex(rows) || !is.null(dim(rows)) || !length(rows) ||
      any(!is.finite(rows) | rows < 1 | rows > n | rows != trunc(rows)) || anyDuplicated(rows)) {
    stop("Supply unique row positions or a logical selector of length n selecting at least one row.",
         call. = FALSE)
  }
  if (!is.logical(legend) || length(legend) != 1L || is.na(legend)) {
    stop("legend must be TRUE or FALSE.", call. = FALSE)
  }
  out <- x$outcomes[rows, , drop = FALSE]
  if (is.null(xlim)) {
    xlim <- .survic_imputation_plot_window(out, x$time_origin)
  }
  if (!is.numeric(xlim) || is.complex(xlim) || !is.null(dim(xlim)) ||
      length(xlim) != 2L || any(!is.finite(xlim)) || xlim[1L] >= xlim[2L]) {
    stop("xlim must be finite and increasing.", call. = FALSE)
  }
  scale <- function(t) .turnbull_plot_fraction(t, xlim)
  visible <- function(t) is.finite(t) & t >= xlim[1L] & t <= xlim[2L]
  exact <- out$censoring %in% "exact"
  right <- out$status %in% 0L
  bounds <- out$diagnosis == "conditional_bounds"
  interval <- out$censoring %in% c("left", "interval")
  failed <- interval & !out$imputed & !bounds
  legend <- legend && any(!is.na(out$censoring))
  graphics::plot.new()
  graphics::plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
  interval_col <- "grey55"
  time_col <- "#187866"
  bounds_col <- "#5946B2"
  failed_col <- "#A33A22"
  plot_height <- 1
  if (legend) {
    show <- c(any(interval), any(exact), any(right), any(out$imputed), any(bounds), any(failed))
    labels <- c("Observed interval", "Exact event", "Right censoring", "Imputed time",
                "Identification bounds", "Unavailable (at endpoint)")
    key <- list(x = "topright", legend = labels[show],
                col = c(interval_col, "black", interval_col, time_col, bounds_col, failed_col)[show],
                pch = c(NA, 15L, 1L, 16L, NA, 4L)[show],
                bty = "n", cex = .75)
    if (any(show[c(1L, 3L, 5L)])) key$lty <- c(1L, 0L, 1L, 0L, 1L, 0L)[show]
    plot_height <- max(.5, 1 - do.call(graphics::legend, c(key, list(plot = FALSE)))$rect$h)
  }
  spacing <- plot_height / (nrow(out) + 1)
  y <- rev(seq_len(nrow(out))) * spacing
  ticks <- .turnbull_plot_ticks(xlim)
  graphics::axis(1L, at = ticks$positions, labels = ticks$labels)
  graphics::axis(2L, at = y, labels = out$id, las = 1L, cex.axis = .75)
  graphics::box()
  graphics::title(main = main, xlab = xlab, ylab = ylab)
  segments <- function(l, r, yy, col, width) {
    use <- !is.na(l) & !is.na(r) & r >= xlim[1L] & l <= xlim[2L]
    graphics::segments(scale(pmax(l[use], xlim[1L])), yy[use],
                       scale(pmin(r[use], xlim[2L])), yy[use], col = col, lwd = width)
    left <- use & l == -Inf
    right <- use & r == Inf
    # Arrows denote observation sets that continue beyond the plot.
    # Use the visible segment length when it ends close to the window edge.
    arrow <- left & r > xlim[1L]
    if (any(arrow)) graphics::arrows(pmin(.045, scale(pmin(r[arrow], xlim[2L]))), yy[arrow],
                                     0, yy[arrow], length = .07, col = col, lwd = width)
    arrow <- right & l < xlim[2L]
    if (any(arrow)) graphics::arrows(pmax(.955, scale(pmax(l[arrow], xlim[1L]))), yy[arrow],
                                     1, yy[arrow], length = .07, col = col, lwd = width)
  }
  point <- function(t, use, pch, col, at = y) {
    shown <- use & visible(t)
    if (any(shown)) graphics::points(scale(t[shown]), at[shown], pch = pch, col = col, xpd = TRUE)
  }
  segments(out$left[!exact], out$right[!exact], y[!exact], interval_col, 1)
  point(out$left, !exact, 1L, interval_col)
  point(out$right, !exact, 16L, interval_col)
  point(out$time, exact, 15L, "black")
  point(out$time, out$imputed, 16L, time_col)
  point(out$right, failed, 4L, failed_col)
  if (any(bounds)) {
    yy <- y - .20 * spacing
    segments(out$conditional_lower[bounds], out$conditional_upper[bounds], yy[bounds], bounds_col, 2)
    for (side in c("lower", "upper")) {
      endpoint <- out[[paste0("conditional_", side)]]
      attained <- out[[paste0(side, "_attained")]]
      point(endpoint, bounds & attained %in% TRUE, 16L, bounds_col, yy)
      point(endpoint, bounds & attained %in% FALSE, 1L, bounds_col, yy)
      point(endpoint, bounds & is.na(attained), 3L, bounds_col, yy)
    }
  }
  if (legend) do.call(graphics::legend, key)
  invisible(out)
}

.survic_imputation_plot_window <- function(out, origin) {
  if (!any(out$left %in% -Inf)) origin <- NULL
  .turnbull_plot_window(c(out$left, out$right, out$time,
                          out$conditional_lower, out$conditional_upper, origin))
}
