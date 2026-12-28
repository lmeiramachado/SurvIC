plot.survic_parametric <- function(x, newdata = NULL,
                                   type = c("survival", "distribution", "hazard"),
                                   xlim = NULL, ylim = NULL, xlab = "Time", ylab = NULL,
                                   main = NULL, col = NULL, lty = 1, lwd = 1, ...,
                                   legend = TRUE) {
  type <- match.arg(type)
  if (is.null(newdata)) {
    if (ncol(x$problem$z)) stop("Supply profiles in newdata.", call. = FALSE)
    newdata <- data.frame(row.names = "Baseline")
  }
  dots <- list(...)
  allowed <- c("axes", "frame.plot", "cex.axis", "cex.lab", "cex.main",
               "font.axis", "font.lab", "font.main", "las", "bty", "sub")
  if (length(dots) && (is.null(names(dots)) || anyDuplicated(names(dots)) ||
                      !all(names(dots) %in% allowed))) {
    stop("Unsupported or duplicated graphical argument.", call. = FALSE)
  }
  for (name in c("legend", intersect(names(dots), c("axes", "frame.plot")))) {
    value <- if (name == "legend") legend else dots[[name]]
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
      stop(name, " must be TRUE or FALSE.", call. = FALSE)
    }
  }
  increasing <- function(lim) is.numeric(lim) && !is.complex(lim) && is.null(dim(lim)) &&
    length(lim) == 2L && all(is.finite(lim)) && lim[1L] < lim[2L]
  if (is.null(xlim)) xlim <- .turnbull_plot_window(c(x$origin, x$times), x$origin)
  if (!increasing(xlim)) stop("xlim must be finite and increasing.", call. = FALSE)
  fraction <- seq(0, 1, length.out = 201L)
  times <- (1 - fraction) * xlim[1L] + fraction * xlim[2L]
  anchors <- c(x$origin, x$times)
  times <- sort(unique(c(times, anchors[anchors >= xlim[1L] & anchors <= xlim[2L]])))
  prediction <- predict.survic_parametric(x, newdata, times, type)
  profiles <- nrow(newdata)
  if (is.null(col)) col <- seq_len(profiles)
  if (!length(col) %in% c(1L, profiles) || anyNA(col) ||
      !length(lty) %in% c(1L, profiles) || anyNA(lty) ||
      !length(lwd) %in% c(1L, profiles) || !is.numeric(lwd) || is.complex(lwd) ||
      any(!is.finite(lwd) | lwd <= 0)) {
    stop("Supply valid col, lty and lwd values, one per profile or a common value.", call. = FALSE)
  }
  grDevices::col2rgb(col)
  col <- rep_len(col, profiles)
  lty <- rep_len(lty, profiles)
  lwd <- rep_len(lwd, profiles)
  if (is.null(ylim)) {
    height <- if (type == "hazard") max(c(0, prediction[[type]][is.finite(prediction[[type]])])) else 1
    ylim <- c(0, if (height == 0) 1 else min(1.05 * height, .Machine$double.xmax))
  }
  if (!increasing(ylim)) stop("ylim must be finite and increasing.", call. = FALSE)
  if (is.null(ylab)) {
    ylab <- switch(type, survival = "Survival probability",
                   distribution = "Cumulative probability", hazard = "Hazard")
  }
  .turnbull_plot_frame(xlim, ylim, dots, main, xlab, ylab, sub = dots$sub)
  xt <- .turnbull_plot_fraction(times, xlim)
  visible <- FALSE
  for (j in seq_len(profiles)) {
    rows <- (j - 1L) * length(times) + seq_along(times)
    values <- prediction[[type]][rows]
    values[!is.finite(values)] <- NA_real_
    # A finite jump in the hazard at the origin must not become a ramp
    # connecting the curve to the pre-origin region.
    sections <- if (type == "hazard") list(which(times < x$origin), which(times >= x$origin)) else
      list(seq_along(times))
    for (use in sections) {
      if (length(use) < 2L) next
      y <- values[use]
      graphics::lines(xt[use], .turnbull_plot_fraction(y, ylim),
                      col = col[j], lty = lty[j], lwd = lwd[j])
      next_y <- y[-1L]
      prev_y <- y[-length(y)]
      visible <- visible || any(pmax(prev_y, next_y) >= ylim[1L] &
                                pmin(prev_y, next_y) <= ylim[2L], na.rm = TRUE)
    }
  }
  if (!visible) graphics::text(0.5, 0.5, "No estimates are visible in this window")
  if (legend && visible && profiles > 1L) {
    graphics::legend("topright", legend = row.names(newdata), col = col, lty = lty, lwd = lwd, bty = "n")
  }
  invisible(prediction)
}
