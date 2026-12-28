plot.survic_ph <- function(x, newdata, type = c("step", "linear", "bounds"),
                           xlim = NULL, ylim = c(0, 1.05), xlab = "Time",
                           ylab = "Survival probability", main = NULL,
                           col = NULL, lwd = 1, ..., legend = TRUE) {
  type <- match.arg(type)
  if (!is.data.frame(newdata) || !nrow(newdata)) {
    stop("Supply at least one profile in newdata.", call. = FALSE)
  }
  dots <- list(...)
  allowed <- c("axes", "frame.plot", "cex.axis", "cex.lab", "cex.main",
               "font.axis", "font.lab", "font.main", "las", "bty", "sub")
  if (length(dots) && (is.null(names(dots)) || anyDuplicated(names(dots)) ||
                       !all(names(dots) %in% allowed))) {
    stop("Unsupported or duplicated graphical argument.", call. = FALSE)
  }
  increasing <- function(lim) is.numeric(lim) && !is.complex(lim) && is.null(dim(lim)) &&
    length(lim) == 2L && all(is.finite(lim)) && lim[1L] < lim[2L]
  if (!is.logical(legend) || length(legend) != 1L || is.na(legend)) {
    stop("legend must be TRUE or FALSE.", call. = FALSE)
  }
  for (name in intersect(names(dots), c("axes", "frame.plot"))) {
    val <- dots[[name]]
    if (!is.logical(val) || length(val) != 1L || is.na(val))
      stop(name, " must be TRUE or FALSE.", call. = FALSE)
  }
  if (is.null(xlim)) xlim <- .turnbull_plot_window(c(x$time_origin, x$baseline$time), x$time_origin)
  if (!increasing(xlim) || !increasing(ylim)) stop("Plot limits must be finite and increasing.", call. = FALSE)
  profiles <- nrow(newdata)
  if (is.null(col)) col <- seq_len(profiles)
  if (!length(col) %in% c(1L, profiles) || anyNA(col) ||
      !length(lwd) %in% c(1L, profiles) || !is.numeric(lwd) || is.complex(lwd) ||
      any(!is.finite(lwd) | lwd <= 0)) stop("Supply one col and lwd per profile or a common value.", call. = FALSE)
  grDevices::col2rgb(col)
  col <- rep_len(col, profiles)
  lwd <- rep_len(lwd, profiles)

  anchors <- c(x$baseline$time, x$time_origin)
  knots <- sort(unique(c(xlim, anchors[anchors >= xlim[1L] & anchors <= xlim[2L]])))
  left <- knots[-length(knots)]
  right <- knots[-1L]
  fractions <- if (type == "linear") seq(0, 1, length.out = 17L) else 0.5
  grid <- lapply(seq_along(left), function(i) {
    # Convex combinations also work when right - left is infinite.
    points <- (1 - fractions) * left[i] + fractions * right[i]
    points[fractions == 0] <- left[i]
    points[fractions == 1] <- right[i]
    unique(points[is.finite(points)])
  })
  mid <- left / 2 + right / 2
  times <- sort(unique(c(knots, mid, unlist(grid, use.names = FALSE))))
  midpoint <- match(mid, times)
  grid <- lapply(grid, match, table = times)
  endpoints <- match(knots, times)
  prediction <- predict.survic_ph(x, newdata, times, type)
  fields <- if (type == "bounds") c("lower", "upper") else "survival"
  tx <- function(z) .turnbull_plot_fraction(z, xlim)
  ty <- function(z) .turnbull_plot_fraction(z, ylim)
  .turnbull_plot_frame(xlim, ylim, dots, main, xlab, ylab, sub = dots$sub)
  visible <- FALSE
  for (j in seq_len(profiles)) {
    rows <- (j - 1L) * length(times) + seq_along(times)
    for (k in seq_along(fields)) {
      values <- prediction[[fields[k]]][rows]
      use <- is.finite(values[midpoint]) & mid > left & mid < right
      if (type == "linear") {
        for (i in which(use)) {
          ids <- grid[[i]]
          y <- values[ids]
          if (!is.null(x$time_origin) && right[i] == x$time_origin) {
            # The known pre-origin curve is one up to its left-hand limit.
            y[length(y)] <- values[midpoint[i]]
          }
          graphics::lines(tx(times[ids]), ty(y), col = col[j], lwd = lwd[j])
          visible <- visible || any(is.finite(y) & y >= ylim[1L] & y <= ylim[2L]) ||
            any(pmax(y[-1L], y[-length(y)]) >= ylim[1L] &
                pmin(y[-1L], y[-length(y)]) <= ylim[2L], na.rm = TRUE)
        }
      } else if (any(use)) {
        height <- values[midpoint[use]]
        graphics::segments(tx(left[use]), ty(height), tx(right[use]), ty(height),
                           col = col[j], lwd = lwd[j], lty = k)
        visible <- visible || any(height >= ylim[1L] & height <= ylim[2L])
      }
      # Actual values at knots remain visible when adjacent intervals have gaps.
      graphics::points(tx(knots), ty(values[endpoints]), pch = 16L, cex = 0.55, col = col[j])
      values <- values[endpoints]
      visible <- visible || any(values >= ylim[1L] & values <= ylim[2L], na.rm = TRUE)
    }
  }
  if (!visible) graphics::text(0.5, 0.5, "No survival estimates are visible in this window")
  if (legend && visible) {
    labels <- row.names(newdata)
    if (type == "bounds") {
      labels <- paste(rep(labels, each = 2L), rep(c("lower", "upper"), profiles))
    }
    graphics::legend("topright", legend = labels, col = rep(col, each = length(fields)),
                     lty = rep(seq_along(fields), times = profiles),
                     lwd = rep(lwd, each = length(fields)),
                     title = if (type == "bounds") "Identification bounds" else NULL, bty = "n")
  }
  invisible(prediction)
}
