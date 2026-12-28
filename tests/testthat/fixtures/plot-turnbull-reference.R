#' Plot a fitted Turnbull survival representation
#'
#' @param x A `survic_turnbull` fit from [turnbull()].
#' @param type Representation: `"step"` (default), `"linear"`, or `"bounds"`.
#' @param xlim Finite increasing time limits, or NULL for an automatic window.
#' @param ylim Finite increasing probability limits; defaults to `c(0, 1)`.
#' @param xlab,ylab Axis labels.
#' @param main Optional plot title.
#' @param col,lty,lwd Curve colour, line type and positive line width. For bounds,
#'   one value applies to both curves, or two values specify lower and upper.
#'   NULL `lty` selects continuous/ dashed lines for lower/upper bounds.
#' @param ... Named graphical options: `axes`, `frame.plot`, `cex.axis`,
#'   `cex.lab`, `cex.main`, `font.axis`, `font.lab`, `font.main`, `las`, `bty`.
#'   Other arguments, including logarithmic scales, are rejected.
#' @return Invisibly, an unclassed list with `type`, `xlim`, `ylim`,
#'   `evaluations`, `segments`, `points`, `undefined_intervals`, and `converged`.
#'   Evaluations are returned unchanged from [surv_at()]. Segment endpoints
#'   describe one-sided limits; points distinguish included values from excluded
#'   limits using a logical `closed` column. Omitted intervals have a `reason`.
#' @details
#' All survival evaluations use [surv_at()], with convention `P(T > t)`.
#' Step and linear curves are conventional representatives, not uniquely
#' identified survival curves. Bounds are pointwise conditional on the supplied
#' regions and masses, not confidence intervals or bounds over every NPMLE.
#' Bounds are drawn separately without fill. Open circles denote excluded limits;
#' filled circles denote actual endpoint values. No vertical jump connectors or
#' segments across undefined intervals are drawn. Zero masses cause no gaps.
#'
#' Finite endpoints partition the plotting window. Constant pieces use interior
#' evaluations; affine pieces use endpoint evaluations, or interior evaluations
#' extrapolated to a one-sided limit at a point-mass jump. No mass calculation is
#' duplicated. Unresolvable floating-point cells are omitted with a warning.
#' A linear change of drawing coordinates avoids overflowing the graphics device;
#' axes and returned coordinates retain original time units. An automatic window
#' is graphical only and does not replace infinite support endpoints.
#' Non-converged fits are plotted with one convergence warning and a visible note.
#' No masses or probabilities are normalized, clipped or rounded in the result.
#' @examples
#' fit <- turnbull(c(1, 4), c(3, 7))
#' plot(fit)
#' plot(fit, type = "linear")
#' plot(fit, type = "bounds")
#' @export
plot.survic_turnbull <- function(x, type = c("step", "linear", "bounds"),
                                xlim = NULL, ylim = c(0, 1),
                                xlab = "Time", ylab = "Survival probability",
                                main = NULL, col = "black", lty = NULL,
                                lwd = 1, ...) {
  type <- match.arg(type)
  fail <- function(s) stop(s, call. = FALSE)
  real <- function(z) (is.double(z) || is.integer(z)) && !is.object(z) && is.null(dim(z))
  limits <- function(z, name) {
    if (!real(z) || length(z) != 2L || any(!is.finite(z)) || z[1L] >= z[2L])
      fail(paste0("`", name, "` must contain two finite, strictly increasing numbers."))
  }
  # Delegate statistical/structural validation without duplicating its rules.
  # Defer the warning until all arguments and geometry have been checked.
  fit_warning <- NULL
  withCallingHandlers(surv_at(x, numeric(0), type), warning = function(w) {
    fit_warning <<- w
    invokeRestart("muffleWarning")
  })
  dots_expr <- as.list(substitute(list(...)))[-1L]
  allowed <- c("axes", "frame.plot", "cex.axis", "cex.lab", "cex.main",
               "font.axis", "font.lab", "font.main", "las", "bty")
  nm <- names(dots_expr)
  if (length(dots_expr) && (is.null(nm) || any(!nzchar(nm)) ||
      anyDuplicated(nm) || any(!nm %in% allowed)))
    fail(paste0("Unsupported or duplicated graphical arguments in `...`: ",
                paste(if (is.null(nm)) "<unnamed>" else nm, collapse = ", "), "."))
  dots <- list(...)
  for (n in intersect(names(dots), c("axes", "frame.plot"))) {
    z <- dots[[n]]
    if (!is.logical(z) || length(z) != 1L || is.na(z) || !is.null(dim(z)))
      fail(paste0("`", n, "` must be TRUE or FALSE."))
  }
  for (n in intersect(names(dots), c("cex.axis", "cex.lab", "cex.main",
                                    "font.axis", "font.lab", "font.main", "las"))) {
    z <- dots[[n]]
    valid <- real(z) && length(z) == 1L && is.finite(z)
    if (startsWith(n, "cex")) valid <- valid && z > 0
    else valid <- valid && z == floor(z) && z %in% (if (n == "las") 0:3 else 1:5)
    if (!valid) fail(paste0("Invalid graphical argument `", n, "`."))
  }
  if (!is.null(dots$bty) && (!is.character(dots$bty) || length(dots$bty) != 1L ||
      !dots$bty %in% c("o", "l", "7", "c", "u", "]", "n"))) fail("Invalid `bty`.")
  for (n in c("xlab", "ylab", "main")) {
    z <- get(n)
    if (!is.null(z) && !(is.character(z) && length(z) == 1L && !is.na(z)))
      fail(paste0("`", n, "` must be NULL or a character scalar."))
  }
  curves <- if (type == "bounds") c("lower", "upper") else "survival"
  nc <- length(curves)
  if (!is.null(dim(col)) || is.object(col) || !length(col) %in% c(1L, nc) ||
      anyNA(col) || !(is.character(col) || real(col))) fail("Invalid `col`.")
  tryCatch(grDevices::col2rgb(col), error = function(e) fail("Invalid `col`."))
  if (is.null(lty)) lty <- seq_len(nc)
  if (!is.null(dim(lty)) || is.object(lty) || !length(lty) %in% c(1L, nc) || anyNA(lty) ||
      !(is.character(lty) && all(lty %in% c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")) ||
        real(lty) && all(is.finite(lty) & lty %in% 1:6))) fail("Invalid `lty`: use line types 1:6 or their names.")
  if (!real(lwd) || !length(lwd) %in% c(1L, nc) || any(!is.finite(lwd) | lwd <= 0))
    fail("`lwd` must contain positive finite line widths.")
  col <- rep(col, length.out = nc); lty <- rep(lty, length.out = nc)
  lwd <- rep(lwd, length.out = nc)
  limits(ylim, "ylim")
  tab <- x$regions[x$mass > 0, , drop = FALSE]
  if (is.null(xlim)) {
    ends <- c(tab$left, tab$right, x$time_origin)
    ends <- ends[is.finite(ends)]
    if (!length(ends)) fail("No finite time anchors; supply explicit `xlim`.")
    r <- range(ends)
    padding <- if (r[1L] == r[2L]) max(1, abs(r[1L])) * 0.04 else
      (r[2L] / 2 - r[1L] / 2) * 0.1
    proposed <- r + c(-padding, padding)
    xlim <- ifelse(is.finite(proposed), proposed, r)
  }
  limits(xlim, "xlim")
  knots <- sort(unique(c(xlim, tab$left[is.finite(tab$left)], tab$right[is.finite(tab$right)])))
  knots <- knots[knots >= xlim[1L] & knots <= xlim[2L]]
  a <- knots[-length(knots)]; b <- knots[-1L]
  # Convex combinations avoid overflowing b-a; actual representability is checked.
  mix <- function(a, b, f) {
    d <- b - a
    ifelse(rep_len(is.finite(d), max(length(a), length(b), length(f))),
           a + f * d, (1 - f) * a + f * b)
  }
  q1 <- mix(a, b, .25); mid <- mix(a, b, .5); q3 <- mix(a, b, .75)
  times <- sort(unique(c(knots, q1, mid, q3)))
  ev <- withCallingHandlers(surv_at(x, times, type), warning = function(w) {
    if (!is.null(fit_warning) && identical(conditionMessage(w), conditionMessage(fit_warning)))
      invokeRestart("muffleWarning")
  })
  seg <- vector("list", length(a) * nc)
  pts <- vector("list", (length(a) * 2L + length(knots)) * nc)
  gaps <- vector("list", length(a) * nc)
  ns <- np <- ng <- 0L
  add_point <- function(curve, time, value, closed) {
    np <<- np + 1L
    pts[[np]] <<- data.frame(curve = curve, time = time, value = value, closed = closed)
  }
  jump_times <- tab$left[tab$point]
  for (curve in curves) {
    val <- ev[[curve]]
    lookup <- function(t) val[match(t, ev$time)]
    for (j in seq_along(a)) {
      inside <- unique(c(q1[j], mid[j], q3[j]))
      inside <- inside[inside > a[j] & inside < b[j]]
      reason <- NULL
      y <- lookup(inside)
      if (!length(inside)) reason <- "numerical_resolution"
      else if (anyNA(y)) reason <- "undefined_representation"
      if (is.null(reason)) {
        actual <- lookup(c(a[j], b[j]))
        sloping <- type == "linear" && any(!tab$point & is.finite(tab$left) &
          is.finite(tab$right) & tab$left <= a[j] & tab$right >= b[j])
        if (!sloping) {
          limit <- rep(y[1L], 2L)
        } else {
          # A bounded uniform piece is right-continuous even at an adjoining
          # exact event. Only its right-hand endpoint can need a left limit.
          use_actual <- is.finite(actual) & c(TRUE, !b[j] %in% jump_times)
          limit <- actual
          if (any(!use_actual)) {
            if (length(inside) < 2L) reason <- "numerical_resolution"
            else {
              t1 <- inside[1L]; t2 <- inside[length(inside)]
              fraction <- .turnbull_plot_fraction(c(a[j], b[j]), c(t1, t2))
              limit[!use_actual] <- (y[1L] + fraction * (y[length(y)] - y[1L]))[!use_actual]
            }
          }
        }
        if (is.null(reason) && (any(!is.finite(limit)) || limit[1L] < limit[2L] ||
            any(limit < -64 * .Machine$double.eps | limit > 1 + 64 * .Machine$double.eps)))
          reason <- "numerical_resolution"
      }
      if (!is.null(reason)) {
        ng <- ng + 1L
        gaps[[ng]] <- data.frame(curve = curve, left = a[j], right = b[j], reason = reason)
        next
      }
      closed <- !is.na(actual) & actual == limit
      ns <- ns + 1L
      seg[[ns]] <- data.frame(curve = curve, x0 = a[j], x1 = b[j], y0 = limit[1L], y1 = limit[2L],
                              left_closed = closed[1L], right_closed = closed[2L])
      for (k in 1:2) if (!closed[k]) add_point(curve, c(a[j], b[j])[k], limit[k], FALSE)
    }
    actual <- lookup(knots)
    for (k in which(is.finite(actual))) add_point(curve, knots[k], actual[k], TRUE)
  }
  segments <- if (ns) do.call(rbind, seg[seq_len(ns)]) else
    data.frame(curve = character(), x0 = numeric(), x1 = numeric(), y0 = numeric(), y1 = numeric(),
               left_closed = logical(), right_closed = logical())
  points <- if (np) unique(do.call(rbind, pts[seq_len(np)])) else
    data.frame(curve = character(), time = numeric(), value = numeric(), closed = logical())
  undefined <- if (ng) do.call(rbind, gaps[seq_len(ng)]) else
    data.frame(curve = character(), left = numeric(), right = numeric(), reason = character())
  numerical_note <- if (any(undefined$reason == "numerical_resolution"))
    "Numerical time/ordinate resolution prevents faithful drawing of some intervals; these intervals were omitted. See `undefined_intervals`." else NULL
  if (!is.null(fit_warning) && is.null(numerical_note)) warning(fit_warning)
  else if (!is.null(numerical_note)) warning(paste(c(
    if (!is.null(fit_warning)) conditionMessage(fit_warning), numerical_note), collapse = " "), call. = FALSE)
  # Draw in affine coordinates, retaining time/probability units in axis labels.
  # No persistent par() settings are changed.
  tx <- function(z) .turnbull_plot_fraction(z, xlim)
  ty <- function(z) .turnbull_plot_fraction(z, ylim)
  graphics::plot.new()
  # Standard 4% axis padding keeps endpoint circles visible at S=0 and S=1.
  graphics::plot.window(c(0, 1), c(0, 1), xaxs = "r", yaxs = "r")
  if (is.null(dots$axes) || dots$axes) {
    ticks <- seq(0, 1, length.out = 6L)
    opts <- dots[intersect(names(dots), c("cex.axis", "font.axis", "las"))]
    do.call(graphics::axis, c(list(side = 1, at = ticks,
      labels = format(mix(xlim[1L], xlim[2L], ticks), digits = 6, trim = TRUE)), opts))
    do.call(graphics::axis, c(list(side = 2, at = ticks,
      labels = format(mix(ylim[1L], ylim[2L], ticks), digits = 6, trim = TRUE)), opts))
  }
  if (is.null(dots$frame.plot) || dots$frame.plot)
    graphics::box(bty = if (is.null(dots$bty)) "o" else dots$bty)
  if (is.null(main)) main <- paste("Turnbull:", type)
  if (!x$converged) main <- paste(main, "[NOT CONVERGED]")
  do.call(graphics::title, c(list(main = main, xlab = xlab, ylab = ylab),
    dots[intersect(names(dots), c("cex.lab", "cex.main", "font.lab", "font.main"))]))
  for (k in seq_along(curves)) {
    s <- segments[segments$curve == curves[k], , drop = FALSE]
    if (nrow(s)) graphics::segments(tx(s$x0), ty(s$y0), tx(s$x1), ty(s$y1), col = col[k], lty = lty[k], lwd = lwd[k])
    p <- points[points$curve == curves[k], , drop = FALSE]
    if (nrow(p)) {
      # Open circles first; actual endpoint values remain visible on top.
      p <- p[order(p$closed), , drop = FALSE]
      graphics::points(tx(p$time), ty(p$value), pch = ifelse(p$closed, 16L, 21L),
                       bg = graphics::par("bg"), col = col[k], cex = .65)
    }
  }
  if (type == "bounds") {
    graphics::legend("topright", legend = c("Lower", "Upper"), col = col, lty = lty, lwd = lwd, bty = "n", cex = .8)
    graphics::mtext("Pointwise bounds conditional on fitted regions/masses; not confidence intervals",
                    side = 3, line = .2, cex = .65)
  } else graphics::mtext("Conventional representative", side = 3, line = .2, cex = .7)
  if (!nrow(segments) && !nrow(points)) graphics::text(.5, .5, "Representation undefined in this window")
  invisible(list(type = type, xlim = xlim, ylim = ylim, evaluations = ev,
    segments = segments, points = points, undefined_intervals = undefined, converged = x$converged))
}

# Affine graphics arithmetic only: no survival probabilities are computed here.
.turnbull_plot_fraction <- function(z, limits) {
  width <- limits[2L] - limits[1L]
  if (is.finite(width) && all(is.finite(z - limits[1L]))) (z - limits[1L]) / width else
    (z / 2 - limits[1L] / 2) / (limits[2L] / 2 - limits[1L] / 2)
}
