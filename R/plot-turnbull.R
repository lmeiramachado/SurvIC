plot.survic_turnbull <- function(x, type = c("step", "linear", "bounds"),
                                xlim = NULL, ylim = c(0, 1.05),
                                xlab = "Time", ylab = "Survival probability",
                                main = NULL, col = "black", lty = NULL,
                                lwd = 1, ..., sub = NULL, show_points = FALSE,
                                shade = FALSE, add = FALSE) {
  type <- match.arg(type)
  window <- .turnbull_plot_layers(type, shade, add, xlim, if (missing(ylim)) NULL else ylim)
  if (add) {
    xlim <- window$xlim
    ylim <- window$ylim
  }
  .turnbull_plot_engine(x, type, xlim, ylim, xlab, ylab, main, col, lty, lwd,
    .dots_expr = as.list(substitute(list(...)))[-1L], .dots = function() list(...),
    sub = sub, show_points = show_points, shade = shade, add = add)
}

# Shared marginal geometry; grouped plots disable drawing, not evaluation.
.turnbull_plot_engine <- function(x, type = c("step", "linear", "bounds"),
                                  xlim = NULL, ylim = c(0, 1.05),
                                  xlab = "Time", ylab = "Survival probability",
                                  main = NULL, col = "black", lty = NULL,
                                  lwd = 1, .dots_expr = list(),
                                  .dots = function() list(), .draw = TRUE,
                                  sub = NULL, show_points = FALSE, shade = FALSE, add = FALSE) {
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
  dots_expr <- .dots_expr
  allowed <- c("axes", "frame.plot", "cex.axis", "cex.lab", "cex.main",
               "font.axis", "font.lab", "font.main", "las", "bty")
  nm <- names(dots_expr)
  if (length(dots_expr) && (is.null(nm) || any(!nzchar(nm)) ||
      anyDuplicated(nm) || any(!nm %in% allowed)))
    fail(paste0("Unsupported or duplicated graphical arguments in `...`: ",
                paste(if (is.null(nm)) "<unnamed>" else nm, collapse = ", "), "."))
  dots <- .dots()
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
  for (n in c("xlab", "ylab", "main", "sub")) {
    z <- get(n)
    if (!is.null(z) && !(is.character(z) && length(z) == 1L && !is.na(z)))
      fail(paste0("`", n, "` must be NULL or a character scalar."))
  }
  if (!is.logical(show_points) || is.object(show_points) || !is.null(dim(show_points)) ||
      length(show_points) != 1L || is.na(show_points)) fail("`show_points` must be TRUE or FALSE.")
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
    xlim <- .turnbull_plot_window(ends, x$time_origin)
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
  # Vertical step connectors link a finite left limit to the actual value at
  # that same time. They are drawing conventions, not intermediate S(t) values.
  jumps <- data.frame(curve=character(), time=numeric(), from=numeric(), to=numeric())
  if (type == "step" && nrow(segments)) {
    actual <- ev$survival[match(segments$x1, ev$time)]
    use <- is.finite(actual) & actual < segments$y1
    jumps <- data.frame(curve=segments$curve[use], time=segments$x1[use],
      from=segments$y1[use], to=actual[use])
  }
  numerical_note <- if (any(undefined$reason == "numerical_resolution"))
    "Numerical time/ordinate resolution prevents faithful drawing of some intervals; these intervals were omitted. See `undefined_intervals`." else NULL
  if (!is.null(fit_warning) && is.null(numerical_note)) warning(fit_warning)
  else if (!is.null(numerical_note)) warning(paste(c(
    if (!is.null(fit_warning)) conditionMessage(fit_warning), numerical_note), collapse = " "), call. = FALSE)
  result <- list(type = type, xlim = xlim, ylim = ylim, evaluations = ev,
    segments = segments, points = points, undefined_intervals = undefined, converged = x$converged,
    jumps = jumps, display = .turnbull_plot_display(xlim, ylim, main, sub, xlab, ylab, show_points))
  if (!.draw) return(invisible(result))
  if (!add) .turnbull_plot_layer_frame(xlim, ylim, dots, main, xlab, ylab, sub)
  if (shade) .turnbull_plot_band(result, col[1L])
  visible <- .turnbull_plot_curves(result, col, lty, lwd, show_points)
  if (type == "bounds" && !add) {
    graphics::legend("topright", legend = c("Lower", "Upper"), col = col, lty = lty, lwd = lwd,
      title = if (shade) "Identification region", bty = "n", cex = .8)
  }
  if (!visible && !add) .turnbull_plot_empty_notice(list(result))
  invisible(result)
}

# Affine graphics arithmetic only: no survival probabilities are computed here.
.turnbull_plot_fraction <- function(z, limits) {
  width <- limits[2L] - limits[1L]
  if (is.finite(width) && all(is.finite(z - limits[1L]))) (z - limits[1L]) / width else
    (z / 2 - limits[1L] / 2) / (limits[2L] / 2 - limits[1L] / 2)
}

# Graphic-only helpers shared by marginal and grouped plots.
.turnbull_plot_window <- function(ends, origin = NULL) {
  ends <- ends[is.finite(ends)]
  if (!length(ends)) stop("No finite time anchors; supply explicit `xlim`.", call. = FALSE)
  r <- range(ends)
  if (!is.null(origin)) r[1L] <- origin
  if (r[1L] < r[2L]) return(r)
  padding <- max(1, abs(r[1L])) * 0.04
  proposed <- r + c(-padding, padding)
  proposed <- ifelse(is.finite(proposed), proposed, r)
  if (!is.null(origin)) proposed[1L] <- origin
  if (proposed[1L] >= proposed[2L]) stop("No finite increasing automatic window; supply explicit `xlim`.", call. = FALSE)
  proposed
}

.turnbull_plot_ticks <- function(limits, ticks = NULL) {
  width <- limits[2L]-limits[1L]; scale <- max(abs(limits))
  if (is.null(ticks)) {
    if (is.finite(width) && width > 1e-300 && scale < 1e300)
      ticks <- pretty(limits, n=5)
    else if (is.finite(scale) && scale > 0 && diff(limits/scale) > 8*.Machine$double.eps)
      ticks <- pretty(limits/scale, n=5)*scale
    else ticks <- limits
  }
  ticks <- unique(ticks[is.finite(ticks) & ticks >= limits[1L] & ticks <= limits[2L]])
  if (length(ticks) < 2L) ticks <- limits
  labels <- format(ticks, digits=7, trim=TRUE)
  if (anyDuplicated(labels)) labels <- format(ticks, digits=17, trim=TRUE)
  list(values=ticks, positions=.turnbull_plot_fraction(ticks,limits), labels=labels)
}

.turnbull_plot_y_ticks <- function(ylim) {
  ticks <- if (all(ylim == c(0, 1.05))) seq(0, 1, by = 0.2) else NULL
  .turnbull_plot_ticks(ylim, ticks)
}

.turnbull_plot_display <- function(xlim, ylim, main, sub, xlab, ylab, show_points) {
  list(x_ticks=.turnbull_plot_ticks(xlim), y_ticks=.turnbull_plot_y_ticks(ylim),
       main=main, sub=sub, xlab=xlab, ylab=ylab, show_points=show_points)
}

.turnbull_plot_frame <- function(xlim, ylim, dots, main, xlab, ylab, sub = NULL) {
  graphics::plot.new()
  # Exact requested limits. Optional markers may extend into the margin when
  # their centres are inside the window; the curves themselves remain clipped.
  graphics::plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
  .turnbull_plot_layers_state[[as.character(grDevices::dev.cur())]] <- NULL
  if (is.null(dots$axes) || dots$axes) {
    xt <- .turnbull_plot_ticks(xlim); yt <- .turnbull_plot_y_ticks(ylim)
    opts <- dots[intersect(names(dots), c("cex.axis", "font.axis", "las"))]
    do.call(graphics::axis, c(list(side = 1, at = xt$positions, labels = xt$labels), opts))
    do.call(graphics::axis, c(list(side = 2, at = yt$positions, labels = yt$labels), opts))
  }
  if (is.null(dots$frame.plot) || dots$frame.plot)
    graphics::box(bty = if (is.null(dots$bty)) "o" else dots$bty)
  do.call(graphics::title, c(list(main = main, sub = sub, xlab = xlab, ylab = ylab),
    dots[intersect(names(dots), c("cex.lab", "cex.main", "font.lab", "font.main"))]))
}

.turnbull_plot_curves <- function(result, col, lty, lwd, show_points = FALSE) {
  curves <- if (result$type == "bounds") c("lower", "upper") else "survival"
  segments <- result$segments; points <- result$points
  tx <- function(z) .turnbull_plot_fraction(z, result$xlim)
  # Keep any floating-point overshoot out of the headroom. Returned survival
  # values and geometry retain their original precision.
  ty <- function(z) .turnbull_plot_fraction(pmin(z, 1), result$ylim)
  visible_line <- function(from, to) {
    any(pmin(pmax(from, to), 1) >= result$ylim[1L] &
        pmin(from, to, 1) <= result$ylim[2L])
  }
  visible <- FALSE
  for (k in seq_along(curves)) {
    s <- segments[segments$curve == curves[k], , drop = FALSE]
    if (nrow(s)) {
      graphics::segments(tx(s$x0), ty(s$y0), tx(s$x1), ty(s$y1),
                         col = col[k], lty = lty[k], lwd = lwd[k])
      visible <- visible || visible_line(s$y0, s$y1)
    }
    j <- result$jumps[result$jumps$curve == curves[k], , drop=FALSE]
    if (nrow(j)) {
      graphics::segments(tx(j$time), ty(j$from), tx(j$time), ty(j$to),
                         col = col[k], lty = lty[k], lwd = lwd[k])
      visible <- visible || visible_line(j$from, j$to)
    }
    p <- points[points$curve == curves[k], , drop = FALSE]
    if (show_points && nrow(p)) {
      # Open circles first; actual endpoint values remain visible on top.
      p <- p[order(p$closed), , drop = FALSE]
      p <- p[p$time >= result$xlim[1L] & p$time <= result$xlim[2L] &
             p$value >= result$ylim[1L] & p$value <= result$ylim[2L], , drop=FALSE]
      graphics::points(tx(p$time), ty(p$value), pch = ifelse(p$closed, 16L, 21L),
                       bg = graphics::par("bg"), col = col[k], cex = .65, xpd=NA)
      visible <- visible || nrow(p) > 0L
    }
  }
  invisible(visible)
}

.turnbull_plot_empty_notice <- function(plots) {
  has_geometry <- any(vapply(plots, function(z) {
    nrow(z$segments) > 0L || nrow(z$jumps) > 0L || nrow(z$points) > 0L
  }, logical(1)))
  message <- if (has_geometry) "No survival curves or points are visible in this window" else
    "Representation undefined in this window"
  graphics::text(.5, .5, message)
}
