# Shared overlay orchestration. Every returned curve is the marginal engine's
# original geometry, on one display window.
.turnbull_plot_overlay <- function(fits, ids, available, converged, time_origin,
                                   labels, type, xlim, ylim, xlab, ylab, main,
                                   col, lty, lwd, legend, legend_cex, expr,
                                   evaluate_dots, sub, show_points, engine,
                                   at = NULL, nonconverged = ids[converged %in% FALSE],
                                   shade = FALSE, add = FALSE) {
  fail <- function(message) stop(message, call. = FALSE)
  real <- function(z) (is.double(z) || is.integer(z)) && !is.object(z) && is.null(dim(z))
  # Reject unsupported promises before forcing them, as in the marginal method.
  nm <- names(expr)
  allowed <- c("axes", "frame.plot", "cex.axis", "cex.lab", "cex.main",
               "font.axis", "font.lab", "font.main", "las", "bty")
  if (length(expr) && (is.null(nm) || any(!nzchar(nm)) || anyDuplicated(nm) ||
                      any(!nm %in% allowed))) fail("Unsupported or duplicated graphical arguments in `...`.")
  dots <- evaluate_dots()
  positions <- c("bottomright", "bottom", "bottomleft", "left", "topleft",
                 "top", "topright", "right", "center")
  if (identical(legend, TRUE)) legend <- "topright"
  if (!identical(legend, FALSE) && !(is.character(legend) && !is.object(legend) &&
      is.null(dim(legend)) && length(legend) == 1L && !is.na(legend) && legend %in% positions))
    fail("`legend` must be FALSE, TRUE, or a base-graphics legend position.")
  if (!real(legend_cex) || length(legend_cex) != 1L || !is.finite(legend_cex) || legend_cex <= 0)
    fail("`legend_cex` must be a positive finite number.")
  conditional <- !is.null(at)
  ng <- length(ids)
  unit <- if (conditional) "target" else "group"
  units <- if (conditional) "targets" else "observed groups"
  width_unit <- if (conditional) "target" else "observed group"
  id_name <- if (conditional) "at_index" else "group_id"
  context <- paste(if (conditional) "Target at_index" else "Group", ids)
  style_index <- if (conditional) match(at, unique(at)) else seq_len(ng)
  curves <- if (type == "bounds") c("lower", "upper") else "survival"
  nc <- length(curves)
  if (is.null(col)) col <- grDevices::hcl.colors(max(style_index), "Dark 3")[style_index]
  if (is.object(col) || !is.null(dim(col)) || !length(col) %in% c(1L, ng) ||
      anyNA(col) || !(is.character(col) || real(col))) fail(paste0("`col` must have length one or the number of ", units, "."))
  tryCatch(grDevices::col2rgb(col), error = function(e) fail("Invalid `col`."))
  if (!real(lwd) || !length(lwd) %in% c(1L, ng) || any(!is.finite(lwd) | lwd <= 0))
    fail(paste0("`lwd` must have positive finite values, one or one per ", width_unit, "."))
  col <- rep(col, length.out = ng); lwd <- rep(lwd, length.out = ng)
  if (!is.null(lty) && is.object(lty)) fail("Invalid `lty`: use unclassed line types.")
  if (is.null(lty)) {
    lty <- if (conditional && nc == 2L) matrix(rep(1:2, ng), nrow = ng, byrow = TRUE) else
      matrix((seq_len(max(style_index) * nc) - 1L) %% 6L + 1L, ncol = nc,
             byrow = TRUE)[style_index, , drop = FALSE]
  } else if (type == "bounds") {
    if (is.null(dim(lty)) && length(lty) == 2L) lty <- matrix(rep(lty, ng), nrow = ng, byrow = TRUE)
    else if (!is.matrix(lty) || !identical(dim(lty), c(ng, 2L)))
      fail(paste0("For bounds, `lty` must be a lower/upper pair or a ", unit, "-by-two matrix."))
  } else {
    if (!is.null(dim(lty)) || !length(lty) %in% c(1L, ng))
      fail(paste0("`lty` must have length one or the number of ", units, "."))
    lty <- matrix(rep(lty, length.out = ng), ncol = 1L)
  }
  names_lty <- c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")
  if (is.object(lty) || anyNA(lty) ||
      !(is.character(lty) && all(lty %in% names_lty) ||
        is.numeric(lty) && !is.complex(lty) && all(is.finite(lty) & lty %in% 1:6)))
    fail("Invalid `lty`: use line types 1:6 or their names.")
  if (is.character(lty)) lty[] <- match(lty, names_lty)
  storage.mode(lty) <- "integer"
  if (nc == 2L && any(lty[, 1L] == lty[, 2L]))
    fail(paste0("Lower and upper bounds must have distinct line types within each ", unit, "."))
  if (is.null(xlim)) {
    ends <- unlist(lapply(fits[available], function(fit) {
      tab <- fit$regions[fit$mass > 0, , drop = FALSE]
      c(tab$left, tab$right)
    }), use.names = FALSE)
    xlim <- .turnbull_plot_window(c(ends, time_origin), time_origin)
  }
  plots <- structure(vector("list", ng), names = as.character(ids))
  known <- "Survival is evaluated from a fit whose convergence has not been confirmed (`converged = FALSE`); supplied masses are used without refitting."
  numerical <- "Numerical time/ordinate resolution prevents faithful drawing of some intervals; these intervals were omitted. See `undefined_intervals`."
  for (g in which(available)) {
    plots[[g]] <- tryCatch(withCallingHandlers(
      engine(x = fits[[g]], type = type, xlim = xlim,
        ylim = ylim, xlab = xlab, ylab = ylab, main = main,
        col = col[g], lty = lty[g, ], lwd = lwd[g], .draw = FALSE,
        .dots_expr = expr, .dots = function() dots, sub = sub, show_points = show_points),
      warning = function(w) {
        message <- conditionMessage(w)
        if (!fits[[g]]$converged && identical(message, known)) invokeRestart("muffleWarning")
        if (!fits[[g]]$converged && identical(message, paste(known, numerical))) message <- numerical
        w$message <- paste0(context[g], ": ", message)
        w[[id_name]] <- ids[g]
        warning(w)
        invokeRestart("muffleWarning")
      }), error = function(e) {
        e$message <- paste0(context[g], ": ", conditionMessage(e))
        e[[id_name]] <- ids[g]
        stop(e)
      })
  }
  styles <- data.frame(id = rep(ids, each = nc), curve = rep(curves, ng),
    col = rep(col, each = nc), lty = as.vector(t(lty)), lwd = rep(lwd, each = nc))
  names(styles)[1L] <- id_name
  if (conditional) {
    styles$at <- rep(at, each = nc)
    styles <- styles[c("at_index", "at", "curve", "col", "lty", "lwd")]
    keys <- .turnbull_cond_plot_keys(at, available, plots, col, lty, lwd, labels, styles)
    legend_table <- keys$table
    draw <- keys$draw
  } else {
    legend_rows <- lapply(seq_len(ng), function(g) {
      at <- (g - 1L) * nc + seq_len(nc)
      z <- styles[at, , drop = FALSE]
      if (!available[g]) {
        z <- z[1L, , drop = FALSE]; z$curve <- NA_character_; z$lty <- 0L
        z$label <- paste0(labels[g], " [unavailable: zero weights]")
      } else {
        z$label <- paste0(labels[g], if (nc == 2L) paste0(" - ", c("Lower", "Upper")) else "")
      }
      z
    })
    legend_table <- do.call(rbind, legend_rows); rownames(legend_table) <- NULL
    draw <- which(available)
  }
  if (length(nonconverged)) {
    warning("Plot: convergence has not been confirmed for ",
      if (conditional) "targets at_index " else "groups ",
      paste(nonconverged, collapse = ", "),
      "; supplied marginal fits are drawn without refitting.", call. = FALSE)
  }
  if (!add) .turnbull_plot_layer_frame(xlim, ylim, dots, main, xlab, ylab, sub)
  if (shade) for (g in draw) .turnbull_plot_band(plots[[g]], col[g])
  visible <- FALSE
  for (g in draw) {
    plotted <- .turnbull_plot_curves(plots[[g]], rep(col[g], nc), lty[g, ], rep(lwd[g], nc), show_points)
    visible <- visible || plotted
  }
  if (!identical(legend, FALSE)) graphics::legend(legend, legend = legend_table$label,
    col = legend_table$col, lty = legend_table$lty, lwd = legend_table$lwd,
    title = if (shade) "Identification regions", bty = "n", cex = legend_cex)
  if (!visible && !add) .turnbull_plot_empty_notice(plots[draw])
  list(type = type, xlim = xlim, ylim = ylim, styles = styles, legend = legend_table,
       plots = plots, converged = structure(converged, names = as.character(ids)),
       display = .turnbull_plot_display(xlim, ylim, main, sub, xlab, ylab, show_points))
}
