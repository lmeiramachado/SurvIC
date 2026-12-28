# SurvIC uses a normalized graphics panel to avoid overflow on extreme
# windows. An overlay must use that panel and its original data limits.
.turnbull_plot_layers_state <- new.env(parent = emptyenv())

.turnbull_plot_layers <- function(type, shade, add, xlim, ylim) {
  flag <- function(value) is.logical(value) && length(value) == 1L &&
    is.null(dim(value)) && !is.na(value)
  if (!flag(shade) || !flag(add)) stop("shade and add must be TRUE or FALSE.", call. = FALSE)
  if (shade && type != "bounds") stop("Shading requires type = 'bounds'.", call. = FALSE)
  if (!add) return(NULL)
  device <- grDevices::dev.cur()
  state <- .turnbull_plot_layers_state[[as.character(device)]]
  ready <- device != 1L && !is.null(state) &&
    identical(state$panel, graphics::par(c("usr", "mfg", "fig"))) &&
    tryCatch(is.finite(graphics::strwidth("M", units = "user")), error = function(e) FALSE)
  if (!ready) {
    stop("add = TRUE requires an existing SurvIC Turnbull plot in the current panel.", call. = FALSE)
  }
  if ((!is.null(xlim) && !identical(as.numeric(xlim), as.numeric(state$xlim))) ||
      (!is.null(ylim) && !identical(as.numeric(ylim), as.numeric(state$ylim)))) {
    stop("Overlay limits must match the existing SurvIC Turnbull plot.", call. = FALSE)
  }
  state
}

.turnbull_plot_band_cells <- function(result) {
  fields <- c("x0", "x1", "y0", "y1")
  cells <- result$segments
  lower <- cells[cells$curve == "lower", fields, drop = FALSE]
  upper <- cells[cells$curve == "upper", fields, drop = FALSE]
  # Fill only within a cell that both curves actually draw. Undefined
  # cells and jumps between cells are never bridged by a polygon.
  band <- merge(lower, upper, by = c("x0", "x1"), suffixes = c("_lower", "_upper"), sort = TRUE)
  band[band$y0_lower <= band$y0_upper & band$y1_lower <= band$y1_upper &
         (band$y0_lower < band$y0_upper | band$y1_lower < band$y1_upper), , drop = FALSE]
}

.turnbull_plot_band <- function(result, color) {
  band <- .turnbull_plot_band_cells(result)
  fill <- grDevices::adjustcolor(color, alpha.f = .18)
  for (i in seq_len(nrow(band))) {
    cell <- band[i, ]
    x <- .turnbull_plot_fraction(c(cell$x0, cell$x1, cell$x1, cell$x0), result$xlim)
    y <- .turnbull_plot_fraction(pmin(1, c(cell$y0_lower, cell$y1_lower,
                                          cell$y1_upper, cell$y0_upper)), result$ylim)
    graphics::polygon(x, y, col = fill, border = NA)
  }
}

.turnbull_plot_layer_frame <- function(xlim, ylim, dots, main, xlab, ylab, sub = NULL) {
  .turnbull_plot_frame(xlim, ylim, dots, main, xlab, ylab, sub)
  .turnbull_plot_layers_state[[as.character(grDevices::dev.cur())]] <-
    list(xlim = xlim, ylim = ylim, panel = graphics::par(c("usr", "mfg", "fig")))
}
