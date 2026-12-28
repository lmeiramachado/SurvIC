test_that("Turnbull plot layers leave endpoints and scientific geometry intact", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  d <- data.frame(L = c(1, 4, 2, 5), R = c(3, 6, 4, 7),
                  g = c("A", "A", "B", "B"), x = c(2, 2, 5, 5))
  grouped <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d)
  conditional <- turnbull_cond(d$L, d$R, d$x, at = c(2, 5), bandwidth = 1)
  fit <- grouped$fits[[1]]
  expect_error(plot(fit, add = TRUE), "existing SurvIC")
  expect_error(plot(fit, shade = TRUE), "requires")
  for (model in list(fit, grouped, conditional)) {
    base <- plot(model, type = "bounds", xlim = c(0, 8), show_points = TRUE)
    layer <- plot(model, type = "bounds", shade = TRUE, show_points = TRUE, add = TRUE)
    fields <- if (is.null(base$plots)) "segments" else "plots"
    expect_identical(layer[[fields]], base[[fields]])
    expect_identical(layer$display, base$display)
    expect_identical(layer$xlim, base$xlim)
    expect_error(plot(model, add = TRUE, xlim = c(0, 9)), "match")
  }
  expect_gt(nrow(.turnbull_plot_band_cells(plot(fit, type = "bounds"))), 0L)
})

test_that("a band has no polygon across a missing or misaligned piece", {
  parts <- data.frame(curve = c("lower", "lower", "lower", "upper", "upper", "upper"),
                      x0 = c(0, 1, 3, 0, 2, 3), x1 = c(1, 2, 4, 1, 3, 4),
                      y0 = c(.5, .4, .2, .8, .7, .2), y1 = c(.5, .4, .2, .8, .7, .2))
  region <- .turnbull_plot_band_cells(list(segments = parts))
  expect_identical(region$x0, 0)
  expect_identical(region$x1, 1)
})
