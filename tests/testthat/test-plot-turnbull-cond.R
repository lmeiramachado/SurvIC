conditional_plot_fixture <- function(origin = NULL) {
  nodes <- c(2, 2, 5, 5)
  suppressWarnings(turnbull_cond(c(4, 10, 3, 7), c(5, Inf, 4, 8),
    x = nodes, at = c(2, 100, 5, 2), bandwidth = 1, time_origin = origin))
}

# With PDF compression and kerning disabled the labels are literal text.
conditional_plot_pdf <- function(draw) {
  file <- tempfile(fileext = ".pdf")
  on.exit(unlink(file))
  grDevices::pdf(file, compress = FALSE, useKerning = FALSE)
  result <- tryCatch(force(draw), finally = grDevices::dev.off())
  pdf <- readBin(file, "raw", n = file.size(file))
  list(result = result,
       empty = length(grepRaw("No survival curves or points are visible in this window",
                              pdf, fixed = TRUE)) > 0L,
       undefined = length(grepRaw("Representation undefined in this window",
                                  pdf, fixed = TRUE)) > 0L)
}

testthat::test_that("the empty plot message follows the geometry that is displayed", {
  fit <- turnbull_cond(2, Inf, x = 0, at = 0, bandwidth = 1)
  hidden <- conditional_plot_pdf(plot(fit, xlim = c(2, 5)))
  shown <- conditional_plot_pdf(plot(fit, xlim = c(2, 5), show_points = TRUE))
  point <- shown$result$plots[[1L]]$points
  testthat::expect_identical(point, data.frame(curve = "survival", time = 2,
                                             value = 1, closed = TRUE))
  testthat::expect_identical(point, hidden$result$plots[[1L]]$points)
  testthat::expect_equal(nrow(hidden$result$plots[[1L]]$segments), 0L)
  testthat::expect_identical(hidden$result$plots[[1L]]$undefined_intervals$reason,
                             "undefined_representation")
  testthat::expect_true(hidden$empty)
  testthat::expect_false(hidden$undefined)
  testthat::expect_false(shown$empty || shown$undefined)
  testthat::expect_true(conditional_plot_pdf(plot(fit, xlim = c(2, 5), ylim = c(.2, .8),
                                                  show_points = TRUE))$empty)

  tail <- conditional_plot_pdf(plot(fit, xlim = c(3, 5)))
  testthat::expect_true(tail$undefined)
  testthat::expect_false(tail$empty)
  segment <- conditional_plot_pdf(plot(fit, xlim = c(1, 5)))
  testthat::expect_gt(nrow(segment$result$plots[[1L]]$segments), 0L)
  testthat::expect_false(segment$empty || segment$undefined)
  clipped <- conditional_plot_pdf(plot(fit, xlim = c(1, 5), ylim = c(.2, .8)))
  testthat::expect_true(clipped$empty)

  marginal <- conditional_plot_pdf(plot(fit$fits[[1L]], xlim = c(2, 5)))
  testthat::expect_true(marginal$empty)
  testthat::expect_false(marginal$undefined)
  exact <- turnbull_cond(2, 2, x = 0, at = 0, bandwidth = 1)
  jump <- conditional_plot_pdf(plot(exact, xlim = c(1, 2), ylim = c(.2, .8)))
  testthat::expect_gt(nrow(jump$result$plots[[1L]]$jumps), 0L)
  testthat::expect_false(jump$empty || jump$undefined)
})

testthat::test_that("grouped plots report an empty window only when no group is visible", {
  testthat::skip_if_not_installed("survival")
  data <- data.frame(left = c(2, 5), right = c(Inf, Inf), g = factor(c("a", "b")))
  fit <- turnbull_by(survival::Surv(left, right, type = "interval2") ~ g, data)
  mixed <- conditional_plot_pdf(plot(fit, xlim = c(2, 4), legend = FALSE))
  testthat::expect_equal(nrow(mixed$result$plots$g1$segments), 0L)
  testthat::expect_gt(nrow(mixed$result$plots$g2$segments), 0L)
  testthat::expect_false(mixed$empty || mixed$undefined)
  hidden <- conditional_plot_pdf(plot(fit, xlim = c(5, 6), legend = FALSE))
  shown <- conditional_plot_pdf(plot(fit, xlim = c(5, 6), legend = FALSE,
                                     show_points = TRUE))
  testthat::expect_true(hidden$empty)
  testthat::expect_false(shown$empty || shown$undefined)
})

testthat::test_that("conditional plots preserve all marginal geometry on the common window", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (origin in list(NULL, 0)) {
    fit <- conditional_plot_fixture(origin)
    before <- serialize(fit, NULL)
    auto <- plot(fit)
    testthat::expect_identical(auto$type, "step")
    testthat::expect_identical(auto$xlim, c(if (is.null(origin)) 3 else origin, 10))
    testthat::expect_identical(auto$ylim, c(0, 1.05))
    testthat::expect_identical(auto$display$y_ticks$values, seq(0, 1, by = .2))
    testthat::expect_null(auto$display$main)
    testthat::expect_null(auto$display$sub)
    for (type in c("step", "linear", "bounds")) {
      visible <- withVisible(plot(fit, type = type, xlim = c(0, 12)))
      z <- visible$value
      testthat::expect_false(visible$visible)
      testthat::expect_identical(z$targets, fit$diagnostics)
      testthat::expect_identical(names(z$plots), as.character(1:4))
      testthat::expect_identical(unname(z$converged), fit$diagnostics$converged)
      testthat::expect_null(z$plots[[2L]])
      for (j in c(1L, 3L, 4L)) {
        ref <- plot(fit$fits[[j]], type = type, xlim = z$xlim, ylim = z$ylim)
        testthat::expect_identical(z$plots[[j]], ref)
        values <- surv_at(fit, ref$evaluations$time, type)
        for (column in names(ref$evaluations)) {
          testthat::expect_identical(values[[column]][values$at_index == j],
                                     ref$evaluations[[column]])
        }
      }
      testthat::expect_identical(z$plots[[1L]], z$plots[[4L]])
      testthat::expect_false(identical(z$plots[[1L]]$segments, z$plots[[3L]]$segments))
    }
    testthat::expect_identical(serialize(fit, NULL), before)
  }
})

testthat::test_that("legend keys preserve target identity and distinguish bounds", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  fit <- conditional_plot_fixture(0)
  z <- plot(fit)
  testthat::expect_identical(z$legend$at_index, c(1L, 2L, 3L))
  testthat::expect_identical(z$legend$at_indices[[1L]], c(1L, 4L))
  testthat::expect_identical(z$legend$label,
    c("nodes = 2 [at_index 1, 4]", "nodes = 100 [unavailable: zero weights]", "nodes = 5"))
  testthat::expect_identical(z$legend$lty[2L], 0L)
  testthat::expect_identical(z$styles$col[1L], z$styles$col[4L])
  custom <- plot(fit, col = c("navy", "grey", "orange", "darkgreen"),
                 lty = c(1L, 2L, 3L, 4L), lwd = 1:4, legend = FALSE)
  testthat::expect_identical(custom$legend$at_index, 1:4)
  testthat::expect_match(custom$legend$label[4L], "at_index 4")
  testthat::expect_identical(custom$styles$lty, 1:4)
  testthat::expect_identical(custom$styles$lwd, 1:4)
  testthat::expect_identical(custom$plots, z$plots)

  bounds <- plot(fit, type = "bounds")
  testthat::expect_identical(bounds$legend$at_index, c(1:3, NA_integer_, NA_integer_))
  testthat::expect_identical(tail(bounds$legend$label, 2L),
                             c("Lower identification limit", "Upper identification limit"))
  testthat::expect_identical(tail(bounds$legend$lty, 2L), 1:2)
  testthat::expect_identical(bounds$styles$lty, rep(1:2, 4L))
  pairs <- matrix(c(1L, 2L, 1L, 2L, 3L, 4L, 1L, 2L), ncol = 2L, byrow = TRUE)
  different <- plot(fit, type = "bounds", lty = pairs, col = c(1L, 2L, 3L, 1L))
  testthat::expect_identical(different$legend$at_index, c(1L, 1L, 2L, 3L, 3L))
  testthat::expect_identical(different$legend$lty, c(1L, 2L, 0L, 3L, 4L))
  testthat::expect_match(different$legend$label[c(1L, 4L)], "Lower identification limit", all = TRUE)
})

testthat::test_that("undefined tails remain gaps separate from unavailable fits", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  fit <- conditional_plot_fixture()
  for (type in c("step", "linear")) {
    z <- plot(fit, type = type, xlim = c(11, 12))
    testthat::expect_null(z$plots[[2L]])
    testthat::expect_identical(z$plots[[1L]]$undefined_intervals$reason,
                               "undefined_representation")
    testthat::expect_equal(nrow(z$plots[[1L]]$segments), 0L)
    testthat::expect_equal(nrow(z$plots[[1L]]$points), 0L)
    testthat::expect_true(all(is.na(z$plots[[1L]]$evaluations$survival)))
    testthat::expect_gt(nrow(z$plots[[3L]]$segments), 0L)
  }
  z <- plot(fit, type = "bounds", xlim = c(11, 12))
  testthat::expect_equal(nrow(z$plots[[1L]]$undefined_intervals), 0L)
  testthat::expect_equal(unique(z$plots[[1L]]$evaluations$lower), 0)
  testthat::expect_equal(unique(z$plots[[1L]]$evaluations$upper), .5)
})

testthat::test_that("one target inherits marginal axes and explicit display overrides", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  fit <- turnbull_cond(c(1, 4), c(1, 6), x = c(2, 2), at = 2,
                       bandwidth = 1, time_origin = 0)
  z <- plot(fit, xlim = c(-2, 8), ylim = c(.1, .9), xlab = "Months",
    ylab = "S(t)", main = "Title", sub = "Subtitle", show_points = TRUE,
    col = "navy", lty = "dashed", lwd = 2, legend = "bottomleft",
    legend_cex = .7, axes = FALSE, frame.plot = FALSE)
  ref <- plot(fit$fits[[1L]], xlim = c(-2, 8), ylim = c(.1, .9),
    xlab = "Months", ylab = "S(t)", main = "Title", sub = "Subtitle", show_points = TRUE,
    col = "navy", lty = "dashed", lwd = 2, axes = FALSE, frame.plot = FALSE)
  testthat::expect_identical(z$plots[[1L]], ref)
  testthat::expect_identical(z$display, ref$display)
  testthat::expect_identical(z$legend$label, "at = 2")
  testthat::expect_identical(z$styles$col, "navy")
  testthat::expect_identical(z$styles$lty, 2L)
  testthat::expect_identical(z$styles$lwd, 2)
  testthat::expect_identical(environment(utils::getS3method("plot", "survic_turnbull_cond")),
                             asNamespace("SurvIC"))
})

testthat::test_that("nonconvergence warns once with all target indices and never refits", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  fit <- suppressWarnings(turnbull_cond(c(1, 2, 0), c(1, 2, 3), x = rep(0, 3L),
    at = c(0, 8, 0), bandwidth = 1, weights = c(1, 2, 10), maxit = 1L))
  before <- serialize(fit, NULL)
  for (type in c("step", "linear", "bounds")) {
    warnings <- character()
    z <- withCallingHandlers(plot(fit, type = type), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    testthat::expect_length(warnings, 1L)
    testthat::expect_match(warnings, "convergence has not been confirmed for targets at_index 1, 3")
    testthat::expect_identical(unname(z$converged), c(FALSE, NA, FALSE))
    testthat::expect_identical(z$legend$at_indices[[1L]], c(1L, 3L))
    testthat::expect_null(z$display$main)
  }
  testthat::expect_identical(serialize(fit, NULL), before)
})

testthat::test_that("conditional plotting validates graphical arguments before drawing", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  fit <- conditional_plot_fixture()
  testthat::expect_error(plot(fit, col = c("red", "blue")), "targets")
  testthat::expect_error(plot(fit, lwd = 0), "lwd")
  testthat::expect_error(plot(fit, type = "bounds", lty = c(1L, 1L)), "distinct line types")
  testthat::expect_error(plot(fit, legend = NA), "legend")
  testthat::expect_error(plot(fit, xlim = c(0, Inf)), "xlim")
  testthat::expect_error(plot(fit, ylim = c(1, 1)), "ylim")
  testthat::expect_error(plot(fit, log = stop("must not evaluate")), "Unsupported")
  testthat::expect_error(plot(fit, axes = TRUE, axes = FALSE), "duplicated")
  fit$diagnostics$n_active[2L] <- 1L
  testthat::expect_error(plot(fit), "target availability")
})
