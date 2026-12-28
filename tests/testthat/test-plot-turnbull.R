plot_fixture <- function(left, right, mass, lc = rep(FALSE, length(mass)),
                         rc = rep(TRUE, length(mass))) {
  z <- turnbull(seq_along(mass), seq_along(mass))
  z$regions <- data.frame(region = seq_along(mass), left = left, right = right,
    left_closed = lc, right_closed = rc, point = left == right & lc & rc,
    unbounded = !is.finite(left) | !is.finite(right))
  z$mass <- mass
  z
}

testthat::test_that("plot dispatch returns faithful data invisibly without mutating fits", {
  plot_device(); on.exit(grDevices::dev.off())
  x <- turnbull(c(1, 4, 100), c(3, 7, 100), weights = c(2, 3, 0))
  original <- serialize(x, NULL)
  for (kind in c("step", "linear", "bounds")) {
    out <- withVisible(plot(x, type = kind, xlim = c(0, 8)))
    z <- out$value
    testthat::expect_false(out$visible)
    testthat::expect_identical(class(z), "list")
    testthat::expect_named(z, c("type", "xlim", "ylim", "evaluations", "segments", "points", "undefined_intervals", "converged", "jumps", "display"))
    testthat::expect_identical(z$evaluations, surv_at(x, z$evaluations$time, kind))
    testthat::expect_identical(serialize(x, NULL), original)
    testthat::expect_true(all(z$segments$x0 < z$segments$x1))
    testthat::expect_equal(nrow(z$undefined_intervals), 0)
    for (curve in unique(z$segments$curve)) {
      s <- z$segments[z$segments$curve == curve, ]
      t <- s$x0 + (s$x1 - s$x0) * .37
      expected <- surv_at(x, t, kind)[[curve]]
      testthat::expect_equal(s$y0 + .37 * (s$y1 - s$y0), expected, tolerance = 1e-14)
    }
  }
  testthat::expect_identical(plot(x)$type, "step")
  testthat::expect_lt(max(plot(x)$xlim), 100)
  if ("SurvIC" %in% loadedNamespaces())
    testthat::expect_identical(environment(utils::getS3method("plot", "survic_turnbull")), asNamespace("SurvIC"))
})

testthat::test_that("exact jumps and conditional bounds have correct endpoint markers", {
  plot_device(); on.exit(grDevices::dev.off())
  for (kind in c("step", "linear", "bounds")) {
    z <- plot(turnbull(2, 2), type = kind, xlim = c(0, 4))
    testthat::expect_true(all(z$segments$y0 == z$segments$y1))
    testthat::expect_true(any(z$points$time == 2 & z$points$value == 1 & !z$points$closed))
    testthat::expect_true(any(z$points$time == 2 & z$points$value == 0 & z$points$closed))
    testthat::expect_false(any(z$segments$x0 < 2 & z$segments$x1 > 2))
  }
  for (lc in c(FALSE, TRUE)) for (rc in c(FALSE, TRUE)) {
    x <- plot_fixture(1, 3, 1, lc, rc)
    z <- plot(x, type = "bounds", xlim = c(0, 4))
    low <- z$points[z$points$curve == "lower" & z$points$time == 1, ]
    testthat::expect_true(any(low$closed & low$value == as.numeric(!lc)))
    testthat::expect_true(any(!low$closed & low$value == as.numeric(lc)))
    up <- z$points[z$points$curve == "upper" & z$points$time == 3, ]
    testthat::expect_true(any(up$closed & up$value == 0))
    testthat::expect_true(any(!up$closed & up$value == 1))
    z <- plot(x, type = "linear", xlim = c(0, 4))
    s <- z$segments[z$segments$x0 == 1 & z$segments$x1 == 3, ]
    testthat::expect_equal(c(s$y0, s$y1), c(1, 0))
    testthat::expect_true(s$left_closed && s$right_closed)
  }
})

testthat::test_that("undefined intervals never acquire connecting segments", {
  plot_device(); on.exit(grDevices::dev.off())
  for (lc in c(FALSE, TRUE)) {
    x <- plot_fixture(1, 3, 1, lc, FALSE)
    z <- plot(x, xlim = c(0, 4))
    testthat::expect_equal(z$undefined_intervals$left, 1)
    testthat::expect_equal(z$undefined_intervals$right, 3)
    testthat::expect_false(any(z$segments$x0 < 3 & z$segments$x1 > 1))
    testthat::expect_equal(any(z$points$time == 1 & z$points$closed), !lc)
    testthat::expect_true(any(z$points$time == 3 & z$points$closed))
  }
  for (kind in c("step", "linear")) {
    x <- turnbull(c(1, 3), c(1, Inf))
    z <- plot(x, type = kind, xlim = c(0, 7))
    testthat::expect_true(all(z$segments$x1 <= 3))
    testthat::expect_equal(z$undefined_intervals$reason, "undefined_representation")
    z <- plot(x, type = kind, xlim = c(4, 7))
    testthat::expect_equal(nrow(z$segments), 0)
    testthat::expect_equal(nrow(z$points), 0)
  }
  x <- turnbull(-Inf, 2)
  testthat::expect_equal(nrow(plot(x, xlim = c(0, 4))$undefined_intervals), 0)
  testthat::expect_equal(plot(x, type = "linear", xlim = c(0, 4))$undefined_intervals$right, 2)
  x <- plot_fixture(-Inf, Inf, 1, FALSE, FALSE)
  testthat::expect_error(plot(x), "explicit.*xlim")
  testthat::expect_equal(nrow(plot(x, type = "bounds", xlim = c(-1, 1))$segments), 2)
})

testthat::test_that("point jumps adjoining affine pieces do not create diagonals", {
  plot_device(); on.exit(grDevices::dev.off())
  x <- plot_fixture(c(0, 0, 2), c(0, 2, 2), c(.2, .5, .3),
                    c(TRUE, FALSE, TRUE), c(TRUE, FALSE, TRUE))
  z <- plot(x, type = "linear", xlim = c(-1, 3))
  s <- z$segments[z$segments$x0 == 0 & z$segments$x1 == 2, ]
  testthat::expect_equal(c(s$y0, s$y1), c(.8, .3), tolerance = 1e-14)
  testthat::expect_true(s$left_closed)
  testthat::expect_false(s$right_closed)
  p <- z$points[z$points$time == 2, ]
  testthat::expect_true(any(p$closed & p$value == 0))
  testthat::expect_equal(p$value[!p$closed], .3, tolerance = 1e-14)
})

testthat::test_that("zero masses and weights do not create gaps or alter ordinates", {
  plot_device(); on.exit(grDevices::dev.off())
  x <- plot_fixture(c(1, 5), c(2, Inf), c(1, 0), c(FALSE, FALSE), c(TRUE, FALSE))
  for (kind in c("step", "linear", "bounds")) {
    z <- plot(x, type = kind, xlim = c(0, 8))
    testthat::expect_equal(nrow(z$undefined_intervals), 0)
    testthat::expect_false(5 %in% c(z$segments$x0, z$segments$x1))
  }
  x <- turnbull(c(1, 2, 500), c(1, 3, 500), weights = c(2, 4, 0))
  y <- turnbull(c(1, 2), c(1, 3), weights = c(1, 2))
  testthat::expect_identical(plot(x)$evaluations, plot(y)$evaluations)
})

testthat::test_that("nonconvergence warns once without changing or recalculating the fit", {
  plot_device(); on.exit(grDevices::dev.off())
  x <- suppressWarnings(turnbull(c(1, 0, 1, 3), c(1, 2, 3, 3), maxit = 1, tol = 1e-12))
  original <- serialize(x, NULL)
  for (kind in c("step", "linear", "bounds")) {
    messages <- character()
    z <- withCallingHandlers(plot(x, type = kind), warning = function(w) {
      messages <<- c(messages, conditionMessage(w)); invokeRestart("muffleWarning")
    })
    testthat::expect_length(messages, 1)
    testthat::expect_match(messages, "convergence has not been confirmed")
    testthat::expect_false(z$converged)
    testthat::expect_identical(serialize(x, NULL), original)
  }
})

testthat::test_that("extreme time windows and irresolvable cells are explicit", {
  plot_device(); on.exit(grDevices::dev.off())
  x <- plot_fixture(-1e308, 1e308, 1)
  z <- plot(x, type = "linear", xlim = c(-1e308, 1e308))
  testthat::expect_equal(c(z$segments$y0, z$segments$y1), c(1, 0))
  testthat::expect_equal(z$evaluations$survival, c(1, .75, .5, .25, 0))
  x <- plot_fixture(c(-1.7e308, 1.7e308), c(1.7e308, 1.7e308), c(.6, .4),
                    c(FALSE, TRUE), c(FALSE, TRUE))
  z <- plot(x, type = "linear", xlim = c(-1.7e308, 1.7e308))
  testthat::expect_equal(c(z$segments$y0, z$segments$y1), c(1, .4), tolerance = 1e-14)
  testthat::expect_false(z$segments$right_closed)
  x <- turnbull(1e308, 1e308)
  testthat::expect_true(all(is.finite(plot(x)$xlim)))
  x <- plot_fixture(1, 1 + .Machine$double.eps, 1)
  testthat::expect_warning(z <- plot(x, type = "linear", xlim = c(1, 1 + .Machine$double.eps)), "Numerical")
  testthat::expect_equal(nrow(z$segments), 0)
  testthat::expect_equal(z$undefined_intervals$reason, "numerical_resolution")
  testthat::expect_equal(z$points$value, c(1, 0))
  x <- plot_fixture(0, 8 * .Machine$double.xmin * .Machine$double.eps, 1)
  z <- plot(x, type = "linear", xlim = c(0, x$regions$right))
  testthat::expect_equal(z$evaluations$survival, c(1, .75, .5, .25, 0))
})

testthat::test_that("nonconvergence and resolution limitations share one explicit warning", {
  plot_device(); on.exit(grDevices::dev.off())
  x <- suppressWarnings(turnbull(c(1, 0, 1, 3), c(1, 2, 3, 3), maxit = 1, tol = 1e-12))
  m <- nrow(x$regions)
  x$regions$left <- x$regions$right <- 1 + (seq_len(m) - 1) * .Machine$double.eps
  x$regions$left_closed <- x$regions$right_closed <- x$regions$point <- rep(TRUE, m)
  x$regions$unbounded <- rep(FALSE, m)
  warnings <- character()
  z <- withCallingHandlers(plot(x, xlim = range(x$regions$left)), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  testthat::expect_length(warnings, 1)
  testthat::expect_match(warnings, "convergence has not been confirmed")
  testthat::expect_match(warnings, "Numerical")
  testthat::expect_equal(nrow(z$segments), 0)
})

testthat::test_that("graphical arguments and malformed fits fail informatively", {
  plot_device(); on.exit(grDevices::dev.off())
  x <- turnbull(2, 2)
  for (lim in list(c(1, 1), c(2, 1), c(0, Inf), NA, matrix(1:2))) {
    testthat::expect_error(plot(x, xlim = lim), "xlim")
    testthat::expect_error(plot(x, ylim = lim), "ylim")
  }
  testthat::expect_error(plot(x, log = stop("must not evaluate")), "Unsupported")
  testthat::expect_error(plot(x, add = NA), "shade and add must be TRUE or FALSE")
  testthat::expect_error(plot(x, axes = NA), "axes")
  testthat::expect_error(plot(x, cex.axis = -1), "cex.axis")
  testthat::expect_error(plot(x, font.main = 1.5), "font.main")
  testthat::expect_error(plot(x, bty = NA), "bty")
  testthat::expect_error(plot(x, col = "notacolour"), "col")
  testthat::expect_error(plot(x, lty = 0), "lty")
  testthat::expect_error(plot(x, lwd = Inf), "lwd")
  testthat::expect_error(plot(x, main = NA_character_), "main")
  testthat::expect_error(plot(x, type = "invalid"), "arg")
  x$mass <- .9
  testthat::expect_error(plot(x), "sum")
  testthat::expect_error(plot.survic_turnbull(list()), "survic_turnbull")
})

testthat::test_that("endpoint markers encode evaluated values rather than support membership", {
  plot_device(); on.exit(grDevices::dev.off())
  for (lc in c(FALSE, TRUE)) for (rc in c(FALSE, TRUE)) {
    x <- plot_fixture(c(1, 4), c(3, Inf), c(.6, .4), c(lc, FALSE), c(rc, FALSE))
    for (kind in c("step", "linear", "bounds")) {
      z <- plot(x, type = kind, xlim = c(0, 6))
      for (curve in unique(z$points$curve)) {
        p <- z$points[z$points$curve == curve, ]
        actual <- surv_at(x, p$time, kind)[[curve]]
        testthat::expect_identical(p$value[p$closed], actual[p$closed])
        testthat::expect_true(all(is.na(actual[!p$closed]) | p$value[!p$closed] != actual[!p$closed]))
      }
    }
  }
  x <- turnbull(c(-Inf, 2), c(1, 4), time_origin = 0)
  z <- plot(x, type = "bounds")
  testthat::expect_true(z$xlim[1L] <= 0)
  testthat::expect_true(all(z$points$time >= z$xlim[1L]))
})

testthat::test_that("graphical options work without changing parameters or inventing a dense grid", {
  plot_device(); on.exit(grDevices::dev.off())
  x <- turnbull(c(1, 4), c(3, 6))
  before <- graphics::par(c("mar", "mfrow", "cex", "xaxs", "yaxs", "xlog", "ylog"))
  z <- plot(x, type = "bounds", col = c("blue", "red"), lty = c("dotted", "solid"),
            lwd = c(1, 2), xlab = NULL, ylab = NULL, main = "Custom title",
            axes = FALSE, frame.plot = FALSE, cex.axis = .9, font.axis = 2,
            cex.lab = .8, font.lab = 3, cex.main = 1, font.main = 1, las = 1, bty = "n")
  testthat::expect_identical(graphics::par(names(before)), before)
  testthat::expect_lte(nrow(z$evaluations), 4 * (2 * nrow(x$regions) + 1) + 1)
  testthat::expect_equal(length(unique(z$segments$curve)), 2)
  testthat::expect_error(plot(x, axes = TRUE, axes = FALSE), "duplicated")
  testthat::expect_error(plot.survic_turnbull(x = x, type = "step", xlim = NULL,
    ylim = c(0, 1), xlab = "a", ylab = "b", main = NULL,
    col = "black", lty = NULL, lwd = 1, "unnamed"), "Unsupported")
})
