gp_snapshot <- function(x) serialize(x, NULL, refhook = function(z) if (is.environment(z)) "environment" else NULL)
gp_fixture <- function() {
  d <- data.frame(L = c(1, 4, 2, 8, 500, 1000), R = c(3, 6, 2, Inf, 500, 1000),
    g = factor(c("A", "A", "B", "B", "zero", "A"), levels = c("A", "B", "unused", "zero")),
    w = c(1, 2, 3, 1, 0, 0))
  suppressWarnings(turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d, weights = w))
}
gp_capture <- function(expr) {
  warnings <- character()
  value <- tryCatch(withCallingHandlers(withVisible(force(expr)), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) list(error = conditionMessage(e)))
  list(value = value, warnings = warnings)
}

testthat::test_that("grouped plot dispatch preserves objects and exactly reuses marginal geometry", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  x <- gp_fixture(); before <- gp_snapshot(x)
  for (kind in c("step", "linear", "bounds")) {
    out <- withVisible(plot(x, type = kind, xlim = c(0, 12)))
    z <- out$value
    testthat::expect_false(out$visible)
    testthat::expect_identical(class(z), "list")
    testthat::expect_named(z, c("type", "xlim", "ylim", "groups", "group_levels", "styles", "legend", "plots", "converged", "display"))
    testthat::expect_identical(z$groups, x$groups)
    testthat::expect_identical(z$group_levels, x$group_levels)
    testthat::expect_identical(names(z$plots), x$groups$group_id)
    testthat::expect_null(z$plots$g3)
    testthat::expect_true(is.na(z$converged['g3']))
    testthat::expect_match(z$legend$label[z$legend$group_id == "g3"], "unavailable: zero weights")
    for (g in 1:2) {
      ref <- plot(x$fits[[g]], type = kind, xlim = z$xlim, ylim = z$ylim)
      testthat::expect_identical(z$plots[[g]], ref)
      ev <- z$plots[[g]]$evaluations
      testthat::expect_identical(ev, surv_at(x$fits[[g]], ev$time, kind))
      grouped <- surv_at(x, ev$time, kind)
      rows <- grouped$group_id == names(z$plots)[g]
      for (column in names(ev)) testthat::expect_identical(grouped[[column]][rows], ev[[column]])
    }
    testthat::expect_identical(gp_snapshot(x), before)
  }
  z <- plot(x)
  testthat::expect_identical(z$type, "step")
  testthat::expect_lt(max(z$xlim), 500)
  testthat::expect_equal(range(unlist(lapply(z$plots[1:2], function(p) p$xlim))), z$xlim)
  if ("SurvIC" %in% loadedNamespaces())
    testthat::expect_identical(environment(utils::getS3method("plot", "survic_turnbull_grouped")), asNamespace("SurvIC"))
})

testthat::test_that("styles and labels distinguish groups and both conditional bounds", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  d <- data.frame(L = 1:4, R = 1:4, a = c("A; b=B", "A", "A", "A"), b = c("C", "B; b=C", "x", "x"))
  x <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ a + b, d)
  z <- plot(x, col = c("red", "navy", "green"), lty = c(3, 1, 2), lwd = c(2, 3, 4),
    xlim = c(0, 5), ylim = c(-.1, 1.1), main = "Custom", xlab = "Months", ylab = "S(t)",
    legend = "bottomleft", legend_cex = .6, axes = FALSE, frame.plot = FALSE)
  testthat::expect_identical(z$styles$col, c("red", "navy", "green"))
  testthat::expect_identical(z$styles$lty, c(3L, 1L, 2L))
  testthat::expect_identical(z$styles$lwd, c(2, 3, 4))
  testthat::expect_false(anyDuplicated(z$legend$label) > 0)
  testthat::expect_true(all(grepl('"a"=', z$legend$label, fixed = TRUE)))
  testthat::expect_true(all(grepl('"b"=', z$legend$label, fixed = TRUE)))
  for (style in list(NULL, c("solid", "dashed"), matrix(1:6, 3, 2, byrow = TRUE))) {
    z <- plot(x, type = "bounds", lty = style, legend = FALSE)
    testthat::expect_equal(nrow(z$legend), 6)
    testthat::expect_identical(z$styles$curve, rep(c("lower", "upper"), 3))
    testthat::expect_true(all(z$styles$lty[c(1, 3, 5)] != z$styles$lty[c(2, 4, 6)]))
    testthat::expect_true(all(grepl("Lower|Upper", z$legend$label)))
  }
})

testthat::test_that("undefined tails stay separate from unavailable groups", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  x <- gp_fixture()
  for (kind in c("step", "linear")) {
    z <- plot(x, type = kind, xlim = c(9, 12), legend = FALSE)
    testthat::expect_null(z$plots$g3)
    testthat::expect_equal(nrow(z$plots$g2$segments), 0)
    testthat::expect_equal(nrow(z$plots$g2$points), 0)
    testthat::expect_true(all(is.na(z$plots$g2$evaluations$survival)))
    testthat::expect_identical(z$plots$g2$undefined_intervals$reason, "undefined_representation")
    testthat::expect_gt(nrow(z$plots$g1$segments), 0)
  }
  z <- plot(x, type = "bounds", xlim = c(9, 12))
  testthat::expect_equal(nrow(z$plots$g2$undefined_intervals), 0)
  d <- data.frame(L = c(1, 2), R = c(Inf, Inf), g = c("A", "B"))
  x <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d)
  z <- plot(x, xlim = c(3, 4))
  testthat::expect_true(all(vapply(z$plots, function(p) nrow(p$points) == 0 && nrow(p$segments) == 0, logical(1))))
})

testthat::test_that("nonconvergence warns once with group IDs and never refits", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  d <- data.frame(L = rep(c(1, 0, 1, 3), 2), R = rep(c(1, 2, 3, 3), 2), g = rep(c("A", "B"), each = 4))
  x <- suppressWarnings(turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d, maxit = 1, tol = 1e-12))
  before <- gp_snapshot(x)
  for (kind in c("step", "linear", "bounds")) {
    capture <- gp_capture(plot(x, type = kind))
    testthat::expect_length(capture$warnings, 1)
    testthat::expect_match(capture$warnings, "g1, g2")
    testthat::expect_true(all(!capture$value$value$converged))
    testthat::expect_false(any(grepl("NOT CONVERGED", capture$value$value$legend$label)))
    testthat::expect_null(capture$value$value$display$main)
    testthat::expect_identical(gp_snapshot(x), before)
  }
  env <- new.env(parent = environment(turnbull))
  for (name in c("plot.survic_turnbull_grouped", ".turnbull_plot_engine")) {
    f <- get(name, envir = environment(turnbull)); environment(f) <- env
    assign(name, f, env)
  }
  env$turnbull <- env$.turnbull_em <- function(...) stop("must not refit")
  testthat::expect_length(gp_capture(env$plot.survic_turnbull_grouped(x))$warnings, 1)
})

testthat::test_that("grouped plots reject invalid arguments and structures before drawing", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  x <- gp_fixture()
  for (args in list(list(col = c("red", "blue")), list(col = "badcolour"), list(lwd = 0),
                   list(lty = c(1, 2)), list(legend = NA), list(legend_cex = Inf),
                   list(type = "bounds", lty = c(1, 1)), list(type = "bounds", lty = matrix(1:4, 2)))) {
    testthat::expect_error(do.call(plot, c(list(x = x), args)))
  }
  for (arg in c("xlim", "ylim")) for (limits in list(c(1, 1), c(0, Inf), matrix(1:2)))
    testthat::expect_error(do.call(plot, c(list(x = x), stats::setNames(list(limits), arg))), arg)
  testthat::expect_error(plot(x, log = stop("must not evaluate")), "Unsupported")
  testthat::expect_error(plot(x, axes = TRUE, axes = FALSE), "duplicated")
  testthat::expect_error(plot(x, main = NA_character_), "main")
  testthat::expect_error(plot(x, cex.main = -1), "cex.main")
  testthat::expect_error(plot(x, add = NA), "shade and add must be TRUE or FALSE")
  x$groups$n_active[1] <- 99
  testthat::expect_error(plot(x), "Invalid grouped")
})

testthat::test_that("statistical geometry matches the frozen predecessor on the same window", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  refenv <- new.env(parent = environment(turnbull))
  sys.source(testthat::test_path("fixtures", "plot-turnbull-reference.R"), refenv)
  old <- refenv$plot.survic_turnbull
  current <- get("plot.survic_turnbull", environment(turnbull))
  same_args <- setdiff(names(formals(old)), "ylim")
  testthat::expect_identical(formals(old)[same_args], formals(current)[same_args])
  legacy <- function(z) {
    if (!is.null(z$value$value)) z$value$value <- z$value$value[c("type","xlim","ylim",
      "evaluations","segments","points","undefined_intervals","converged")]
    z
  }
  fits <- list(turnbull(c(1, 4), c(3, 7)), turnbull(c(1, 2), c(1, Inf)),
    turnbull(-Inf, 2), turnbull(-1e308, 1e308),
    turnbull(1, 1 + .Machine$double.eps),
    suppressWarnings(turnbull(c(1, 0, 1, 3), c(1, 2, 3, 3), maxit = 1, tol = 1e-12)))
  for (x in fits) for (kind in c("step", "linear", "bounds")) {
    for (lim in list(NULL, c(0, 8))) {
      now <- gp_capture(current(x, type = kind, xlim = lim))
      testthat::expect_identical(legacy(now),
        gp_capture(old(x, type = kind, xlim = now$value$value$xlim, ylim = now$value$value$ylim)))
    }
  }
  x <- fits[[1]]
  for (args in list(list(col = "bad"), list(lty = 0), list(xlim = c(1, 1)), list(main = NA_character_)))
    testthat::expect_identical(gp_capture(do.call(current, c(list(x = x), args))),
                               gp_capture(do.call(old, c(list(x = x), args))))
  testthat::expect_identical(gp_capture(current(x, log = stop("unused"))), gp_capture(old(x, log = stop("unused"))))
  testthat::expect_identical(gp_capture(current(x, .draw = stop("unused"))),
                             gp_capture(old(x, .draw = stop("unused"))))
  testthat::expect_identical(gp_capture(current(x, .dots = stop("unused"))),
                             gp_capture(old(x, .dots = stop("unused"))))
  testthat::expect_identical(gp_capture(current(x, .dots_expr = stop("unused"))),
                             gp_capture(old(x, .dots_expr = stop("unused"))))
  axes <- FALSE
  testthat::expect_identical(legacy(gp_capture(current(x, xlim=c(0,8), ylim=c(0,1), axes = axes, cex.main = sqrt(2)))),
                             gp_capture(old(x, xlim=c(0,8), axes = axes, cex.main = sqrt(2))))
  testthat::expect_identical(gp_capture(current(list(), axes = stop("must not evaluate"))),
                             gp_capture(old(list(), axes = stop("must not evaluate"))))
})

testthat::test_that("factor subclasses, single groups and extreme windows preserve marginal curves", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  d <- data.frame(L = c(-1e308, 0), R = c(1e308, 0), g = factor(c("A", "B")))
  class(d$g) <- c("custom_factor", class(d$g))
  x <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d)
  for (kind in c("step", "linear", "bounds")) {
    z <- plot(x, type = kind, xlim = c(-1e308, 1e308))
    for (g in 1:2) testthat::expect_identical(z$plots[[g]], plot(x$fits[[g]], type = kind, xlim = z$xlim))
  }
  d <- data.frame(L = c(1, 4), R = c(3, 6), g = "A")
  x <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d)
  testthat::expect_identical(plot(x)$plots[[1]], plot(x$fits[[1]]))
  before <- graphics::par(c("mar", "mfrow", "cex", "xaxs", "yaxs"))
  plot(x, legend = FALSE, axes = FALSE, frame.plot = FALSE)
  testthat::expect_identical(graphics::par(names(before)), before)
})

testthat::test_that("zero masses do not open gaps and numerical omissions name their group", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  x <- gp_fixture()
  x$fits$g2$mass <- c(1, 0)
  for (kind in c("step", "linear", "bounds")) {
    z <- plot(x, type = kind, xlim = c(0, 12))
    testthat::expect_equal(nrow(z$plots$g2$undefined_intervals), 0)
    testthat::expect_false(any(z$plots$g2$evaluations$time == 8))
    testthat::expect_identical(z$plots$g2, plot(x$fits$g2, type = kind, xlim = c(0, 12)))
  }
  d <- data.frame(L = c(1, 2), R = c(1 + .Machine$double.eps, 3), g = c("A", "B"))
  x <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d)
  capture <- gp_capture(plot(x, type = "linear", xlim = c(0, 4)))
  testthat::expect_length(capture$warnings, 1)
  testthat::expect_match(capture$warnings, "Group g1: Numerical")
  testthat::expect_true("numerical_resolution" %in% capture$value$value$plots$g1$undefined_intervals$reason)
  testthat::expect_identical(capture$value$value$plots$g2, plot(x$fits$g2, type = "linear", xlim = c(0, 4)))
})
