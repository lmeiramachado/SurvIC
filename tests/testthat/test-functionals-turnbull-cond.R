cond_functional_capture <- function(expr) {
  warnings <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = warnings)
}

testthat::test_that("analytic cases keep conventional results and conditional identification separate", {
  fit <- cond_functional_fit(0)
  q <- stats::quantile(fit, c(.25, .75))
  testthat::expect_identical(q, stats::quantile(fit, c(.25, .75), "step"))
  testthat::expect_identical(q$quantile[1:2], c(6, NA_real_))
  testthat::expect_identical(q$lower[1:2], c(4, 8))
  testthat::expect_identical(q$upper[1:2], c(6, Inf))
  testthat::expect_identical(q$identified[1:2], c(FALSE, FALSE))
  step <- rmst(fit, c(5, 9))
  testthat::expect_identical(step, rmst(fit, c(5, 9), "step"))
  testthat::expect_identical(step$rmst[1:2], c(5, NA_real_))
  linear <- rmst(fit, c(5, 9), "linear")
  testthat::expect_identical(linear$rmst[1:2], c(4.875, NA_real_))
  bounds <- rmst(fit, c(5, 9), "bounds")
  testthat::expect_identical(bounds$lower[1:2], c(4.5, 6))
  testthat::expect_identical(bounds$upper[1:2], c(5, 7.5))
  testthat::expect_identical(bounds$identified[1:2], c(FALSE, FALSE))
  testthat::expect_identical(bounds$value_status[1:2], rep("set_valued", 2L))
  testthat::expect_true(all(is.na(rmst(fit, 0)$start[2L])))
})

testthat::test_that("explicit window starts, extreme horizons and numerical diagnostics are delegated", {
  fit <- cond_functional_fit(-2)
  cap <- cond_functional_capture(rmst(fit, c(5, 0, 5), "bounds", start = 0))
  testthat::expect_length(cap$warnings, 1L)
  testthat::expect_match(cap$warnings, "Target at_index 3:.*window_area")
  testthat::expect_identical(attr(cap$value, "effective_start"), c(0, NA_real_, 0, 0))
  testthat::expect_identical(attr(cap$value, "marginal_metadata")[[1L]]$interpretation,
                             "restricted_lifetime")
  testthat::expect_identical(attr(cap$value, "marginal_metadata")[[3L]]$interpretation, "window_area")
  testthat::expect_output(print(cap$value), "survival window areas")
  testthat::expect_error(rmst(fit, -3), "Target at_index 1:.*at or after")
  testthat::expect_error(rmst(fit, Inf), "tau.*finite")

  extreme <- turnbull_cond(1e308, 1e308, x = 0, at = 0, bandwidth = 1,
                            time_origin = -1e308)
  z <- cond_functional_compare(extreme, function(x, t) rmst(x, t, "bounds"),
                               c(1e308, -1e308), "tau")
  testthat::expect_identical(z$value_status, c("numerical_unresolved", "defined"))
  testthat::expect_identical(z$lower, c(NA_real_, 0))
  testthat::expect_identical(z$upper, c(NA_real_, 0))
  testthat::expect_identical(z$identified, c(TRUE, TRUE))
  testthat::expect_true(nrow(attr(z, "diagnostics")[[1L]]$numerical_issues) > 0L)
})

testthat::test_that("warnings aggregate by position and retain nonconverged marginal values", {
  fit <- suppressWarnings(turnbull_cond(c(1, 2, 0), c(1, 2, 3),
    x = rep(0, 3), at = c(0, 8, 0.5), bandwidth = 1, weights = c(1, 2, 10), maxit = 1L))
  for (probs in list(c(.75, .25), numeric())) {
    cap <- cond_functional_capture(stats::quantile(fit, probs))
    testthat::expect_length(cap$warnings, 1L)
    testthat::expect_match(cap$warnings, "Target at_index 1, 3:.*convergence")
    testthat::expect_output(print(cap$value), "convergence has not been confirmed for targets at_index 1, 3")
    cond_functional_compare(fit, stats::quantile, probs, "prob")
  }
  for (tau in list(c(3, 2), numeric())) {
    cap <- cond_functional_capture(rmst(fit, tau, start = 2))
    testthat::expect_length(cap$warnings, 1L)
    testthat::expect_match(cap$warnings, "Target at_index 1, 3:.*window_area.*convergence")
    testthat::expect_output(print(cap$value), "convergence has not been confirmed for targets at_index 1, 3")
    cond_functional_compare(fit, function(x, t) rmst(x, t, start = 2), tau, "tau")
  }
})

testthat::test_that("conditional presentation matches numerical notes by target and query", {
  fit <- turnbull_cond(1:6, 1:6, x = rep(c(0, 4), each = 3L), at = c(0, 4),
                       bandwidth = 1, weights = c(1, 1, 1, 1, 1, 1e-10))
  probs <- c(fit$fits[[1L]]$mass[1L], .25)
  q <- cond_functional_compare(fit, stats::quantile, probs, "prob")
  testthat::expect_identical(attr(q, "diagnostics")[[1L]]$numerical_issues$fields, "at_cumulative")
  testthat::expect_identical(q$quantile[1L], 1)
  testthat::expect_identical(q$value_status[1L], "defined")
  testthat::expect_identical(.survic_functional_numerical(q, "quantile"),
                             c(TRUE, FALSE, FALSE, FALSE))
  previous <- options(width = 160L)
  on.exit(options(previous), add = TRUE)
  text <- capture.output(print(q))
  testthat::expect_true(any(grepl("at_index +at +prob", text)))
  testthat::expect_true(any(grepl("^ +1 +0 .*unresolved numerical component", text)))
  testthat::expect_false(any(grepl("^ +2 +4 .*unresolved numerical component", text)))
  r <- rmst(fit, c(7, 3))
  testthat::expect_output(print(r), "at_index +at +tau")
  for (obj in list(q, r)) {
    plain <- data.frame(as.list(obj))
    testthat::expect_identical(obj[, , drop = FALSE], obj)
    testthat::expect_identical(obj[c(3, 1, 3), , drop = FALSE], plain[c(3, 1, 3), , drop = FALSE])
    testthat::expect_identical(subset(obj, at_index == 2L), subset(plain, at_index == 2L))
    testthat::expect_identical(rbind(obj, obj), rbind(plain, plain))
  }
})

testthat::test_that("installed methods dispatch for one target and enforce the marginal input rules", {
  fit <- turnbull_cond(c(1, 3), c(2, 4), x = 0:1, at = 0, bandwidth = 2)
  testthat::expect_identical(environment(utils::getS3method("quantile", "survic_turnbull_cond")),
                             asNamespace("SurvIC"))
  testthat::expect_identical(environment(utils::getS3method("rmst", "survic_turnbull_cond")),
                             asNamespace("SurvIC"))
  cond_functional_compare(fit, stats::quantile, c(.8, .2, .8), "prob")
  cond_functional_compare(fit, rmst, c(5, 1, 5), "tau")
  testthat::expect_error(stats::quantile(fit, c(0, 1)), "probs")
  testthat::expect_error(stats::quantile(fit, .5, newdata = stop("not forced")), "Unknown quantile")
  testthat::expect_error(rmst(fit, 3, start = Inf), "start")
  testthat::expect_error(rmst(fit, 3, newdata = stop("not forced")), "Unknown RMST")
  invalid <- fit
  invalid$fits[[1L]]$mass[1L] <- -1
  err <- tryCatch(rmst(invalid, 3), error = identity)
  testthat::expect_identical(err$at_index, 1L)
  testthat::expect_match(conditionMessage(err), "Target at_index 1: Invalid mass")
})
