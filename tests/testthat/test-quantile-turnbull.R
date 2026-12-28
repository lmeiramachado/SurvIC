# Synthetic geometry fixtures retain the real marginal schema. Integration
# cases below also use unmodified fits, including weights and censoring.

qt_capture <- function(expr) {
  warnings <- character()
  value <- withCallingHandlers(force(expr), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  list(value = value, warnings = warnings)
}

testthat::test_that("marginal quantile dispatch returns the documented full-precision schema", {
  x <- turnbull(c(0, 3), c(1, 4))
  original <- serialize(x, NULL)
  p <- c(median = .5, low = .25, repeated = .5)
  z <- withVisible(stats::quantile(x, p, type = "bounds"))
  testthat::expect_true(z$visible)
  z <- z$value
  testthat::expect_identical(class(z), c("survic_functional", "data.frame"))
  testthat::expect_named(z, c("prob_index", "prob", "lower", "upper",
    "lower_attainable", "upper_attainable", "identified", "quantile", "regions",
    "at_cumulative", "status", "converged", "value_status"))
  testthat::expect_identical(z$prob_index, 1:3)
  testthat::expect_identical(z$prob, unname(p))
  testthat::expect_identical(attr(z, "prob_names"), names(p))
  testthat::expect_identical(attr(z, "type"), "bounds")
  testthat::expect_identical(z$lower, c(0, 0, 0))
  testthat::expect_identical(z$upper, c(1, 1, 1))
  testthat::expect_identical(z$at_cumulative, c(TRUE, FALSE, TRUE))
  testthat::expect_true(all(z$value_status == "set_valued"))
  testthat::expect_true(all(is.na(z$quantile)))
  testthat::expect_identical(serialize(x, NULL), original)
  empty <- stats::quantile(x, numeric())
  testthat::expect_identical(nrow(empty), 0L)
  testthat::expect_identical(names(empty), names(z))
  testthat::expect_identical(empty$regions, I(list()))
  testthat::expect_identical(attr(empty, "diagnostics")$mass_uniqueness, "not_assessed")
  if ("SurvIC" %in% loadedNamespaces())
    testthat::expect_identical(environment(utils::getS3method("quantile", "survic_turnbull")), asNamespace("SurvIC"))
})

testthat::test_that("finite endpoint attainability differs at cumulative boundaries", {
  for (lc in c(FALSE, TRUE)) for (rc in c(FALSE, TRUE)) {
    x <- qt_fixture(c(0, 3), c(1, 4), c(.5, .5), c(lc, FALSE), c(rc, TRUE))
    z <- stats::quantile(x, c(.25, .5, .75))
    testthat::expect_identical(z$lower, c(0, 0, 3))
    testthat::expect_identical(z$upper, c(1, 1, 4))
    testthat::expect_identical(z$lower_attainable, c(lc, lc, FALSE))
    testthat::expect_identical(z$upper_attainable, c(rc, TRUE, TRUE))
    testthat::expect_identical(z$at_cumulative, c(FALSE, TRUE, FALSE))
    st <- stats::quantile(x, c(.25, .5, .75), "step")
    testthat::expect_identical(st$quantile, c(if (rc) c(1, 1) else c(NA_real_, NA_real_), 4))
    li <- stats::quantile(x, c(.25, .5, .75), "linear")
    testthat::expect_identical(li$quantile, c(.5, 1, 3.5))
    testthat::expect_false(any(li$identified))
    testthat::expect_equal(1 - surv_at(x, li$quantile, "linear")$survival, li$prob)
  }
  # Counterexample: a known value at the right boundary cannot fill earlier NAs.
  x <- qt_fixture(c(0, 3), c(1, 4), c(.5, .5), rc = c(FALSE, TRUE))
  testthat::expect_identical(surv_at(x, c(.5, 1), "step")$survival, c(NA_real_, .5))
  testthat::expect_true(is.na(stats::quantile(x, .5, "step")$quantile))
  # The uniform distribution attains supremum 1 even without an atom at 1.
  testthat::expect_identical(stats::quantile(x, .5, "linear")$quantile, stats::qunif(1, 0, 1))
})

testthat::test_that("lower inverse medians never bridge plateaus or zero-mass regions", {
  x <- qt_fixture(c(1, 2, 4), c(1, 2, 4), c(.5, 0, .5), rep(TRUE, 3), rep(TRUE, 3))
  for (kind in c("bounds", "step", "linear")) {
    z <- stats::quantile(x, c(.5, .5 + .Machine$double.eps, .5 - .Machine$double.eps), kind)
    testthat::expect_identical(z$quantile, c(1, 4, 1))
    testthat::expect_true(all(z$identified))
    testthat::expect_identical(unlist(z$regions), c(1L, 3L, 1L))
    testthat::expect_identical(attr(z, "diagnostics")$zero_mass_regions, 2L)
  }
  testthat::expect_identical(stats::quantile(x, .5)$quantile,
                             stats::quantile(c(1, 4), .5, type = 1, names = FALSE))
  testthat::expect_identical(stats::median(c(1, 4)), 2.5)
  testthat::skip_if_not_installed("survival")
  ref <- survival::survfit(survival::Surv(c(1, 4), c(1, 1)) ~ 1)
  testthat::expect_equal(unname(stats::quantile(ref, .5, conf.int = FALSE)), 2.5)
})

testthat::test_that("unbounded regions yield limits but no invented infinite event times", {
  x <- qt_fixture(c(-Inf, 1, 5), c(0, 3, Inf), c(.25, .5, .25), rc = c(TRUE, TRUE, FALSE))
  p <- c(.125, .25, .5, .75, .875)
  z <- stats::quantile(x, p)
  testthat::expect_identical(z$lower, c(-Inf, -Inf, 1, 1, 5))
  testthat::expect_identical(z$upper, c(0, 0, 3, 3, Inf))
  testthat::expect_false(any(z$lower_attainable))
  testthat::expect_identical(z$upper_attainable, c(TRUE, TRUE, TRUE, TRUE, FALSE))
  testthat::expect_identical(stats::quantile(x, p, "step")$quantile, c(0, 0, 3, 3, NA_real_))
  li <- stats::quantile(x, p, "linear")
  testthat::expect_identical(li$quantile, c(NA_real_, NA_real_, 2, 3, NA_real_))
  testthat::expect_false(attr(li, "diagnostics")$representation_complete)
  testthat::expect_identical(li$value_status, c("undefined_representation", "undefined_representation", "defined", "defined", "undefined_representation"))
  # At a shared endpoint, a later unbounded region can make survival unknown,
  # while the preceding uniform region still determines its boundary quantile.
  y <- qt_fixture(c(0, 1), c(1, Inf), c(.5, .5), c(FALSE, TRUE), c(FALSE, FALSE))
  testthat::expect_true(is.na(surv_at(y, 1, "linear")$survival))
  testthat::expect_identical(stats::quantile(y, .5, "linear")$quantile, 1)
})

testthat::test_that("exact accumulation preserves small masses without a boundary tolerance", {
  tiny <- 2^-50
  x <- qt_fixture(c(0, 3), c(2, 4), c(tiny, 1 - tiny), rc = c(FALSE, TRUE))
  z <- stats::quantile(x, c(tiny / 2, tiny, tiny + 2^-102))
  testthat::expect_identical(unlist(z$regions), c(1L, 1L, 2L))
  testthat::expect_identical(z$at_cumulative, c(FALSE, TRUE, FALSE))
  testthat::expect_true(attr(z, "diagnostics")$mass_sum_exactly_one)
  testthat::expect_identical(stats::quantile(x, tiny / 2, "linear")$quantile, 1)
  # An exact cumulative boundary can be between two representable doubles.
  y <- qt_fixture(1:3, 1:3, c(.5, 2^-54, .5 - 2^-54), rep(TRUE, 3), rep(TRUE, 3))
  z <- stats::quantile(y, c(.5, .5 + 2^-53))
  testthat::expect_identical(z$quantile, c(1, 3))
  testthat::expect_identical(attr(z, "diagnostics")$positive_regions, 1:3)
  testthat::expect_true(attr(z, "diagnostics")$mass_sum_exactly_one)
  testthat::expect_identical(z$at_cumulative, c(TRUE, FALSE))
})

testthat::test_that("a nonunit exact total is diagnosed without normalizing masses", {
  for (masses in list(rep(1/3, 3), c(.5, .Machine$double.xmin * .Machine$double.eps, .5),
                     c(.25, .25, .5 + 2^-52))) {
    x <- qt_fixture(1:3, 1:3, masses, rep(TRUE, 3), rep(TRUE, 3))
    original <- serialize(x, NULL)
    p <- if (masses[1] == 1/3) sum(masses[1:2]) else .5
    captured <- qt_capture(stats::quantile(x, c(.125, p, .875)))
    z <- captured$value
    testthat::expect_length(captured$warnings, 1)
    if (masses[1] == 1/3) {
      testthat::expect_identical(z$value_status, rep("defined", 3))
      testthat::expect_identical(z$quantile[2], 2)
    } else {
      testthat::expect_identical(z$value_status, c("defined", "numerical_unresolved", "defined"))
      testthat::expect_true(is.na(z$quantile[2]))
    }
    testthat::expect_true(z$identified[2])
    testthat::expect_false(attr(z, "diagnostics")$mass_sum_exactly_one)
    testthat::expect_identical(attr(z, "diagnostics")$numerical_issues$reason, "mass_sum_boundary")
    testthat::expect_identical(serialize(x, NULL), original)
  }
  low <- qt_fixture(0, 1, 1 - 2^-52)
  z <- qt_capture(stats::quantile(low, 1 - 2^-53))$value
  testthat::expect_identical(z$value_status, "numerical_unresolved")
  high <- qt_fixture(0, 1, 1 + 2^-52)
  z <- qt_capture(stats::quantile(high, 2^-54, type = "bounds"))$value
  testthat::expect_identical(z$value_status, "set_valued")
})

testthat::test_that("boundary uncertainty preserves identified quantiles in unmodified fits", {
  for (w in list(NULL, c(1, 1, 1e-10))) {
    x <- turnbull(1:3, 1:3, weights = w)
    before <- serialize(x, NULL)
    for (kind in c("bounds", "step", "linear")) {
      captured <- qt_capture(stats::quantile(x, x$mass[1], kind))
      z <- captured$value
      testthat::expect_identical(z$quantile, 1)
      testthat::expect_identical(z$lower, 1)
      testthat::expect_identical(z$upper, 1)
      testthat::expect_true(z$identified)
      testthat::expect_true(z$lower_attainable && z$upper_attainable)
      testthat::expect_identical(z$value_status, "defined")
      testthat::expect_true(is.na(z$at_cumulative))
      testthat::expect_identical(z$regions[[1]], 1L)
      testthat::expect_identical(attr(z, "diagnostics")$numerical_issues$fields, "at_cumulative")
      testthat::expect_length(captured$warnings, 1)
      testthat::expect_match(captured$warnings, "unresolved components")
    }
    testthat::expect_identical(serialize(x, NULL), before)
  }
})

testthat::test_that("attainability and conventional values are certified separately", {
  for (lc in c(FALSE, TRUE)) for (rc in c(FALSE, TRUE)) {
    x <- qt_fixture(c(0, 3, 6), c(1, 4, 7), rep(1/3, 3),
                    c(lc, FALSE, FALSE), c(rc, TRUE, TRUE))
    for (kind in c("bounds", "step", "linear")) {
      z <- qt_capture(stats::quantile(x, x$mass[1], kind))$value
      testthat::expect_identical(z$lower, 0)
      testthat::expect_identical(z$upper, 1)
      testthat::expect_identical(z$lower_attainable, lc)
      testthat::expect_identical(z$upper_attainable, if (rc) TRUE else NA)
      testthat::expect_false(z$identified)
      testthat::expect_true(is.na(z$at_cumulative))
      expected <- switch(kind, bounds = if (rc) "set_valued" else "numerical_unresolved",
                         step = if (rc) "defined" else "undefined_representation",
                         linear = "numerical_unresolved")
      testthat::expect_identical(z$value_status, expected)
      testthat::expect_identical(z$quantile, if (kind == "step" && rc) 1 else NA_real_)
      issues <- attr(z, "diagnostics")$numerical_issues$fields
      testthat::expect_identical(grepl("upper_attainable", issues), !rc)
      if (kind == "linear") testthat::expect_match(issues, "quantile")
    }
  }
})

testthat::test_that("alternative states preserve invariants across zero masses and gaps", {
  x <- qt_fixture(c(0, 2, 4, 6), c(1, 3, 5, 7), c(1/3, 0, 1/3, 1/3))
  z <- qt_capture(stats::quantile(x, x$mass[1], type = "bounds"))$value
  testthat::expect_identical(z$regions[[1]], 1L)
  testthat::expect_identical(z$value_status, "set_valued")
  testthat::expect_identical(attr(z, "diagnostics")$zero_mass_regions, 2L)
  # Both target endpoints are boundaries. The intervening positive region
  # also admits an interior state, so boundary equality is not invariant.
  x <- qt_fixture(c(0, 2, 4, 6), c(1, 3, 5, 7), c(.25, 0, 2^-54, .75),
                  c(FALSE, FALSE, TRUE, FALSE), c(TRUE, TRUE, FALSE, TRUE))
  for (kind in c("bounds", "step", "linear")) {
    z <- qt_capture(stats::quantile(x, .25, kind))$value
    testthat::expect_identical(z$regions[[1]], c(1L, 3L))
    testthat::expect_true(is.na(z$lower) && is.na(z$upper))
    testthat::expect_true(is.na(z$lower_attainable) && is.na(z$upper_attainable))
    testthat::expect_false(z$identified)
    testthat::expect_true(is.na(z$at_cumulative))
    testthat::expect_identical(z$value_status, "numerical_unresolved")
  }
  # Ordinary exact-total boundaries keep their established interpretation.
  x$mass <- c(.25, 0, .25, .5)
  z <- stats::quantile(x, c(.25, .5))
  testthat::expect_identical(z$at_cumulative, c(TRUE, TRUE))
  testthat::expect_identical(z$upper_attainable, c(TRUE, TRUE))
  testthat::expect_identical(unlist(z$regions), c(1L, 3L))
})

testthat::test_that("a shared endpoint can certify a linear value across different regions", {
  x <- qt_fixture(c(0, 1, 3), c(1, 1, 4), c(.5, 2^-54, .5),
                  c(FALSE, TRUE, FALSE), c(FALSE, TRUE, TRUE))
  z <- qt_capture(stats::quantile(x, .5, "linear"))$value
  testthat::expect_identical(z$regions[[1]], c(1L, 2L))
  testthat::expect_true(is.na(z$lower))
  testthat::expect_identical(z$upper, 1)
  testthat::expect_true(z$upper_attainable)
  testthat::expect_true(is.na(z$identified))
  testthat::expect_identical(z$quantile, 1)
  testthat::expect_identical(z$value_status, "defined")
  testthat::expect_false(grepl("quantile", attr(z, "diagnostics")$numerical_issues$fields))
  testthat::expect_identical(qt_capture(stats::quantile(x, .5, "bounds"))$value$value_status,
                             "numerical_unresolved")
  testthat::expect_identical(qt_capture(stats::quantile(x, .5, "step"))$value$value_status,
                             "numerical_unresolved")
})

testthat::test_that("linear interpolation handles extreme coordinates and reports lost resolution", {
  p <- c(.25, .5, .75)
  x <- qt_fixture(-1e308, 1e308, 1)
  testthat::expect_equal(stats::quantile(x, p, "linear")$quantile / 1e308, c(-.5, 0, .5))
  # Near the upper endpoint, use distance from that endpoint, not 1-u.
  x <- qt_fixture(-1e308, 0, 1)
  testthat::expect_equal(stats::quantile(x, 1 - 2^-53, "linear")$quantile / -1e308, 2^-53)
  smallest <- .Machine$double.xmin * .Machine$double.eps
  x <- qt_fixture(0, 1, 1)
  testthat::expect_identical(stats::quantile(x, smallest, "linear")$quantile, smallest)
  testthat::expect_identical(1 - smallest, 1)
  for (x in list(qt_fixture(1, 1 + .Machine$double.eps, 1), qt_fixture(0, smallest, 1))) {
    z <- qt_capture(stats::quantile(x, .5, "linear"))
    testthat::expect_length(z$warnings, 1)
    testthat::expect_identical(z$value$value_status, "numerical_unresolved")
    testthat::expect_true(is.na(z$value$quantile))
    testthat::expect_true(is.finite(z$value$lower))
    testthat::expect_identical(attr(z$value, "diagnostics")$numerical_issues$reason, "time_resolution")
  }
})

testthat::test_that("invalid arguments and malformed objects fail without silent repair", {
  x <- turnbull(0, 2)
  for (p in list(0, 1, -.1, 1.1, NA_real_, Inf, NaN, TRUE, "0.5", matrix(.5), as.Date('2000-01-01')))
    testthat::expect_error(stats::quantile(x, p), "probs")
  testthat::expect_error(stats::quantile(x, .5, type = 1))
  testthat::expect_error(stats::quantile(x, .5, times = stop("must not evaluate")), "Unknown quantile.*times")
  testthat::expect_error(stats::quantile(x, .5, na.rm = TRUE), "Unknown quantile.*na.rm")
  for (bad in list(-1, NA_real_, Inf, .99, matrix(1))) {
    y <- x; y$mass <- bad
    testthat::expect_error(stats::quantile(y, .5))
  }
  y <- x; y$regions$right_closed <- NA
  testthat::expect_error(stats::quantile(y, .5), "region")
  y <- x; y$dimensions['n_regions'] <- 2L
  testthat::expect_error(stats::quantile(y, .5), "dimensions")
})

testthat::test_that("real fits, zero weights, origin and nonconvergence preserve contracts", {
  x <- turnbull(c(0, 3, 100), c(1, 4, 100), weights = c(1, 1, 0), time_origin = 0)
  p <- c(.25, .5, .75)
  perm <- turnbull(c(100, 3, 0), c(100, 4, 1), weights = c(0, 1, 1), time_origin = 0)
  for (kind in c("bounds", "step", "linear")) {
    testthat::expect_identical(stats::quantile(x, p, kind), stats::quantile(perm, p, kind))
    testthat::expect_identical(attr(stats::quantile(x, p, kind), "time_origin"), 0)
  }
  left <- turnbull(NA_real_, 2, time_origin = 0)
  testthat::expect_true(stats::quantile(left, .5)$lower_attainable)
  testthat::expect_identical(stats::quantile(left, .5, "linear")$quantile, 1)
  nc <- suppressWarnings(turnbull(c(1, 0, 1, 3), c(1, 2, 3, 3), maxit = 1, tol = 1e-12))
  original <- serialize(nc, NULL)
  z <- qt_capture(stats::quantile(nc, numeric()))
  testthat::expect_length(z$warnings, 1)
  testthat::expect_match(z$warnings, "convergence has not been confirmed")
  testthat::expect_identical(serialize(nc, NULL), original)
  env <- new.env(parent = environment(turnbull))
  for (name in c('quantile.survic_turnbull', 'surv_at.survic_turnbull')) {
    f <- get(name, environment(turnbull)); environment(f) <- env; assign(name, f, env)
  }
  for (name in c('turnbull','.ic_validate','.ic_support','.ic_incidence','.turnbull_em'))
    assign(name, function(...) stop('must not refit'), env)
  testthat::expect_identical(env$quantile.survic_turnbull(x, p), stats::quantile(x, p))
})
