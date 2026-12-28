testthat::test_that("conditional overview and summary preserve marginal fits and target order", {
  age <- c(40, 42, 45, 48)
  fit <- suppressWarnings(turnbull_cond(1:4, 1:4, x = age,
    at = c(47, 100, 42, 47), bandwidth = 4))
  before <- serialize(fit, NULL)
  out <- capture.output(printed <- withVisible(print(fit)))
  testthat::expect_false(printed$visible)
  testthat::expect_identical(printed$value, fit)
  testthat::expect_true("Conditional Turnbull interval-censored survival fit" %in% out)
  testthat::expect_true("Conditioning covariate: age" %in% out)
  testthat::expect_true("Kernel: epanechnikov" %in% out)
  testthat::expect_true("Bandwidth: 4" %in% out)
  testthat::expect_true(sum(grepl("^Bandwidth", out)) == 1L)
  testthat::expect_true("Observations: 4" %in% out)
  testthat::expect_true("Targets: 4 (1 unavailable, 0 not converged)" %in% out)
  testthat::expect_true(any(grepl("unavailable: no local weight", out)))
  testthat::expect_false(any(grepl("KKT|probability masses", out)))

  returned <- withVisible(summary(fit))
  s <- returned$value
  testthat::expect_true(returned$visible)
  testthat::expect_identical(class(s), "summary_survic_turnbull_cond")
  testthat::expect_identical(s$call, fit$call)
  testthat::expect_identical(s$covariate, "age")
  testthat::expect_identical(s$bandwidth, fit$bandwidth)
  testthat::expect_identical(s$bandwidth_requested, fit$bandwidth_requested)
  testthat::expect_identical(s$diagnostics, fit$diagnostics)
  testthat::expect_identical(s$table[names(fit$diagnostics)], fit$diagnostics)
  testthat::expect_identical(s$table$at, c(47, 100, 42, 47))
  testthat::expect_identical(s$table$at_index, 1:4)
  testthat::expect_identical(s$table$n_regions, c(2L, NA_integer_, 3L, 2L))
  testthat::expect_null(s$summaries[[2L]])
  testthat::expect_false("fits" %in% names(s))
  for (j in c(1L, 3L, 4L)) testthat::expect_identical(s$summaries[[j]], summary(fit$fits[[j]]))
  testthat::expect_identical(s$summaries[[1L]], s$summaries[[4L]])
  out <- capture.output(printed <- withVisible(print(s)))
  testthat::expect_false(printed$visible)
  testthat::expect_identical(printed$value, s)
  testthat::expect_true(any(grepl("n_eff", out)))
  testthat::expect_true(any(grepl("at_index.*n_eff.*status", out)))
  testthat::expect_true(any(grepl("- +unavailable: no local weight *$", out)))
  testthat::expect_false(any(grepl("probability masses", out, fixed = TRUE)))
  details <- capture.output(print(fit, details = TRUE))
  for (name in c("n_eff", "KKT", "loglik", "weight_rescaled")) {
    testthat::expect_true(any(grepl(name, details, fixed = TRUE)))
  }
  testthat::expect_identical(serialize(fit, NULL), before)
})

testthat::test_that("one target prints its available covariate name without evaluating the call", {
  d <- data.frame(age = c(1, 2, 3))
  f <- turnbull_cond(1:3, 1:3, x = d$age, at = 2, bandwidth = 4L)
  testthat::expect_identical(summary(f)$covariate, "age")
  testthat::expect_true("Targets: 1 (0 unavailable, 0 not converged)" %in% capture.output(print(f)))
  f <- turnbull_cond(1:3, 1:3, x = d[["age"]], at = 2)
  testthat::expect_identical(summary(f)$covariate, "age")
  testthat::expect_true("Bandwidth requested: silverman" %in% capture.output(print(f)))
  f$call$x <- quote(stop("do not evaluate"))
  testthat::expect_null(summary(f)$covariate)
  testthat::expect_false(any(grepl("Conditioning covariate", capture.output(print(f)))))
})

testthat::test_that("target detail uses marginal mass formatting and only affects display", {
  f <- suppressWarnings(turnbull_cond(1:3, 1:3, x = c(0, 0, 1),
    at = c(0, 4, 0), bandwidth = 2, weights = c(1, 1e-12, 1)))
  s <- summary(f)
  selected <- summary(f, at_index = 3, show_all = TRUE, digits = 6L, details = TRUE)
  testthat::expect_identical(s$table, selected$table)
  testthat::expect_identical(s$summaries, selected$summaries)
  testthat::expect_identical(selected$summaries[[3L]]$regions$mass, f$fits[[3L]]$mass)
  before <- serialize(selected, NULL)
  default <- capture.output(print(s, at_index = 3))
  ref <- capture.output(print(s$summaries[[3L]]))
  region_section <- match("Support regions and probability masses:", ref)
  testthat::expect_identical(default[match("Support regions and probability masses:", default):length(default)],
                             ref[region_section:length(ref)])
  testthat::expect_true(any(grepl("1 rounded to zero; 0 exactly zero", default, fixed = TRUE)))
  all <- capture.output(print(selected))
  testthat::expect_true(any(grepl("rounded to zero +[0-9.]+e-1[23]$", all)))
  testthat::expect_true(any(grepl("^Fit diagnostics$", all)))
  limited <- capture.output(print(selected, max_regions = 1))
  testthat::expect_true(any(grepl("1 of 3 regions shown", limited, fixed = TRUE)))
  unavailable <- capture.output(print(selected, at_index = 2))
  testthat::expect_true("Unavailable: no positive local weights." %in% unavailable)
  testthat::expect_false(any(grepl("probability masses", unavailable, fixed = TRUE)))
  testthat::expect_false(any(grepl("probability masses", capture.output(print(selected, at_index = NULL)))))
  testthat::expect_identical(serialize(selected, NULL), before)
})

testthat::test_that("target limits leave a full table and can be overridden by a target position", {
  f <- turnbull_cond(1:2, 1:2, x = 0:1, at = rep(0, 23L), bandwidth = 2)
  s <- summary(f)
  testthat::expect_identical(s$table$at_index, seq_len(23L))
  for (object in list(f, s)) {
    out <- capture.output(print(object))
    testthat::expect_true(any(grepl("20 of 23 targets shown", out, fixed = TRUE)))
    testthat::expect_false(any(grepl("^ *23 +0 ", out)))
    all <- capture.output(print(object, max_targets = Inf))
    testthat::expect_true(any(grepl("^ *23 +0 ", all)))
  }
  out <- capture.output(print(s, at_index = 23L, max_targets = 1L))
  testthat::expect_true(any(grepl("^ *23 +0 ", out)))
  testthat::expect_false(any(grepl("targets shown", out, fixed = TRUE)))
})

testthat::test_that("nonconvergence is warned once by summary and reported as text by print", {
  f <- suppressWarnings(turnbull_cond(c(1, 2, 0), c(1, 2, 3), x = rep(0, 3L),
    at = c(0, 8, 0.5), bandwidth = 1, weights = c(1, 2, 10), maxit = 1L))
  f$fits[[1L]]$diagnostics$em$loglik_monotonicity_warning <- TRUE
  warnings <- character()
  s <- withCallingHandlers(summary(f), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  testthat::expect_length(warnings, 1L)
  testthat::expect_match(warnings, "convergence not confirmed at at_index: 1, 3")
  testthat::expect_identical(s$table$converged, c(FALSE, NA, FALSE))
  testthat::expect_identical(s$table$kkt_residual, f$diagnostics$kkt_residual)
  testthat::expect_identical(s$summaries[[1L]], suppressWarnings(summary(f$fits[[1L]])))
  for (object in list(f, s)) {
    testthat::expect_silent(out <- capture.output(print(object, details = TRUE)))
    testthat::expect_equal(sum(grepl("NOT CONVERGED", out, fixed = TRUE)), 2)
    testthat::expect_equal(sum(grepl("Target at_index = 1:.*log-likelihood decrease", out)), 1)
  }
  testthat::expect_silent(out <- capture.output(print(s, at_index = 3, details = TRUE)))
  testthat::expect_true(any(grepl("KKT residual", out, fixed = TRUE)))
})

testthat::test_that("extreme bandwidths and close targets stay distinguishable in print", {
  for (h in c(2^-1074, .Machine$double.xmax)) {
    f <- turnbull_cond(1:2, 1:2, x = c(0, 1), at = 0, bandwidth = h)
    shown <- capture.output(print(f))
    testthat::expect_true(paste0("Bandwidth: ", .survic_number(h, 5L)) %in% shown)
    testthat::expect_identical(summary(f)$bandwidth, h)
  }
  at <- c(1, 1 + .Machine$double.eps, 1)
  f <- turnbull_cond(1:2, 1:2, x = c(0, 1), at = at, bandwidth = 2)
  testthat::expect_true(any(grepl("1.0000000000000002e+00", capture.output(print(f)), fixed = TRUE)))
  testthat::expect_identical(summary(f)$table$at, at)
})

testthat::test_that("conditional presentation methods are registered", {
  f <- turnbull_cond(1:2, 1:2, x = 0:1, at = 0.5, bandwidth = 1)
  s <- summary(f)
  ns <- asNamespace("SurvIC")
  for (pair in list(c("print", "survic_turnbull_cond"),
                    c("summary", "survic_turnbull_cond"),
                    c("print", "summary_survic_turnbull_cond"))) {
    method <- utils::getS3method(pair[1L], pair[2L])
    testthat::expect_identical(environment(method), ns)
  }
  for (bad in list(NA, FALSE, 0, -1, 1.5, 1i, matrix(1), c(1, 2))) {
    testthat::expect_error(print(f, max_targets = bad), "max_targets")
    testthat::expect_error(print(s, max_targets = bad), "max_targets")
  }
  for (bad in list(NA, Inf, 0, 2, 1.5, c(1, 1))) {
    testthat::expect_error(summary(f, at_index = bad), "at_index")
    testthat::expect_error(print(s, at_index = bad), "at_index")
  }
  testthat::expect_error(summary(f, unknown = stop("do not evaluate")), "Unknown summary argument")
  testthat::expect_error(print(s, digits = -1), "digits")
  testthat::expect_error(print(s, max_regions = 0), "max_regions")
  malformed <- f
  malformed$diagnostics$n_active[1L] <- 0L
  testthat::expect_error(print(malformed), "target availability")
  testthat::expect_error(summary(malformed), "target availability")
})
